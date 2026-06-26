#include "dist_opt_gradient.h"
#include "dist_opt_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ====================================================================
 * Gradient State
 * ==================================================================== */
GradientState* gradient_create(DOProblem* problem, GradientMethod method) {
    GradientState* gs = (GradientState*)calloc(1, sizeof(GradientState));
    if(!gs) return NULL;
    gs->problem = problem;
    gs->method = method;
    gs->max_iterations = problem->max_iterations;
    gs->tolerance = problem->tol_gradient;
    gs->base_step_size = problem->base_step_size;
    gs->beta = problem->momentum_beta;
    gs->beta1 = 0.9;
    gs->beta2 = 0.999;
    gs->step_size_rule = 0;
    int n = problem->n_agents;
    gs->x = (DOVector**)calloc(n, sizeof(DOVector*));
    gs->x_prev = (DOVector**)calloc(n, sizeof(DOVector*));
    gs->gradient = (DOVector**)calloc(n, sizeof(DOVector*));
    gs->y_tracker = (DOVector**)calloc(n, sizeof(DOVector*));
    gs->dual_var = (DOVector**)calloc(n, sizeof(DOVector*));
    gs->step_sizes = (double*)calloc(n, sizeof(double));
    for(int i=0; i<n; i++) {
        int d = problem->n_global;
        gs->x[i] = do_vector_copy(problem->agents[i]->x);
        gs->x_prev[i] = do_vector_create(d);
        gs->gradient[i] = do_vector_create(d);
        gs->y_tracker[i] = do_vector_create(d);
        gs->dual_var[i] = do_vector_create(d);
        gs->step_sizes[i] = gs->base_step_size;
    }
    gs->history_length = 0;
    gs->loss_history = (double*)malloc(1000*sizeof(double));
    gs->grad_norm_history = (double*)malloc(1000*sizeof(double));
    gs->consensus_error_history = (double*)malloc(1000*sizeof(double));
    gs->iteration_count = (int*)calloc(1, sizeof(int));
    return gs;
}

void gradient_free(GradientState* gs) {
    if(!gs) return;
    int n = gs->problem ? gs->problem->n_agents : 0;
    for(int i=0; i<n; i++) {
        do_vector_free(gs->x[i]);
        do_vector_free(gs->x_prev[i]);
        do_vector_free(gs->gradient[i]);
        do_vector_free(gs->y_tracker[i]);
        do_vector_free(gs->dual_var[i]);
    }
    free(gs->x); free(gs->x_prev); free(gs->gradient);
    free(gs->y_tracker); free(gs->dual_var); free(gs->step_sizes);
    free(gs->loss_history);
    free(gs->grad_norm_history);
    free(gs->consensus_error_history);
    free(gs->iteration_count);
    free(gs);
}

/* ====================================================================
 * Distributed Gradient Descent (DGD)
 * Nedic & Ozdaglar (2009)
 *
 * x_i^{k+1} = sum_j W_{ij}*x_j^k - alpha_k * grad f_i(x_i^k)
 *
 * Two time scales: consensus (fast) + gradient (slow)
 * ==================================================================== */
void gradient_step_dgd(GradientState* gs) {
    if(!gs||!gs->problem) return;
    DOProblem* prob = gs->problem;
    int n = prob->n_agents;
    int d = prob->n_global;
    DOMatrix* W = prob->metropolis_weights;
    if(!W) return;

    /* Compute local gradients */
    for(int i=0; i<n; i++) {
        do_vector_copy_data(gs->x[i], gs->x_prev[i]);
        if(prob->agents[i] && prob->agents[i]->local_obj)
            do_objective_gradient(prob->agents[i]->local_obj,
                                   gs->x[i], gs->gradient[i]);
    }

    /* Update: x_i = sum_j W_{ij}(x_j - alpha*grad_j) */
    for(int i=0; i<n; i++) {
        do_vector_zero(gs->x[i]);
        for(int j=0; j<n; j++) {
            double wij = do_matrix_get(W, i, j);
            if(fabs(wij) > 1e-15) {
                for(int k=0; k<d; k++)
                    gs->x[i]->data[k] += wij*(
                        gs->x_prev[j]->data[k]
                        - gs->step_sizes[j]*gs->gradient[j]->data[k]);
            }
        }
        if(prob->agents[i]) {
            prob->agents[i]->local_loss = prob->agents[i]->local_obj ?
                do_objective_eval(prob->agents[i]->local_obj, gs->x[i]) : 0.0;
        }
    }
    gs->current_iteration++;
}

/* ====================================================================
 * EXTRA: Exact First-Order Algorithm
 * Shi, Ling, Wu, Yin (2015)
 *
 * x^{k+2} = (I+W)*x^{k+1} - W_tilde*x^k - alpha*(grad(x^{k+1})-grad(x^k))
 *
 * Uses two mixing matrices: W (doubly stochastic) and W_tilde = (I+W)/2
 * ==================================================================== */
void gradient_step_extra(GradientState* gs) {
    if(!gs||!gs->problem) return;
    DOProblem* prob = gs->problem;
    int n = prob->n_agents;
    DOMatrix* W = prob->metropolis_weights;
    if(!W||gs->current_iteration<1) {
        /* First step: plain DGD */
        gradient_step_dgd(gs);
        return;
    }

    /* Compute local gradients at current point */
    for(int i=0; i<n; i++) {
        if(prob->agents[i] && prob->agents[i]->local_obj)
            do_objective_gradient(prob->agents[i]->local_obj,
                                   gs->x[i], gs->gradient[i]);
    }

    /* EXTRA update:
       x^{k+1} = (I+W)*x^k - W_tilde*x^{k-1} - alpha*(grad(x^k)-grad(x^{k-1}))
       where W_tilde = (I+W)/2 */
    double alpha = gs->base_step_size;
    for(int i=0; i<n; i++) {
        DOVector* sum_j = do_vector_create(prob->n_global);
        for(int j=0; j<n; j++) {
            double wij = do_matrix_get(W, i, j);
            double wt_ij = (i==j ? 1.0 : 0.0) + wij;
            wt_ij *= 0.5;
            /* Contribution from (I+W)*x^k */
            double contrib = (i==j ? 1.0 : 0.0) + wij;
            for(int k=0; k<prob->n_global; k++)
                sum_j->data[k] += contrib*gs->x_prev[j]->data[k];
            /* Subtract W_tilde*x^{k-1} */
            for(int k=0; k<prob->n_global; k++)
                sum_j->data[k] -= wt_ij*gs->x[j]->data[k];
            /* Subtract alpha*(grad(x^k)-grad(x^{k-1})) */
        }
        /* Gradient difference term */
        for(int k=0; k<prob->n_global; k++)
            sum_j->data[k] -= alpha*(gs->gradient[i]->data[k]
                                     - gs->y_tracker[i]->data[k]);
        do_vector_copy_data(sum_j, gs->x[i]);
        do_vector_free(sum_j);
    }
    /* Save current gradients as previous for next step */
    for(int i=0; i<n; i++)
        do_vector_copy_data(gs->gradient[i], gs->y_tracker[i]);
    gs->current_iteration++;
}

/* ====================================================================
 * DIGing: Distributed Inexact Gradient + Gradient Tracking
 * Nedic, Olshevsky, Shi (2017) / Qu & Li (2018)
 *
 * x^{k+1} = W*(x^k - alpha*y^k)   [consensus + descent]
 * y^{k+1} = W*(y^k + grad(x^{k+1}) - grad(x^k))  [gradient tracking]
 * ==================================================================== */
void gradient_step_diging(GradientState* gs) {
    if(!gs||!gs->problem) return;
    DOProblem* prob = gs->problem;
    int n = prob->n_agents;
    DOMatrix* W = prob->metropolis_weights;
    if(!W) return;

    /* Save current x and compute gradients */
    for(int i=0; i<n; i++) {
        do_vector_copy_data(gs->x[i], gs->x_prev[i]);
        if(prob->agents[i] && prob->agents[i]->local_obj)
            do_objective_gradient(prob->agents[i]->local_obj,
                                   gs->x[i], gs->gradient[i]);
    }

    /* x-update: x_i = sum_j W_{ij}(x_j - alpha*y_tracker_j) */
    double alpha = gs->base_step_size;
    for(int i=0; i<n; i++) {
        do_vector_zero(gs->x[i]);
        for(int j=0; j<n; j++) {
            double wij = do_matrix_get(W, i, j);
            for(int k=0; k<prob->n_global; k++)
                gs->x[i]->data[k] += wij*(
                    gs->x_prev[j]->data[k]
                    - alpha*gs->y_tracker[j]->data[k]);
        }
    }

    /* y-update: y_i = sum_j W_{ij}(y_j + grad_j(x^{k+1})-grad_j(x^k)) */
    for(int i=0; i<n; i++) {
        DOVector* new_grad = do_vector_create(prob->n_global);
        if(prob->agents[i] && prob->agents[i]->local_obj)
            do_objective_gradient(prob->agents[i]->local_obj,
                                   gs->x[i], new_grad);
        do_vector_zero(gs->y_tracker[i]);
        for(int j=0; j<n; j++) {
            double wij = do_matrix_get(W, i, j);
            for(int k=0; k<prob->n_global; k++) {
                double grad_diff = new_grad->data[k] - gs->gradient[j]->data[k];
                gs->y_tracker[i]->data[k] += wij*(
                    gs->y_tracker[j]->data[k] + grad_diff);
            }
        }
        do_vector_free(new_grad);
    }
    gs->current_iteration++;
}

/* ====================================================================
 * Distributed Nesterov Accelerated Gradient
 * Qu & Li (2018) / Jakovetic et al. (2014)
 *
 * y^k = x^k + beta*(x^k - x^{k-1})                    [extrapolation]
 * x^{k+1} = W*(y^k - alpha*grad(y^k))                  [DGD step]
 * ==================================================================== */
void gradient_step_nesterov(GradientState* gs) {
    if(!gs||!gs->problem) return;
    DOProblem* prob = gs->problem;
    int n = prob->n_agents;
    DOMatrix* W = prob->metropolis_weights;
    if(!W) return;
    double beta = gs->beta;  /* Momentum coefficient */
    if(gs->current_iteration == 0) beta = 0.0;

    /* Extrapolation: y_i = x_i + beta*(x_i - x_i^{k-1}) */
    for(int i=0; i<n; i++) {
        do_vector_copy_data(gs->x[i], gs->x_prev[i]);
        for(int k=0; k<prob->n_global; k++)
            gs->x[i]->data[k] += beta*(gs->x[i]->data[k]
                                        - gs->y_tracker[i]->data[k]);
        do_vector_copy_data(gs->x[i], gs->y_tracker[i]);
    }

    /* Compute gradients at extrapolated point */
    for(int i=0; i<n; i++) {
        if(prob->agents[i] && prob->agents[i]->local_obj)
            do_objective_gradient(prob->agents[i]->local_obj,
                                   gs->x[i], gs->gradient[i]);
    }

    /* DGD step from extrapolated point */
    double alpha = gs->base_step_size;
    for(int i=0; i<n; i++) {
        do_vector_zero(gs->x[i]);
        for(int j=0; j<n; j++) {
            double wij = do_matrix_get(W, i, j);
            for(int k=0; k<prob->n_global; k++)
                gs->x[i]->data[k] += wij*(
                    gs->x_prev[j]->data[k]
                    - alpha*gs->gradient[j]->data[k]);
        }
    }
    gs->current_iteration++;
}

/* ====================================================================
 * Distributed Heavy-Ball Method
 *
 * x^{k+1} = W*x^k - alpha*grad(x^k) + beta*(x^k - x^{k-1})
 * ==================================================================== */
void gradient_step_heavy_ball(GradientState* gs) {
    if(!gs||!gs->problem) return;
    DOProblem* prob = gs->problem;
    int n = prob->n_agents;
    DOMatrix* W = prob->metropolis_weights;
    if(!W) return;

    /* Compute local gradients */
    for(int i=0; i<n; i++) {
        do_vector_copy_data(gs->x[i], gs->x_prev[i]);
        if(prob->agents[i] && prob->agents[i]->local_obj)
            do_objective_gradient(prob->agents[i]->local_obj,
                                   gs->x[i], gs->gradient[i]);
    }

    /* x^{k+1} = W*(x^k - alpha*grad(x^k)) + beta*(x^k - x^{k-1}) */
    double alpha = gs->base_step_size;
    double beta = gs->beta;
    for(int i=0; i<n; i++) {
        /* Consensus part */
        do_vector_zero(gs->x[i]);
        for(int j=0; j<n; j++) {
            double wij = do_matrix_get(W, i, j);
            for(int k=0; k<prob->n_global; k++)
                gs->x[i]->data[k] += wij*(
                    gs->x_prev[j]->data[k]
                    - alpha*gs->gradient[j]->data[k]);
        }
        /* Momentum */
        for(int k=0; k<prob->n_global; k++)
            gs->x[i]->data[k] += beta*(gs->x_prev[i]->data[k]
                                        - gs->y_tracker[i]->data[k]);
    }
    /* Save x^{k-1} for next iteration */
    for(int i=0; i<n; i++)
        do_vector_copy_data(gs->x_prev[i], gs->y_tracker[i]);
    gs->current_iteration++;
}

/* ====================================================================
 * Projected Gradient: x^{k+1} = Proj_X( sum_j W_{ij}(x_j^k - alpha*grad_j) )
 * ==================================================================== */
void gradient_step_projected(GradientState* gs) {
    gradient_step_dgd(gs);  /* DGD step */
    DOProblem* prob = gs->problem;
    if(!prob||!prob->box_constraints) return;
    /* Project onto box constraints */
    double* lb = prob->box_constraints->lower;
    double* ub = prob->box_constraints->upper;
    for(int i=0; i<prob->n_agents; i++) {
        if(!gs->x[i]) continue;
        for(int k=0; k<gs->x[i]->dim && k<prob->box_constraints->n; k++) {
            if(gs->x[i]->data[k] < lb[k]) gs->x[i]->data[k] = lb[k];
            if(gs->x[i]->data[k] > ub[k]) gs->x[i]->data[k] = ub[k];
        }
    }
}

/* ====================================================================
 * Proximal Gradient for composite: min f(x) + g(x) with g prox-friendly
 * x^{k+1} = prox_{alpha*g}( sum_j W_{ij}*x_j^k - alpha*grad_f(x_i^k) )
 * ==================================================================== */
void gradient_step_proximal(GradientState* gs) {
    if(!gs||!gs->problem) return;
    DOProblem* prob = gs->problem;
    int n = prob->n_agents;
    DOMatrix* W = prob->metropolis_weights;
    if(!W) return;
    double alpha = gs->base_step_size;

    /* Compute gradients of smooth part */
    for(int i=0; i<n; i++) {
        do_vector_copy_data(gs->x[i], gs->x_prev[i]);
        if(prob->agents[i] && prob->agents[i]->local_obj)
            do_objective_gradient(prob->agents[i]->local_obj,
                                   gs->x[i], gs->gradient[i]);
    }

    /* Consensus + gradient step */
    for(int i=0; i<n; i++) {
        DOVector* tmp = do_vector_create(prob->n_global);
        do_vector_zero(tmp);
        for(int j=0; j<n; j++) {
            double wij = do_matrix_get(W, i, j);
            for(int k=0; k<prob->n_global; k++)
                tmp->data[k] += wij*(
                    gs->x_prev[j]->data[k]
                    - alpha*gs->gradient[j]->data[k]);
        }
        /* Apply proximal operator */
        if(prob->agents[i] && prob->agents[i]->local_obj)
            do_objective_proximal(prob->agents[i]->local_obj,
                                   tmp, 1.0/alpha, gs->x[i]);
        else
            do_vector_copy_data(tmp, gs->x[i]);
        do_vector_free(tmp);
    }
    gs->current_iteration++;
}

/* ====================================================================
 * Step Size Rules
 * ==================================================================== */
double gradient_step_size_fixed(double alpha0, int k) {
    (void)k;
    return alpha0;
}
double gradient_step_size_sqrt(double alpha0, int k) {
    return alpha0/sqrt((double)(k+1));
}
double gradient_step_size_diminishing(double alpha0, int k) {
    return alpha0/((double)(k+1));
}
double gradient_step_size_nesterov_rule(double L, double mu, int k) {
    (void)k;
    double q = mu/L;
    if(q < 1e-15) return 1.0/L;
    /* Optimal constant step for strongly convex: 2/(L+mu) */
    return 2.0/(L+mu);
}
double gradient_step_size_polyak(const DOVector* grad, double fx,
                                  double f_star, int k) {
    (void)k;
    double grad_norm_sq = do_vector_dot(grad, grad);
    if(grad_norm_sq < 1e-15) return 0.0;
    return (fx-f_star)/grad_norm_sq;
}

/* ====================================================================
 * Run and Accessors
 * ==================================================================== */
int gradient_run(GradientState* gs) {
    if(!gs) return -1;
    while(gs->current_iteration < gs->max_iterations && !gs->converged) {
        switch(gs->method) {
            case GRAD_DGD_FIXED:         gradient_step_dgd(gs); break;
            case GRAD_EXTRA:             gradient_step_extra(gs); break;
            case GRAD_DIGING:            gradient_step_diging(gs); break;
            case GRAD_NESTEROV:          gradient_step_nesterov(gs); break;
            case GRAD_HEAVY_BALL:        gradient_step_heavy_ball(gs); break;
            case GRAD_PROJECTED:         gradient_step_projected(gs); break;
            case GRAD_PROXIMAL:          gradient_step_proximal(gs); break;
            default:                     gradient_step_dgd(gs); break;
        }
        /* Check convergence: max gradient norm */
        double max_gn = 0.0;
        for(int i=0; i<gs->problem->n_agents; i++)
            if(gs->gradient[i]) {
                double gn = do_vector_norm2(gs->gradient[i]);
                if(gn > max_gn) max_gn = gn;
            }
        if(max_gn < gs->tolerance) gs->converged = true;
    }
    return gs->current_iteration;
}

DOVector* gradient_get_x(const GradientState* gs, int agent) {
    if(!gs||agent<0) return NULL;
    int n = gs->problem ? gs->problem->n_agents : 0;
    if(agent >= n) return NULL;
    return gs->x[agent];
}

double gradient_consensus_error(const GradientState* gs) {
    if(!gs||!gs->problem||gs->problem->n_agents<2) return 0.0;
    double max_err = 0.0;
    int n = gs->problem->n_agents;
    for(int i=0; i<n; i++) {
        for(int j=i+1; j<n; j++) {
            DOVector* diff = do_vector_copy(gs->x[i]);
            do_vector_sub(diff, gs->x[j]);
            double ne = do_vector_norm2(diff);
            if(ne > max_err) max_err = ne;
            do_vector_free(diff);
        }
    }
    return max_err;
}
