/* Distributed ADMM: Applications include smart grid economic dispatch,
 * federated learning model aggregation, and multi-robot task assignment.
 * Reference: Boyd et al. (2011) - Distributed Optimization via ADMM */
#include "dist_opt_admm.h"
#include "dist_opt_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ====================================================================
 * ADMM State Management
 * ==================================================================== */
ADMMState* admm_create(DOProblem* problem, ADMMVariant variant) {
    ADMMState* as = (ADMMState*)calloc(1, sizeof(ADMMState));
    if(!as) return NULL;
    as->problem = problem;
    as->variant = variant;
    as->n_agents = problem->n_agents;
    as->n_vars = problem->n_global;
    as->rho = problem->admm_rho;
    as->rho_min = 0.01;
    as->rho_max = 100.0;
    as->alpha_relax = 1.0;
    as->abs_tol = problem->tol_primal;
    as->rel_tol = problem->tol_dual;
    as->max_iterations = problem->max_iterations;
    as->agents = (ADMMAgentState**)calloc(as->n_agents,
                                            sizeof(ADMMAgentState*));
    for(int i=0; i<as->n_agents; i++) {
        ADMMAgentState* ag = (ADMMAgentState*)calloc(1, sizeof(ADMMAgentState));
        ag->agent_id = i;
        ag->x = do_vector_create(as->n_vars);
        ag->x_prev = do_vector_create(as->n_vars);
        ag->z = do_vector_create(as->n_vars);
        ag->z_prev = do_vector_create(as->n_vars);
        ag->u = do_vector_create(as->n_vars);  /* Scaled dual variable */
        ag->rho_local = as->rho;
        /* Initialize x from problem agent */
        if(problem->agents[i] && problem->agents[i]->x)
            do_vector_copy_data(problem->agents[i]->x, ag->x);
        as->agents[i] = ag;
    }
    as->rho_per_agent = (double*)calloc(as->n_agents, sizeof(double));
    for(int i=0; i<as->n_agents; i++)
        as->rho_per_agent[i] = as->rho;
    as->history_capacity = 1000;
    as->primal_residual_history = (double*)malloc(1000*sizeof(double));
    as->dual_residual_history = (double*)malloc(1000*sizeof(double));
    as->objective_history = (double*)malloc(1000*sizeof(double));
    as->communication_weights = problem->metropolis_weights ?
        do_matrix_copy(problem->metropolis_weights) : NULL;
    return as;
}

void admm_free(ADMMState* as) {
    if(!as) return;
    for(int i=0; i<as->n_agents; i++) {
        ADMMAgentState* ag = as->agents[i];
        if(ag) {
            do_vector_free(ag->x);
            do_vector_free(ag->x_prev);
            do_vector_free(ag->z);
            do_vector_free(ag->z_prev);
            do_vector_free(ag->u);
            free(ag);
        }
    }
    free(as->agents);
    free(as->rho_per_agent);
    free(as->primal_residual_history);
    free(as->dual_residual_history);
    free(as->objective_history);
    if(as->communication_weights) do_matrix_free(as->communication_weights);
    free(as);
}

void admm_reset(ADMMState* as) {
    if(!as) return;
    as->current_iteration = 0;
    as->converged = false;
    as->history_length = 0;
    for(int i=0; i<as->n_agents; i++) {
        ADMMAgentState* ag = as->agents[i];
        if(!ag) continue;
        do_vector_zero(ag->u);
        do_vector_zero(ag->z);
        if(as->problem->agents[i] && as->problem->agents[i]->x)
            do_vector_copy_data(as->problem->agents[i]->x, ag->x);
    }
}

/* ====================================================================
 * Consensus ADMM
 * min sum_i f_i(x_i)  s.t. x_i = z (consensus)
 *
 * x_i^{k+1} = argmin_x f_i(x) + (rho/2)*||x - z^k + u_i^k||^2
 * z^{k+1}   = (1/n) * sum_i (x_i^{k+1} + u_i^k)
 * u_i^{k+1} = u_i^k + x_i^{k+1} - z^{k+1}
 * ==================================================================== */

/* x-minimization (proximal step for each agent's local objective) */
void admm_update_x(ADMMState* as, int agent_id) {
    if(!as||agent_id<0||agent_id>=as->n_agents) return;
    ADMMAgentState* ag = as->agents[agent_id];
    DOProblem* prob = as->problem;
    double rho = ag->rho_local;

    /* Target for proximal: v = z - u */
    DOVector* v = do_vector_copy(ag->z);
    do_vector_sub(v, ag->u);

    /* Save previous x */
    do_vector_copy_data(ag->x, ag->x_prev);

    /* x^{k+1} = prox_{f/rho}(z^k - u^k) */
    if(prob->agents[agent_id] && prob->agents[agent_id]->local_obj) {
        do_objective_proximal(prob->agents[agent_id]->local_obj,
                               v, rho, ag->x);
    } else {
        /* No local objective: x = z - u */
        do_vector_copy_data(v, ag->x);
    }
    do_vector_free(v);

    /* Compute local objective value */
    if(prob->agents[agent_id] && prob->agents[agent_id]->local_obj)
        ag->local_obj_val = do_objective_eval(
            prob->agents[agent_id]->local_obj, ag->x);
}

/* z-update: average of (x_i + u_i) across all agents */
void admm_update_z(ADMMState* as, int agent_id) {
    if(!as) return;
    (void)agent_id;
    /* In centralized consensus ADMM, z is the same for all agents.
       z^{k+1} = (1/n) * sum_i (x_i^{k+1} + u_i^k) */
    DOVector* z_new = do_vector_create(as->n_vars);
    for(int i=0; i<as->n_agents; i++) {
        ADMMAgentState* ag = as->agents[i];
        for(int j=0; j<as->n_vars; j++)
            z_new->data[j] += ag->x->data[j] + ag->u->data[j];
    }
    do_vector_scale(z_new, 1.0/as->n_agents);

    /* Distribute to all agents */
    for(int i=0; i<as->n_agents; i++) {
        do_vector_copy_data(as->agents[i]->z, as->agents[i]->z_prev);
        do_vector_copy_data(z_new, as->agents[i]->z);
    }
    do_vector_free(z_new);
}

/* Dual update (scaled form): u_i^{k+1} = u_i^k + x_i^{k+1} - z^{k+1} */
void admm_update_u(ADMMState* as, int agent_id) {
    if(!as||agent_id<0||agent_id>=as->n_agents) return;
    ADMMAgentState* ag = as->agents[agent_id];
    for(int j=0; j<as->n_vars; j++)
        ag->u->data[j] += ag->x->data[j] - ag->z->data[j];
}

/* Full consensus ADMM iteration */
void admm_step_consensus(ADMMState* as) {
    if(!as) return;
    /* x-update (parallel, each agent independently) */
    for(int i=0; i<as->n_agents; i++)
        admm_update_x(as, i);
    /* z-update (coordinated: needs global average) */
    admm_update_z(as, 0);
    /* u-update (parallel) */
    for(int i=0; i<as->n_agents; i++)
        admm_update_u(as, i);
    as->current_iteration++;
    admm_compute_residuals(as);
}

/* ====================================================================
 * Decentralized ADMM (no central z, agents communicate with neighbors)
 * Based on Mota et al. (2013) D-ADMM
 *
 * Each agent maintains its own local z_i, and they mix via consensus.
 * ==================================================================== */
void admm_step_decentralized(ADMMState* as) {
    if(!as) return;
    DOMatrix* W = as->communication_weights;
    if(!W) {
        admm_step_consensus(as);
        return;
    }

    /* x-update (parallel, same as consensus ADMM) */
    for(int i=0; i<as->n_agents; i++)
        admm_update_x(as, i);

    /* z-update with neighbor mixing: z_i = sum_j W_{ij}*z_j + x_i - x_i^{prev} */
    for(int i=0; i<as->n_agents; i++) {
        ADMMAgentState* ag = as->agents[i];
        do_vector_copy_data(ag->z, ag->z_prev);
        do_vector_zero(ag->z);
        for(int j=0; j<as->n_agents; j++) {
            double wij = do_matrix_get(W, i, j);
            if(fabs(wij) > 1e-15) {
                for(int k=0; k<as->n_vars; k++)
                    ag->z->data[k] += wij*as->agents[j]->z_prev->data[k];
            }
        }
        /* Correction term */
        for(int k=0; k<as->n_vars; k++)
            ag->z->data[k] += ag->x->data[k] - ag->x_prev->data[k];
    }

    /* u-update (parallel) */
    for(int i=0; i<as->n_agents; i++) {
        ADMMAgentState* ag = as->agents[i];
        for(int k=0; k<as->n_vars; k++)
            ag->u->data[k] += ag->x->data[k] - ag->z->data[k];
    }

    as->current_iteration++;
    admm_compute_residuals(as);
}

/* ====================================================================
 * Sharing ADMM for resource allocation:
 * min sum_i f_i(x_i)  s.t. sum_i x_i = b (resource constraint)
 * ==================================================================== */
void admm_step_sharing(ADMMState* as) {
    if(!as) return;
    /* x_i^{k+1} = argmin f_i(x_i) + rho/2*||x_i - x_i^k + xbar^k - z^k + u^k||^2 */
    /* First compute averages */
    DOVector* xbar = do_vector_create(as->n_vars);
    DOVector* z = do_vector_create(as->n_vars);
    for(int i=0; i<as->n_agents; i++) {
        do_vector_add(xbar, as->agents[i]->x);
        do_vector_add(z, as->agents[i]->z);
    }
    do_vector_scale(xbar, 1.0/as->n_agents);
    do_vector_scale(z, 1.0/as->n_agents);

    /* x-update per agent */
    for(int i=0; i<as->n_agents; i++) {
        ADMMAgentState* ag = as->agents[i];
        DOVector* v = do_vector_create(as->n_vars);
        /* v = -x_i^k + xbar^k - z^k + u^k -> simplified */
        for(int k=0; k<as->n_vars; k++)
            v->data[k] = xbar->data[k] - z->data[k] + ag->u->data[k];
        if(as->problem->agents[i] && as->problem->agents[i]->local_obj)
            do_objective_proximal(as->problem->agents[i]->local_obj,
                                   v, ag->rho_local, ag->x);
        else
            do_vector_copy_data(v, ag->x);
        do_vector_free(v);
    }

    /* z-update: z = (rho*xbar + lambda)/rho */
    /* u-update: u_i += x_i - z */
    for(int i=0; i<as->n_agents; i++) {
        ADMMAgentState* ag = as->agents[i];
        for(int k=0; k<as->n_vars; k++)
            ag->u->data[k] += ag->x->data[k] - z->data[k];
    }

    do_vector_free(xbar);
    do_vector_free(z);
    as->current_iteration++;
}

/* ====================================================================
 * Residual Computation and Convergence Checking
 * ==================================================================== */
void admm_compute_residuals(ADMMState* as) {
    if(!as) return;
    double max_primal = 0.0;
    double max_dual = 0.0;

    for(int i=0; i<as->n_agents; i++) {
        ADMMAgentState* ag = as->agents[i];
        /* Primal residual: r_i = x_i - z_i */
        double r_norm = 0.0;
        for(int k=0; k<as->n_vars; k++) {
            double d = ag->x->data[k] - ag->z->data[k];
            r_norm += d*d;
        }
        r_norm = sqrt(r_norm);
        if(r_norm > max_primal) max_primal = r_norm;
        ag->primal_residual = r_norm;

        /* Dual residual: s_i = -rho*(z_i - z_i^{prev}) */
        double s_norm = 0.0;
        for(int k=0; k<as->n_vars; k++) {
            double d = ag->rho_local*(ag->z->data[k] - ag->z_prev->data[k]);
            s_norm += d*d;
        }
        s_norm = sqrt(s_norm);
        if(s_norm > max_dual) max_dual = s_norm;
        ag->dual_residual = s_norm;
    }

    as->max_primal_residual = max_primal;
    as->max_dual_residual = max_dual;

    /* Record history */
    if(as->history_length < as->history_capacity) {
        as->primal_residual_history[as->history_length] = max_primal;
        as->dual_residual_history[as->history_length] = max_dual;
        /* Compute total objective */
        double obj = 0.0;
        for(int i=0; i<as->n_agents; i++) {
            if(as->problem->agents[i] && as->problem->agents[i]->local_obj)
                obj += do_objective_eval(
                    as->problem->agents[i]->local_obj, as->agents[i]->x);
        }
        as->objective_history[as->history_length] = obj;
        as->history_length++;
    }

    /* Check convergence */
    double eps_pri = as->abs_tol + as->rel_tol*fmax(
        do_vector_norm2(as->agents[0]->x),
        do_vector_norm2(as->agents[0]->z));
    double eps_dual = as->abs_tol + as->rel_tol*
        do_vector_norm2(as->agents[0]->u)*as->rho;
    if(max_primal < eps_pri && max_dual < eps_dual)
        as->converged = true;
}

bool admm_check_convergence(ADMMState* as) {
    return as ? as->converged : false;
}

double admm_get_primal_residual(const ADMMState* as) {
    return as ? as->max_primal_residual : -1.0;
}

double admm_get_dual_residual(const ADMMState* as) {
    return as ? as->max_dual_residual : -1.0;
}

/* ====================================================================
 * Adaptive Penalty Parameter
 * Boyd et al. (2011) Section 3.4.1
 *
 * If ||r|| > mu*||s||: increase rho (primal too large)
 * If ||s|| > mu*||r||: decrease rho (dual too large)
 * ==================================================================== */
void admm_adapt_rho(ADMMState* as) {
    if(!as) return;
    double r = as->max_primal_residual;
    double s = as->max_dual_residual;
    double mu = 10.0;  /* Typical: factor of 10 */

    if(r > mu*s && as->rho < as->rho_max) {
        as->rho *= 2.0;
        /* Rescale dual variable: u_i <- u_i / 2 */
        for(int i=0; i<as->n_agents; i++)
            do_vector_scale(as->agents[i]->u, 0.5);
    } else if(s > mu*r && as->rho > as->rho_min) {
        as->rho *= 0.5;
        /* Rescale dual variable: u_i <- u_i * 2 */
        for(int i=0; i<as->n_agents; i++)
            do_vector_scale(as->agents[i]->u, 2.0);
    }
}

/* ====================================================================
 * ADMM for Specific Problems
 * ==================================================================== */

/* LASSO: f_i(x) = 0.5*||A_i*x - b_i||^2 + lambda*||x||_1
   prox_f(v) = soft-thresholding(G*x + c) */
void admm_lasso_x_update(ADMMState* as, int agent_id, double lambda) {
    if(!as||agent_id<0||agent_id>=as->n_agents) return;
    ADMMAgentState* ag = as->agents[agent_id];
    double rho = ag->rho_local;

    /* v = z - u: target for prox */
    DOVector* v = do_vector_copy(ag->z);
    do_vector_sub(v, ag->u);

    /* For LASSO, we need: x = prox_{lambda*||.||_1/rho}(G*v + c)
       where G = (A'A + rho*I)^{-1}, c = A'b/(...) */
    /* Simplified: use ISTA-like iteration for the prox step */
    DOVector* grad = do_vector_create(as->n_vars);
    if(as->problem->agents[agent_id] && as->problem->agents[agent_id]->local_obj)
        do_objective_gradient(as->problem->agents[agent_id]->local_obj,
                               v, grad);

    /* Gradient descent on augmented Lagrangian */
    for(int k=0; k<as->n_vars; k++)
        ag->x->data[k] = v->data[k] - grad->data[k]/rho;

    /* Soft threshold */
    for(int k=0; k<as->n_vars; k++)
        ag->x->data[k] = do_soft_threshold_scalar(ag->x->data[k], lambda/rho);

    do_vector_free(v);
    do_vector_free(grad);
}

/* QP: f_i(x) = 0.5*x'P_i*x + q_i'x s.t. l <= x <= u */
void admm_qp_x_update(ADMMState* as, int agent_id) {
    /* Same as consensus ADMM x-update with box constraints */
    admm_update_x(as, agent_id);
    /* Apply box constraints if present */
    if(as->problem->box_constraints) {
        ADMMAgentState* ag = as->agents[agent_id];
        double* lb = as->problem->box_constraints->lower;
        double* ub = as->problem->box_constraints->upper;
        for(int k=0; k<as->n_vars && k<as->problem->box_constraints->n; k++) {
            if(ag->x->data[k] < lb[k]) ag->x->data[k] = lb[k];
            if(ag->x->data[k] > ub[k]) ag->x->data[k] = ub[k];
        }
    }
}

/* ====================================================================
 * Run to Convergence
 * ==================================================================== */
int admm_run(ADMMState* as) {
    if(!as) return -1;
    while(!as->converged && as->current_iteration < as->max_iterations) {
        switch(as->variant) {
            case ADMM_CONSENSUS:
                admm_step_consensus(as); break;
            case ADMM_DISTRIBUTED_CONSENSUS:
                admm_step_decentralized(as); break;
            case ADMM_SHARING:
                admm_step_sharing(as); break;
            default:
                admm_step_consensus(as); break;
        }
        /* Adaptive rho every 10 iterations */
        if(as->current_iteration % 10 == 0)
            admm_adapt_rho(as);
    }
    return as->current_iteration;
}

/* ====================================================================
 * Accessors
 * ==================================================================== */
DOVector* admm_get_x(const ADMMState* as, int agent) {
    if(!as||agent<0||agent>=as->n_agents) return NULL;
    return as->agents[agent]->x;
}

DOVector* admm_get_z(const ADMMState* as, int agent) {
    if(!as||agent<0||agent>=as->n_agents) return NULL;
    return as->agents[agent]->z;
}

DOVector* admm_get_u(const ADMMState* as, int agent) {
    if(!as||agent<0||agent>=as->n_agents) return NULL;
    return as->agents[agent]->u;
}

double admm_get_objective(const ADMMState* as) {
    if(!as||as->history_length==0) return 0.0;
    return as->objective_history[as->history_length-1];
}

void admm_get_history(const ADMMState* as, double** primal,
                       double** dual, double** obj, int* len) {
    if(!as) return;
    if(primal) *primal = as->primal_residual_history;
    if(dual) *dual = as->dual_residual_history;
    if(obj) *obj = as->objective_history;
    if(len) *len = as->history_length;
}

void admm_warm_start(ADMMState* as, const DOVector** initial_x) {
    if(!as||!initial_x) return;
    for(int i=0; i<as->n_agents; i++)
        if(initial_x[i])
            do_vector_copy_data(initial_x[i], as->agents[i]->x);
}

void admm_continuation(ADMMState* as, double rho_initial, double rho_final,
                        int stages) {
    if(!as||stages<1) return;
    double factor = pow(rho_final/rho_initial, 1.0/stages);
    as->rho = rho_initial;
    for(int s=0; s<stages; s++) {
        admm_run(as);
        as->rho *= factor;
        as->converged = false;
    }
}
