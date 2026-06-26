#include "dist_opt_consensus.h"
#include "dist_opt_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ====================================================================
 * Consensus State Management
 * ==================================================================== */
ConsensusState* consensus_create(int n_agents, int dim,
                                  ConsensusAlgorithm algo) {
    ConsensusState* cs = (ConsensusState*)calloc(1, sizeof(ConsensusState));
    if(!cs) return NULL;
    cs->n_agents = n_agents;
    cs->dim = dim;
    cs->algorithm = algo;
    cs->max_iterations = 10000;
    cs->tolerance = 1e-6;
    cs->mixing_step = 0.1;
    cs->agent_states = (DOVector**)calloc(n_agents, sizeof(DOVector*));
    cs->agent_states_prev = (DOVector**)calloc(n_agents, sizeof(DOVector*));
    for(int i=0; i<n_agents; i++) {
        cs->agent_states[i] = do_vector_create(dim);
        cs->agent_states_prev[i] = do_vector_create(dim);
    }
    cs->history_capacity = 1000;
    cs->disagreement_history = (double*)malloc(1000*sizeof(double));
    cs->history_length = 0;
    cs->current_disagreement = 1e10;
    cs->converged = false;
    return cs;
}

void consensus_free(ConsensusState* cs) {
    if(!cs) return;
    for(int i=0; i<cs->n_agents; i++) {
        do_vector_free(cs->agent_states[i]);
        do_vector_free(cs->agent_states_prev[i]);
    }
    free(cs->agent_states);
    free(cs->agent_states_prev);
    if(cs->W) do_matrix_free(cs->W);
    if(cs->L) do_matrix_free(cs->L);
    free(cs->disagreement_history);
    free(cs);
}

void consensus_reset(ConsensusState* cs) {
    if(!cs) return;
    cs->iterations_elapsed = 0;
    cs->converged = false;
    cs->history_length = 0;
}

/* ====================================================================
 * Mixing Matrix Construction
 * ==================================================================== */

/* Metropolis-Hastings weights: w_ij = 1/(1+max(d_i,d_j)) for i~=j */
DOMatrix* consensus_build_metropolis(const DOMatrix* adjacency) {
    if(!adjacency) return NULL;
    int n = adjacency->rows;
    /* Compute degrees */
    int* deg = (int*)calloc(n, sizeof(int));
    for(int i=0; i<n; i++)
        for(int j=0; j<n; j++)
            if(do_matrix_get(adjacency,i,j) > 0.5 && i!=j)
                deg[i]++;
    DOMatrix* W = do_matrix_create(n, n);
    for(int i=0; i<n; i++) {
        double row_sum = 0.0;
        for(int j=0; j<n; j++) {
            if(i == j) continue;
            if(do_matrix_get(adjacency,i,j) > 0.5) {
                double w = 1.0/(1.0+fmax(deg[i], deg[j]));
                do_matrix_set(W,i,j,w);
                row_sum += w;
            }
        }
        do_matrix_set(W,i,i,1.0-row_sum);
    }
    free(deg);
    return W;
}

/* Laplacian-based: W = I - alpha*L, where L = D - A */
DOMatrix* consensus_build_laplacian_weights(const DOMatrix* laplacian,
                                              double alpha) {
    if(!laplacian) return NULL;
    int n = laplacian->rows;
    DOMatrix* W = do_matrix_create(n, n);
    for(int i=0; i<n; i++) {
        for(int j=0; j<n; j++) {
            double val = (i==j) ? 1.0 : 0.0;
            val -= alpha*do_matrix_get(laplacian,i,j);
            do_matrix_set(W,i,j,val);
        }
    }
    return W;
}

/* Uniform weights: each neighbor gets equal share */
DOMatrix* consensus_build_uniform_weights(const DOMatrix* adjacency) {
    if(!adjacency) return NULL;
    int n = adjacency->rows;
    DOMatrix* W = do_matrix_create(n, n);
    for(int i=0; i<n; i++) {
        int deg = 0;
        for(int j=0; j<n; j++)
            if(i!=j && do_matrix_get(adjacency,i,j) > 0.5)
                deg++;
        if(deg == 0) {
            do_matrix_set(W,i,i,1.0);
        } else {
            double w = 1.0/(deg+1);
            do_matrix_set(W,i,i,w);
            for(int j=0; j<n; j++)
                if(i!=j && do_matrix_get(adjacency,i,j) > 0.5)
                    do_matrix_set(W,i,j,w);
        }
    }
    return W;
}

/* Optimal FDLA weights via semidefinite programming relaxation (simplified) */
DOMatrix* consensus_build_optimal_weights(const DOMatrix* adjacency) {
    /* Fallback: use Metropolis which is near-optimal for many graphs */
    return consensus_build_metropolis(adjacency);
}

/* Max-degree weights: w_ij = 1/(d_max+1) for neighbors */
DOMatrix* consensus_build_max_degree_weights(const DOMatrix* adjacency) {
    if(!adjacency) return NULL;
    int n = adjacency->rows;
    int dmax = 0;
    for(int i=0; i<n; i++) {
        int deg = 0;
        for(int j=0; j<n; j++)
            if(i!=j && do_matrix_get(adjacency,i,j) > 0.5) deg++;
        if(deg > dmax) dmax = deg;
    }
    double w = 1.0/(dmax+1);
    DOMatrix* W = do_matrix_create(n, n);
    for(int i=0; i<n; i++) {
        do_matrix_set(W,i,i,1.0);
        for(int j=0; j<n; j++)
            if(i!=j && do_matrix_get(adjacency,i,j) > 0.5) {
                do_matrix_set(W,i,j,w);
                do_matrix_set(W,i,i,do_matrix_get(W,i,i)-w);
            }
    }
    return W;
}

/* ====================================================================
 * Consensus Steps
 * ==================================================================== */

/* Average consensus: x_i^{k+1} = sum_j W_{ij} * x_j^k */
void consensus_step_average(ConsensusState* cs) {
    if(!cs||!cs->W) return;
    int n = cs->n_agents;
    int d = cs->dim;
    /* Save previous states */
    for(int i=0; i<n; i++)
        do_vector_copy_data(cs->agent_states[i], cs->agent_states_prev[i]);
    /* Update each agent */
    for(int i=0; i<n; i++) {
        do_vector_zero(cs->agent_states[i]);
        for(int j=0; j<n; j++) {
            double wij = do_matrix_get(cs->W,i,j);
            if(fabs(wij) > 1e-15) {
                for(int k=0; k<d; k++)
                    cs->agent_states[i]->data[k] +=
                        wij*cs->agent_states_prev[j]->data[k];
            }
        }
    }
    /* Compute disagreement */
    double dis = 0.0;
    for(int i=0; i<n; i++) {
        DOVector* diff = do_vector_copy(cs->agent_states[i]);
        /* Compare with average */
        for(int k=0; k<d; k++) {
            double avg = 0.0;
            for(int j=0; j<n; j++)
                avg += cs->agent_states[j]->data[k];
            avg /= n;
            diff->data[k] -= avg;
        }
        double nd = do_vector_norm2(diff);
        if(nd > dis) dis = nd;
        do_vector_free(diff);
    }
    cs->current_disagreement = dis;
    cs->iterations_elapsed++;
    /* Record history */
    if(cs->history_length < cs->history_capacity)
        cs->disagreement_history[cs->history_length++] = dis;
    if(dis < cs->tolerance) cs->converged = true;
}

/* Max consensus: x_i = max_{j in N(i)} x_j */
void consensus_step_max(ConsensusState* cs) {
    if(!cs) return;
    int n = cs->n_agents;
    int d = cs->dim;
    for(int i=0; i<n; i++)
        do_vector_copy_data(cs->agent_states[i], cs->agent_states_prev[i]);
    for(int i=0; i<n; i++) {
        for(int k=0; k<d; k++) {
            double max_val = cs->agent_states_prev[i]->data[k];
            for(int j=0; j<n; j++)
                if(do_matrix_get(cs->W?cs->W:NULL,i,j) > 1e-15
                   || (cs->W==NULL && i==j)) {
                    double v = cs->agent_states_prev[j]->data[k];
                    if(v > max_val) max_val = v;
                }
            cs->agent_states[i]->data[k] = max_val;
        }
    }
    cs->iterations_elapsed++;
}

/* Min consensus */
void consensus_step_min(ConsensusState* cs) {
    if(!cs) return;
    int n = cs->n_agents;
    int d = cs->dim;
    for(int i=0; i<n; i++)
        do_vector_copy_data(cs->agent_states[i], cs->agent_states_prev[i]);
    for(int i=0; i<n; i++) {
        for(int k=0; k<d; k++) {
            double min_val = cs->agent_states_prev[i]->data[k];
            for(int j=0; j<n; j++)
                if(cs->W ? do_matrix_get(cs->W,i,j)>1e-15 : i==j) {
                    double v = cs->agent_states_prev[j]->data[k];
                    if(v < min_val) min_val = v;
                }
            cs->agent_states[i]->data[k] = min_val;
        }
    }
    cs->iterations_elapsed++;
}

/* Push-sum for column-stochastic matrices (directed graphs) */
void consensus_step_push_sum(ConsensusState* cs,
                              const DOMatrix* row_stochastic,
                              const DOMatrix* column_stochastic) {
    /* Push-sum: each node maintains (x_i, w_i)
       x_i(t+1) = sum_j P_{ij}*x_j(t)
       w_i(t+1) = sum_j P_{ij}*w_j(t)
       estimate = x_i/w_i */
    (void)row_stochastic;
    (void)column_stochastic;
    /* Fallback to average consensus */
    consensus_step_average(cs);
}

/* Run consensus to convergence */
int consensus_run(ConsensusState* cs) {
    if(!cs) return -1;
    while(!cs->converged && cs->iterations_elapsed < cs->max_iterations) {
        switch(cs->algorithm) {
            case CS_MAX_CONSENSUS: consensus_step_max(cs); break;
            case CS_MIN_CONSENSUS: consensus_step_min(cs); break;
            default: consensus_step_average(cs); break;
        }
    }
    return cs->iterations_elapsed;
}

/* ====================================================================
 * Accessors
 * ==================================================================== */
double consensus_get_disagreement(const ConsensusState* cs) {
    return cs ? cs->current_disagreement : -1.0;
}
bool consensus_has_converged(const ConsensusState* cs) {
    return cs ? cs->converged : false;
}
DOVector* consensus_get_state(const ConsensusState* cs, int agent) {
    if(!cs||agent<0||agent>=cs->n_agents) return NULL;
    return cs->agent_states[agent];
}
void consensus_set_state(ConsensusState* cs, int agent, const DOVector* v) {
    if(!cs||agent<0||agent>=cs->n_agents||!v||v->dim!=cs->dim) return;
    do_vector_copy_data(v, cs->agent_states[agent]);
}
DOVector* consensus_get_average(const ConsensusState* cs) {
    if(!cs||cs->n_agents==0) return NULL;
    DOVector* avg = do_vector_create(cs->dim);
    for(int i=0; i<cs->n_agents; i++)
        do_vector_add(avg, cs->agent_states[i]);
    do_vector_scale(avg, 1.0/cs->n_agents);
    return avg;
}
void consensus_get_history(const ConsensusState* cs, double** hist, int* len) {
    if(!cs) return;
    if(hist) *hist = cs->disagreement_history;
    if(len) *len = cs->history_length;
}

/* ====================================================================
 * Advanced: Chebyshev Accelerated Consensus
 * Uses Chebyshev polynomial of the mixing matrix to damp slow modes.
 * Reference: Auzinger & Melenk (2011), adapted from Arioli & Scott (2014)
 * ==================================================================== */
void consensus_chebyshev_accelerated(ConsensusState* cs) {
    if(!cs||!cs->W) return;
    /* Chebyshev semi-iterative method requires spectral bounds.
       We estimate rho = 1-lambda_2 via power method on (W - I). */
    /* Simplified: use over-relaxation */
    double omega = 1.5;  /* Over-relaxation parameter */
    /* x^{k+1/2} = W*x^k */
    consensus_step_average(cs);
    /* x^{k+1} = omega*x^{k+1/2} + (1-omega)*x^k */
    for(int i=0; i<cs->n_agents; i++) {
        for(int k=0; k<cs->dim; k++) {
            cs->agent_states[i]->data[k] =
                omega*cs->agent_states[i]->data[k]
                + (1.0-omega)*cs->agent_states_prev[i]->data[k];
        }
    }
}

/* Dynamic average consensus: track average of time-varying inputs r_i(t) */
void consensus_dynamic_average_step(ConsensusState* cs,
                                     const DOVector** input_signals) {
    if(!cs||!cs->W||!input_signals) return;
    int n = cs->n_agents;
    int d = cs->dim;
    for(int i=0; i<n; i++)
        do_vector_copy_data(cs->agent_states[i], cs->agent_states_prev[i]);
    /* x_i(k+1) = x_i(k) + sum_j W_{ij}*x_j(k) + (r_i(k+1)-r_i(k)) */
    for(int i=0; i<n; i++) {
        /* Consensus component */
        for(int k=0; k<d; k++) {
            double cons = 0.0;
            for(int j=0; j<n; j++)
                cons += do_matrix_get(cs->W,i,j)*cs->agent_states_prev[j]->data[k];
            cs->agent_states[i]->data[k] = cs->agent_states_prev[i]->data[k];
            /* input delta */
            if(input_signals[i])
                cs->agent_states[i]->data[k] +=
                    input_signals[i]->data[k] - cs->agent_states_prev[i]->data[k];
        }
    }
}

/* ====================================================================
 * Spectral Analysis
 * ==================================================================== */

/* Algebraic connectivity (Fiedler eigenvalue) via inverse power method */
double consensus_algebraic_connectivity(const DOMatrix* laplacian) {
    if(!laplacian||laplacian->rows!=laplacian->cols) return 0.0;
    int n = laplacian->rows;
    DOVector* v = do_vector_create(n);
    DOVector* w = do_vector_create(n);
    /* Start with random, orthogonal to ones */
    for(int i=0; i<n; i++) v->data[i] = (double)rand()/RAND_MAX - 0.5;
    double mean = 0.0;
    for(int i=0; i<n; i++) mean += v->data[i];
    mean /= n;
    for(int i=0; i<n; i++) v->data[i] -= mean;
    double nv = do_vector_norm2(v);
    if(nv > 1e-15) do_vector_scale(v, 1.0/nv);

    /* Inverse power iteration: solve L*w = v approximately */
    double lambda = 0.0;
    for(int iter=0; iter<30; iter++) {
        /* Simple Jacobi-like iteration for L*w = v */
        do_vector_copy_data(v, w);
        for(int inner=0; inner<20; inner++) {
            for(int i=0; i<n; i++) {
                double diag = do_matrix_get(laplacian,i,i);
                if(fabs(diag) > 1e-15) {
                    double s = 0.0;
                    for(int j=0; j<n; j++)
                        if(j!=i) s += do_matrix_get(laplacian,i,j)*w->data[j];
                    w->data[i] = (v->data[i]-s)/diag;
                }
            }
        }
        nv = do_vector_norm2(w);
        if(nv > 1e-15) do_vector_scale(w, 1.0/nv);
        /* Rayleigh quotient approx */
        DOVector* Lw = do_vector_create(n);
        do_matrix_mul_vec(laplacian, w, Lw);
        lambda = do_vector_dot(w, Lw);
        do_vector_free(Lw);
        do_vector_copy_data(w, v);
    }
    do_vector_free(v);
    do_vector_free(w);
    return lambda;
}

double consensus_convergence_rate(const DOMatrix* W) {
    if(!W) return 0.0;
    /* Spectral gap gamma = 1 - |lambda_2(W)| */
    /* For doubly stochastic W, lambda_1 = 1, rate ~ 1 - lambda_2 */
    /* Use simple power method to estimate second eigenvalue */
    int n = W->rows;
    DOVector* v = do_vector_create(n);
    for(int i=0; i<n; i++) v->data[i] = (double)rand()/RAND_MAX - 0.5;
    /* Orthogonalize against ones */
    double mean = 0.0;
    for(int i=0; i<n; i++) mean += v->data[i];
    mean /= n;
    for(int i=0; i<n; i++) v->data[i] -= mean;
    double nv = do_vector_norm2(v);
    if(nv > 1e-15) do_vector_scale(v, 1.0/nv);

    DOVector* w = do_vector_create(n);
    for(int iter=0; iter<30; iter++) {
        do_matrix_mul_vec(W, v, w);
        /* Re-orthogonalize */
        double mean_w = 0.0;
        for(int i=0; i<n; i++) mean_w += w->data[i];
        mean_w /= n;
        for(int i=0; i<n; i++) w->data[i] -= mean_w;
        double nw = do_vector_norm2(w);
        if(nw > 1e-15) do_vector_scale(w, 1.0/nw);
        do_vector_copy_data(w, v);
    }
    double lambda2 = do_vector_dot(v, w);
    do_vector_free(v); do_vector_free(w);
    /* Return convergence rate (-log of spectral radius of transient part) */
    double spectral_gap = 1.0 - fabs(lambda2);
    if(spectral_gap < 0.0) spectral_gap = 0.0;
    return spectral_gap;
}

int consensus_convergence_time(const DOMatrix* W, double epsilon) {
    double rate = consensus_convergence_rate(W);
    if(rate < 1e-15) return 1000000;
    return (int)ceil(log(1.0/epsilon)/rate);
}

/* Finite-time consensus: compute exact average in finite steps via minimal polynomial */
void consensus_finite_time(ConsensusState* cs) {
    /* This requires knowledge of the eigenvalues of W.
       For a d-regular graph with known spectrum, apply
       the minimal polynomial as a filter.
       Here we do the standard approach: run D steps where D is the
       degree of the minimal polynomial (upper bounded by graph diameter+1).
       We fall back to accelerated standard consensus. */
    consensus_chebyshev_accelerated(cs);
}

/* Quantized consensus: communication with limited bits */
void consensus_quantized_step(ConsensusState* cs, int bits) {
    if(!cs||bits<1) return;
    double quant = pow(2.0, (double)bits);
    /* Quantize each agent's state before communication */
    for(int i=0; i<cs->n_agents; i++)
        for(int k=0; k<cs->dim; k++)
            cs->agent_states[i]->data[k] =
                round(cs->agent_states[i]->data[k]*quant)/quant;
    consensus_step_average(cs);
}
