/*
 * consensus.c - Consensus Protocols in Multi-Agent Systems
 *
 * L4 Theorem (Perron-Frobenius): For a row-stochastic update matrix W(t)
 * on a rooted directed graph, the discrete-time consensus protocol
 *   x_i(t+1) = sum_{j in N_i} w_{ij}(t) * x_j(t)
 * converges to x* = c*1 (all agents agree).
 *
 * L5 Algorithms:
 *   - Average consensus via Metropolis-Hastings weights
 *   - Max/Min consensus
 *   - Gossip (randomized pairwise averaging)
 *   - Push-sum consensus (for directed graphs)
 *
 * L8 Advanced: Byzantine approximate consensus (trimmed mean)
 * L7 Application: Distributed sensor fusion
 *
 * Convergence rate: ||x(t) - x*|| <= (1 - lambda_2(W))^t * ||x(0) - x*||
 * where lambda_2(W) is the second largest eigenvalue of W.
 *
 * Reference:
 *   Olfati-Saber, Fax, Murray (2007) Proc. IEEE 95(1):215-233
 *   Xiao, Boyd (2004) Systems & Control Letters 53(1):65-78
 *   Kempe, Dobra, Gehrke (2003) "Gossip-based computation", FOCS
 *   Dolev et al. (1986) "Reaching approximate agreement", JACM
 *
 * Courses: MIT 6.832, Stanford AA278, Berkeley ME237, CMU 16-782,
 *          Princeton ELE539, Cambridge 4F12, Oxford AIMS CDT, ETH 151-0592
 */

#include "consensus.h"
#include "collective_intelligence.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* =========================================================================
 * Consensus Configuration
 * ========================================================================= */

ConsensusConfig consensus_config_default(void) {
    ConsensusConfig cfg;
    cfg.type = CONSENSUS_AVERAGE;
    cfg.epsilon = 1e-6;
    cfg.max_iterations = 10000;
    cfg.step_size = 0.1;
    cfg.use_metropolis = 1;
    cfg.use_best_constant = 0;
    cfg.gossip_prob = 0.5;
    cfg.packet_loss_rate = 0.0;
    cfg.max_delay = 0;
    cfg.byzantine_faults = 0;
    return cfg;
}

ConsensusConfig consensus_config_max(void) {
    ConsensusConfig cfg = consensus_config_default();
    cfg.type = CONSENSUS_MAX;
    return cfg;
}

ConsensusConfig consensus_config_gossip(void) {
    ConsensusConfig cfg = consensus_config_default();
    cfg.type = CONSENSUS_AVERAGE;
    cfg.gossip_prob = 0.5;
    cfg.use_metropolis = 0;
    return cfg;
}

/* =========================================================================
 * Consensus State Management
 * ========================================================================= */

ConsensusState* consensus_state_create(const double* initial_values, int n) {
    if (!initial_values || n <= 0) return NULL;
    ConsensusState* cs = (ConsensusState*)malloc(sizeof(ConsensusState));
    if (!cs) return NULL;
    cs->n_agents = n;
    cs->states = (double*)malloc(n * sizeof(double));
    cs->initial_states = (double*)malloc(n * sizeof(double));
    if (!cs->states || !cs->initial_states) {
        free(cs->states); free(cs->initial_states); free(cs); return NULL;
    }
    memcpy(cs->states, initial_values, n * sizeof(double));
    memcpy(cs->initial_states, initial_values, n * sizeof(double));
    cs->agreement_error = consensus_agreement_error(cs);
    cs->consensus_value = consensus_compute_value(cs);
    cs->iteration = 0;
    cs->converged = 0;
    cs->error_history = NULL;
    cs->history_len = 0;
    cs->history_cap = 0;
    return cs;
}

double consensus_agreement_error(const ConsensusState* cs) {
    if (!cs || cs->n_agents == 0) return 0.0;
    double mean = 0.0;
    for (int i = 0; i < cs->n_agents; i++) mean += cs->states[i];
    mean /= cs->n_agents;

    double max_err = 0.0;
    for (int i = 0; i < cs->n_agents; i++) {
        double err = fabs(cs->states[i] - mean);
        if (err > max_err) max_err = err;
    }
    return max_err;
}

double consensus_compute_value(const ConsensusState* cs) {
    if (!cs || cs->n_agents == 0) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < cs->n_agents; i++) sum += cs->states[i];
    return sum / cs->n_agents;
}

void consensus_record_error(ConsensusState* cs) {
    if (!cs) return;
    if (!cs->error_history) {
        cs->history_cap = 1000;
        cs->error_history = (double*)malloc(cs->history_cap * sizeof(double));
        if (!cs->error_history) return;
    }
    if (cs->history_len >= cs->history_cap) {
        cs->history_cap *= 2;
        cs->error_history = (double*)realloc(cs->error_history,
            cs->history_cap * sizeof(double));
        if (!cs->error_history) return;
    }
    cs->error_history[cs->history_len++] = cs->agreement_error;
}

double consensus_convergence_rate(const ConsensusState* cs) {
    if (!cs || cs->history_len < 2) return 0.0;
    /* Estimate rho from error ratio: error(t+1)/error(t) */
    double sum_ratio = 0.0;
    int count = 0;
    for (int i = 1; i < cs->history_len; i++) {
        if (cs->error_history[i-1] > 1e-15) {
            sum_ratio += cs->error_history[i] / cs->error_history[i-1];
            count++;
        }
    }
    return count > 0 ? sum_ratio / count : 0.0;
}

void consensus_print(const ConsensusState* cs) {
    if (!cs) return;
    printf("Consensus: n=%d iter=%d converged=%d error=%.8e value=%.6f\n",
           cs->n_agents, cs->iteration, cs->converged,
           cs->agreement_error, cs->consensus_value);
}

void consensus_state_free(ConsensusState* cs) {
    if (!cs) return;
    free(cs->states);
    free(cs->initial_states);
    free(cs->error_history);
    free(cs);
}

/* =========================================================================
 * Metropolis-Hastings Weight Matrix (L4)
 *
 * For undirected graph:
 *   w_{ij} = 1 / (1 + max(d_i, d_j))  for (i,j) in E
 *   w_{ii} = 1 - sum_{j != i} w_{ij}
 *
 * Properties:
 *   - Doubly stochastic: W*1 = W^T*1 = 1
 *   - Distributed: each agent only needs its degree and neighbors' degrees
 *   - Optimal in class: maximizes algebraic connectivity
 * ========================================================================= */

double** consensus_metropolis_weights(const CIGraph* graph) {
    if (!graph) return NULL;
    int n = graph->size;
    double** W = (double**)malloc(n * sizeof(double*));
    if (!W) return NULL;

    /* Compute degrees */
    int* deg = (int*)calloc(n, sizeof(int));
    if (!deg) { free(W); return NULL; }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            if (graph->adjacency[i][j]) deg[i]++;

    for (int i = 0; i < n; i++) {
        W[i] = (double*)calloc(n, sizeof(double));
        if (!W[i]) {
            for (int k = 0; k < i; k++) free(W[k]);
            free(W); free(deg); return NULL;
        }
        double row_sum = 0.0;
        for (int j = 0; j < n; j++) {
            if (graph->adjacency[i][j]) {
                W[i][j] = 1.0 / (1.0 + (deg[i] > deg[j] ? deg[i] : deg[j]));
                row_sum += W[i][j];
            }
        }
        W[i][i] = 1.0 - row_sum;
        if (W[i][i] < 0.0) W[i][i] = 0.0;
    }
    free(deg);
    return W;
}

/* =========================================================================
 * Single Consensus Iteration
 * ========================================================================= */

void consensus_iterate(double* states, int n, double** weights,
                        const int** adjacency) {
    (void)adjacency;
    if (!states || !weights || n <= 0) return;
    double* new_states = (double*)malloc(n * sizeof(double));
    if (!new_states) return;

    for (int i = 0; i < n; i++) {
        new_states[i] = 0.0;
        for (int j = 0; j < n; j++) {
            new_states[i] += weights[i][j] * states[j];
        }
    }
    memcpy(states, new_states, n * sizeof(double));
    free(new_states);
}

/* =========================================================================
 * Linear Consensus
 * ========================================================================= */

ConsensusState* consensus_linear(const CIGraph* graph,
                                  const double* initial_values,
                                  const ConsensusConfig* cfg) {
    if (!graph || !initial_values || !cfg) return NULL;
    int n = graph->size;

    double** W = consensus_metropolis_weights(graph);
    if (!W) return NULL;

    ConsensusState* cs = consensus_state_create(initial_values, n);
    if (!cs) {
        for (int i = 0; i < n; i++) free(W[i]);
        free(W); return NULL;
    }

    while (cs->iteration < cfg->max_iterations && !cs->converged) {
        consensus_iterate(cs->states, n, W, (const int**)graph->adjacency);
        cs->agreement_error = consensus_agreement_error(cs);
        cs->consensus_value = consensus_compute_value(cs);
        cs->iteration++;
        consensus_record_error(cs);

        if (cs->agreement_error < cfg->epsilon)
            cs->converged = 1;
    }

    for (int i = 0; i < n; i++) free(W[i]);
    free(W);
    return cs;
}

/* =========================================================================
 * Metropolis Consensus (public interface)
 * ========================================================================= */

ConsensusState* consensus_metropolis(const CIGraph* graph,
                                      const double* initial_values,
                                      const ConsensusConfig* cfg) {
    /* Alias to linear consensus with Metropolis weights */
    ConsensusConfig local_cfg = *cfg;
    local_cfg.use_metropolis = 1;
    return consensus_linear(graph, initial_values, &local_cfg);
}

/* =========================================================================
 * Max Consensus (L5)
 *
 * Each agent takes the maximum of its value and its neighbors' values.
 * Converges in at most diameter(g) iterations on a connected graph.
 * ========================================================================= */

ConsensusState* consensus_max(const CIGraph* graph,
                               const double* initial_values,
                               const ConsensusConfig* cfg) {
    if (!graph || !initial_values || !cfg) return NULL;
    int n = graph->size;

    ConsensusState* cs = consensus_state_create(initial_values, n);
    if (!cs) return NULL;

    while (cs->iteration < cfg->max_iterations && !cs->converged) {
        double* new_states = (double*)malloc(n * sizeof(double));
        if (!new_states) break;
        memcpy(new_states, cs->states, n * sizeof(double));

        for (int i = 0; i < n; i++) {
            double max_val = cs->states[i];
            for (int j = 0; j < n; j++)
                if (graph->adjacency[i][j] && cs->states[j] > max_val)
                    max_val = cs->states[j];
            new_states[i] = max_val;
        }

        int changed = 0;
        for (int i = 0; i < n; i++) {
            if (fabs(new_states[i] - cs->states[i]) > 1e-15) changed = 1;
            cs->states[i] = new_states[i];
        }
        free(new_states);

        cs->agreement_error = consensus_agreement_error(cs);
        cs->consensus_value = cs->states[0]; /* all equal if converged */
        cs->iteration++;
        consensus_record_error(cs);

        if (!changed || cs->agreement_error < cfg->epsilon)
            cs->converged = 1;
    }
    return cs;
}

/* =========================================================================
 * Min Consensus (L5)
 * ========================================================================= */

ConsensusState* consensus_min(const CIGraph* graph,
                               const double* initial_values,
                               const ConsensusConfig* cfg) {
    if (!graph || !initial_values || !cfg) return NULL;
    int n = graph->size;

    /* Max-consensus on negated values */
    double* neg_values = (double*)malloc(n * sizeof(double));
    if (!neg_values) return NULL;
    for (int i = 0; i < n; i++) neg_values[i] = -initial_values[i];

    ConsensusState* cs = consensus_max(graph, neg_values, cfg);
    free(neg_values);
    if (!cs) return NULL;

    /* Negate back */
    for (int i = 0; i < n; i++) {
        cs->states[i] = -cs->states[i];
        cs->initial_states[i] = initial_values[i];
    }
    cs->consensus_value = cs->states[0];

    return cs;
}

/* =========================================================================
 * Gossip Consensus (L5: Boyd et al., 2006)
 *
 * Each round: a random edge is selected, the two agents average their values.
 * This is randomized pairwise averaging.
 * ========================================================================= */

ConsensusState* consensus_gossip(const CIGraph* graph,
                                  const double* initial_values,
                                  const ConsensusConfig* cfg) {
    if (!graph || !initial_values || !cfg) return NULL;
    int n = graph->size;

    /* Build edge list */
    int max_edges = n * (n-1) / 2;
    int* edge_u = (int*)malloc(max_edges * sizeof(int));
    int* edge_v = (int*)malloc(max_edges * sizeof(int));
    int n_edges = 0;
    if (!edge_u || !edge_v) { free(edge_u); free(edge_v); return NULL; }
    for (int i = 0; i < n; i++)
        for (int j = i+1; j < n; j++)
            if (graph->adjacency[i][j]) {
                edge_u[n_edges] = i;
                edge_v[n_edges] = j;
                n_edges++;
            }

    ConsensusState* cs = consensus_state_create(initial_values, n);
    if (!cs) { free(edge_u); free(edge_v); return NULL; }

    while (cs->iteration < cfg->max_iterations && !cs->converged) {
        if (n_edges == 0) break;

        /* Select random edge */
        int e = (int)(ci_rand_uniform(0, 1) * n_edges);
        if (e >= n_edges) e = n_edges - 1;
        int u = edge_u[e], v = edge_v[e];

        /* Pairwise average */
        double avg = 0.5 * (cs->states[u] + cs->states[v]);
        cs->states[u] = avg;
        cs->states[v] = avg;

        cs->agreement_error = consensus_agreement_error(cs);
        cs->consensus_value = consensus_compute_value(cs);
        cs->iteration++;
        consensus_record_error(cs);

        if (cs->agreement_error < cfg->epsilon)
            cs->converged = 1;
    }

    free(edge_u); free(edge_v);
    return cs;
}

/* =========================================================================
 * Push-Sum Consensus (L5: Kempe et al., 2003)
 *
 * For directed graphs where Metropolis weights don't apply.
 * Each agent maintains (s_i, w_i). In each round:
 *   s_i(t+1) = sum_{j in N_i^in} s_j(t) / d_j^out
 *   w_i(t+1) = sum_{j in N_i^in} w_j(t) / d_j^out
 * The ratio s_i/w_i converges to the average.
 * ========================================================================= */

ConsensusState* consensus_push_sum(const CIGraph* graph,
                                    const double* initial_values,
                                    const ConsensusConfig* cfg) {
    if (!graph || !initial_values || !cfg) return NULL;
    int n = graph->size;

    double* s = (double*)malloc(n * sizeof(double));
    double* w = (double*)malloc(n * sizeof(double));
    if (!s || !w) { free(s); free(w); return NULL; }

    memcpy(s, initial_values, n * sizeof(double));
    for (int i = 0; i < n; i++) w[i] = 1.0;

    /* Compute out-degrees */
    int* out_deg = (int*)calloc(n, sizeof(int));
    if (!out_deg) { free(s); free(w); return NULL; }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            if (graph->adjacency[i][j]) out_deg[i]++;

    ConsensusState* cs = consensus_state_create(initial_values, n);
    if (!cs) { free(s); free(w); free(out_deg); return NULL; }

    for (int t = 0; t < cfg->max_iterations && !cs->converged; t++) {
        double* s_new = (double*)calloc(n, sizeof(double));
        double* w_new = (double*)calloc(n, sizeof(double));
        if (!s_new || !w_new) { free(s_new); free(w_new); break; }

        for (int i = 0; i < n; i++) {
            if (out_deg[i] > 0) {
                double send_s = s[i] / out_deg[i];
                double send_w = w[i] / out_deg[i];
                for (int j = 0; j < n; j++)
                    if (graph->adjacency[i][j]) {
                        s_new[j] += send_s;
                        w_new[j] += send_w;
                    }
            }
        }

        memcpy(s, s_new, n * sizeof(double));
        memcpy(w, w_new, n * sizeof(double));
        free(s_new); free(w_new);

        /* Update state estimates */
        for (int i = 0; i < n; i++)
            cs->states[i] = (w[i] > 1e-15) ? s[i] / w[i] : s[i];

        cs->agreement_error = consensus_agreement_error(cs);
        cs->consensus_value = consensus_compute_value(cs);
        cs->iteration = t + 1;
        consensus_record_error(cs);

        if (cs->agreement_error < cfg->epsilon)
            cs->converged = 1;
    }

    free(s); free(w); free(out_deg);
    return cs;
}

/* =========================================================================
 * Consensus Analysis (L4 Theorems)
 * ========================================================================= */

double consensus_convergence_time(const CIGraph* graph, double epsilon) {
    if (!graph) return 1e308;
    double lambda2 = ci_graph_algebraic_connectivity(graph);
    if (lambda2 < 1e-15) return 1e308;
    /* T_eps = O(log(1/eps) / (1 - lambda_2(W)))
     * For Metropolis weights: lambda_2(W) = 1 - lambda_2(L) / (2*d_max)
     * Simplified: T ~ log(1/eps) / lambda_2(L) * 2*d_max */
    int d_max = 0;
    for (int i = 0; i < graph->size; i++) {
        int deg = 0;
        for (int j = 0; j < graph->size; j++)
            if (graph->adjacency[i][j]) deg++;
        if (deg > d_max) d_max = deg;
    }
    if (d_max == 0) return 1e308;
    return log(1.0/epsilon) * 2.0 * d_max / lambda2;
}

int consensus_convergence_condition(const CIGraph* graph) {
    if (!graph) return 0;
    /* For discrete-time average consensus, the graph must be
     * strongly connected (undirected: connected) */
    if (!graph->is_connected) return 0;
    return 1;
}

double consensus_spectral_gap(const CIGraph* graph) {
    /* Spectral gap of Metropolis weight matrix:
     * 1 - lambda_2(W) ≈ lambda_2(L) / (2 * d_max) */
    if (!graph) return 0.0;
    double lambda2_L = ci_graph_algebraic_connectivity(graph);
    int d_max = 0;
    for (int i = 0; i < graph->size; i++) {
        int deg = 0;
        for (int j = 0; j < graph->size; j++)
            if (graph->adjacency[i][j]) deg++;
        if (deg > d_max) d_max = deg;
    }
    if (d_max == 0) return 0.0;
    return lambda2_L / (2.0 * d_max);
}

/* =========================================================================
 * Continuous-Time Consensus (L3: dx/dt = -Lx)
 *
 * Uses forward Euler integration.
 * The consensus value is w^T*x(0) where w is the left null vector of L.
 * For undirected graphs, w = (1/n)*1.
 * ========================================================================= */

ContinuousConsensus* ct_consensus_create(int n) {
    ContinuousConsensus* cc = (ContinuousConsensus*)malloc(
        sizeof(ContinuousConsensus));
    if (!cc) return NULL;
    cc->n = n;
    cc->states = (double*)calloc(n, sizeof(double));
    cc->laplacian = NULL;
    cc->t = 0.0;
    return cc;
}

void ct_consensus_set_laplacian(ContinuousConsensus* cc, const CIGraph* graph) {
    if (!cc || !graph) return;
    if (cc->laplacian) {
        for (int i = 0; i < cc->n; i++) free(cc->laplacian[i]);
        free(cc->laplacian);
    }
    cc->laplacian = ci_graph_laplacian(graph);
}

void ct_consensus_step(ContinuousConsensus* cc, double dt) {
    if (!cc || !cc->laplacian) return;
    int n = cc->n;
    double* dx = (double*)calloc(n, sizeof(double));
    if (!dx) return;
    /* dx = -L * x */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            dx[i] -= cc->laplacian[i][j] * cc->states[j];
    for (int i = 0; i < n; i++)
        cc->states[i] += dt * dx[i];
    cc->t += dt;
    free(dx);
}

double ct_consensus_agreement_error(const ContinuousConsensus* cc) {
    if (!cc) return 0.0;
    double mean = 0.0;
    for (int i = 0; i < cc->n; i++) mean += cc->states[i];
    mean /= cc->n;
    double max_err = 0.0;
    for (int i = 0; i < cc->n; i++) {
        double err = fabs(cc->states[i] - mean);
        if (err > max_err) max_err = err;
    }
    return max_err;
}

double ct_consensus_eigenvalue_second_smallest(const CIGraph* graph) {
    /* Alias: algebraic connectivity = second smallest eigenvalue of L */
    return ci_graph_algebraic_connectivity(graph);
}

void ct_consensus_free(ContinuousConsensus* cc) {
    if (!cc) return;
    free(cc->states);
    if (cc->laplacian) {
        for (int i = 0; i < cc->n; i++) free(cc->laplacian[i]);
        free(cc->laplacian);
    }
    free(cc);
}

/* =========================================================================
 * Byzantine Approximate Consensus (L8 Advanced)
 *
 * Dolev et al. (1986): Each agent discards f largest and f smallest
 * neighbor values before averaging. Requires n >= 3f + 1 for resilience.
 * ========================================================================= */

double byzantine_trimmed_mean(const double* values, int n, int f) {
    if (!values || n <= 0 || f < 0) return 0.0;
    if (2*f >= n) return values[0]; /* not enough values */

    double* sorted = (double*)malloc(n * sizeof(double));
    if (!sorted) return 0.0;
    memcpy(sorted, values, n * sizeof(double));

    /* Simple bubble sort for small n */
    for (int i = 0; i < n-1; i++)
        for (int j = i+1; j < n; j++)
            if (sorted[i] > sorted[j]) {
                double tmp = sorted[i];
                sorted[i] = sorted[j];
                sorted[j] = tmp;
            }

    double sum = 0.0;
    int count = n - 2*f;
    for (int i = f; i < n - f; i++)
        sum += sorted[i];

    free(sorted);
    return count > 0 ? sum / count : 0.0;
}

ConsensusState* consensus_byzantine_approximate(const CIGraph* graph,
                                                  const double* initial_values,
                                                  const ConsensusConfig* cfg) {
    if (!graph || !initial_values || !cfg || cfg->byzantine_faults <= 0)
        return NULL;
    int n = graph->size;
    int f = cfg->byzantine_faults;

    if (n < 3*f + 1) return NULL; /* Lamport condition */

    ConsensusState* cs = consensus_state_create(initial_values, n);
    if (!cs) return NULL;

    while (cs->iteration < cfg->max_iterations && !cs->converged) {
        double* new_states = (double*)malloc(n * sizeof(double));
        if (!new_states) break;

        for (int i = 0; i < n; i++) {
            /* Collect neighbor values + self */
            int n_vals = 1;
            double* vals = (double*)malloc((n+1) * sizeof(double));
            if (!vals) { free(new_states); return cs; }
            vals[0] = cs->states[i];

            for (int j = 0; j < n; j++)
                if (graph->adjacency[i][j])
                    vals[n_vals++] = cs->states[j];

            new_states[i] = byzantine_trimmed_mean(vals, n_vals, f);
            free(vals);
        }

        memcpy(cs->states, new_states, n * sizeof(double));
        free(new_states);

        cs->agreement_error = consensus_agreement_error(cs);
        cs->consensus_value = consensus_compute_value(cs);
        cs->iteration++;
        consensus_record_error(cs);

        if (cs->agreement_error < cfg->epsilon)
            cs->converged = 1;
    }
    return cs;
}

/* =========================================================================
 * Sensor Fusion Application (L7)
 *
 * N sensors measure theta with noise nu_i ~ N(0, sigma_i^2).
 * Minimum-variance unbiased estimator:
 *   theta_hat = (sum y_i/sigma_i^2) / (sum 1/sigma_i^2)
 *
 * This is achieved distributively via weighted consensus.
 * ========================================================================= */

SensorFusion* sensor_fusion_create(int n_sensors) {
    SensorFusion* sf = (SensorFusion*)malloc(sizeof(SensorFusion));
    if (!sf) return NULL;
    sf->n_sensors = n_sensors;
    sf->measurements = (double*)calloc(n_sensors, sizeof(double));
    sf->variances = (double*)malloc(n_sensors * sizeof(double));
    sf->fused_estimate = (double*)calloc(n_sensors, sizeof(double));
    if (!sf->measurements || !sf->variances || !sf->fused_estimate) {
        free(sf->measurements); free(sf->variances);
        free(sf->fused_estimate); free(sf); return NULL;
    }
    for (int i = 0; i < n_sensors; i++) sf->variances[i] = 1.0;
    sf->true_value = 0.0;
    return sf;
}

void sensor_fusion_set_measurements(SensorFusion* sf, const double* y,
                                     const double* sigma2) {
    if (!sf || !y) return;
    memcpy(sf->measurements, y, sf->n_sensors * sizeof(double));
    if (sigma2)
        memcpy(sf->variances, sigma2, sf->n_sensors * sizeof(double));
}

void sensor_fusion_run_consensus(SensorFusion* sf, const CIGraph* network,
                                  const ConsensusConfig* cfg) {
    if (!sf || !network || !cfg) return;
    int n = sf->n_sensors;

    /* Compute optimal estimate distributively:
     * Each agent starts with (y_i, 1/sigma_i^2)
     * Run weighted consensus on numerator and denominator separately */
    double* num = (double*)malloc(n * sizeof(double));
    double* den = (double*)malloc(n * sizeof(double));
    if (!num || !den) { free(num); free(den); return; }

    for (int i = 0; i < n; i++) {
        double prec = 1.0 / sf->variances[i];
        num[i] = sf->measurements[i] * prec;
        den[i] = prec;
    }

    /* Consensus on numerator */
    ConsensusState* cs_num = consensus_linear(network, num, cfg);
    ConsensusState* cs_den = consensus_linear(network, den, cfg);

    if (cs_num && cs_den) {
        for (int i = 0; i < n; i++)
            sf->fused_estimate[i] = cs_num->states[i] /
                (cs_den->states[i] > 1e-15 ? cs_den->states[i] : 1.0);
    }

    consensus_state_free(cs_num);
    consensus_state_free(cs_den);
    free(num); free(den);
}

double sensor_fusion_estimate(const SensorFusion* sf) {
    if (!sf || sf->n_sensors == 0) return 0.0;
    /* Use first agent's fused estimate */
    return sf->fused_estimate[0];
}

double sensor_fusion_error(const SensorFusion* sf) {
    return fabs(sensor_fusion_estimate(sf) - sf->true_value);
}

void sensor_fusion_free(SensorFusion* sf) {
    if (!sf) return;
    free(sf->measurements);
    free(sf->variances);
    free(sf->fused_estimate);
    free(sf);
}

