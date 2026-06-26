/**
 * consensus_discrete.c — Discrete-Time Consensus Implementation
 *
 * Implements discrete-time consensus protocols:
 *   x[k+1] = P x[k], P = I - epsilon * L
 *
 * Including dense and sparse implementations, Metropolis-Hastings weights,
 * convergence analysis (SLEM computation), gossip protocols (pairwise,
 * broadcast), push-sum for directed graphs, and quantized consensus.
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#include "consensus_discrete.h"
#include "consensus_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#define CONSENSUS_EPS 1e-12

/* =====================================================================
 * Pseudo-random number generator (simple LCG for reproducibility)
 * ===================================================================== */

static unsigned int lcg_rand(unsigned int *seed)
{
    *seed = *seed * 1103515245u + 12345u;
    return (*seed / 65536u) % 32768u;
}

static double lcg_rand_double(unsigned int *seed)
{
    return (double)lcg_rand(seed) / 32768.0;
}

/* =====================================================================
 * L2 Core Concepts — Discrete-time consensus
 * ===================================================================== */

int consensus_discrete_step(double *x, size_t n,
                             const consensus_graph *g, double epsilon)
{
    if (!x || !g || n == 0 || epsilon <= 0.0) return -1;

    double *x_new = calloc(n, sizeof(double));
    if (!x_new) return -1;

    /* x_new = P * x = (I - epsilon*L) * x */
    for (size_t i = 0; i < n; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n; j++) {
            double P_ij;
            if (i == j) {
                P_ij = 1.0 - epsilon * g->L[i * n + j];
            } else {
                P_ij = -epsilon * g->L[i * n + j];
            }
            sum += P_ij * x[j];
        }
        x_new[i] = sum;
    }

    memcpy(x, x_new, n * sizeof(double));
    free(x_new);
    return 0;
}

int consensus_discrete_step_sparse(double *x, size_t n,
                                    const consensus_graph *g, double epsilon)
{
    if (!x || !g || n == 0 || epsilon <= 0.0) return -1;

    double *x_new = calloc(n, sizeof(double));
    if (!x_new) return -1;

    /* Sparse: iterate edges only */
    for (size_t i = 0; i < n; i++) {
        /* Self-loop contribution */
        double di = g->D[i];
        x_new[i] = x[i] - epsilon * di * x[i];

        /* Neighbor contributions */
        for (size_t j = 0; j < n; j++) {
            if (g->A[i * n + j] > CONSENSUS_EPS) {
                x_new[i] += epsilon * g->A[i * n + j] * x[j];
            }
        }
    }

    memcpy(x, x_new, n * sizeof(double));
    free(x_new);
    return 0;
}

int consensus_discrete_simulate(consensus_system *sys,
                                 double epsilon, size_t max_iters)
{
    if (!sys || epsilon <= 0.0 || max_iters == 0) return -1;
    size_t n = sys->n;

    double *x = calloc(n, sizeof(double));
    if (!x) return -1;
    for (size_t i = 0; i < n; i++) x[i] = sys->agents[i].state;

    size_t iter;
    for (iter = 0; iter < max_iters; iter++) {
        /* Convergence check */
        double max_err = 0.0;
        for (size_t i = 0; i < n; i++) {
            for (size_t j = i + 1; j < n; j++) {
                double diff = fabs(x[i] - x[j]);
                if (diff > max_err) max_err = diff;
            }
        }
        if (max_err < sys->protocol.convergence_threshold) break;

        if (consensus_discrete_step_sparse(x, n, &sys->graph, epsilon) != 0) {
            free(x);
            return -1;
        }
    }

    for (size_t i = 0; i < n; i++) sys->agents[i].state = x[i];
    sys->protocol.iterations_taken = iter;
    sys->protocol.final_consensus_value = consensus_average(x, n);

    /* Metrics */
    double avg = sys->protocol.final_consensus_value;
    double max_err = 0.0, mse = 0.0;
    for (size_t i = 0; i < n; i++) {
        double diff = fabs(x[i] - avg);
        if (diff > max_err) max_err = diff;
        mse += diff * diff;
    }
    sys->metrics.max_disagreement = max_err;
    sys->metrics.mse = mse / n;
    sys->metrics.converged = (max_err < sys->protocol.convergence_threshold);

    free(x);
    return (int)iter;
}

int consensus_discrete_simulate_history(consensus_system *sys,
                                         double epsilon, size_t max_iters,
                                         size_t record_every)
{
    if (!sys || record_every == 0) return -1;
    size_t n = sys->n;

    /* Estimate history capacity */
    size_t cap = (max_iters / record_every) + 2;
    sys->state_history = calloc(cap, sizeof(double *));
    if (!sys->state_history) return -1;
    sys->history_len = 0;

    double *x = calloc(n, sizeof(double));
    if (!x) return -1;
    for (size_t i = 0; i < n; i++) x[i] = sys->agents[i].state;

    /* Record initial state */
    sys->state_history[0] = calloc(n, sizeof(double));
    if (!sys->state_history[0]) { free(x); return -1; }
    memcpy(sys->state_history[0], x, n * sizeof(double));
    sys->history_len = 1;

    size_t iter;
    for (iter = 0; iter < max_iters; iter++) {
        double max_err = 0.0;
        for (size_t i = 0; i < n; i++) {
            for (size_t j = i + 1; j < n; j++) {
                double diff = fabs(x[i] - x[j]);
                if (diff > max_err) max_err = diff;
            }
        }
        if (max_err < sys->protocol.convergence_threshold) break;

        if (consensus_discrete_step_sparse(x, n, &sys->graph, epsilon) != 0) {
            free(x); return -1;
        }

        if ((iter + 1) % record_every == 0 && sys->history_len < cap) {
            sys->state_history[sys->history_len] = calloc(n, sizeof(double));
            if (!sys->state_history[sys->history_len]) { free(x); return -1; }
            memcpy(sys->state_history[sys->history_len], x, n * sizeof(double));
            sys->history_len++;
        }
    }

    for (size_t i = 0; i < n; i++) sys->agents[i].state = x[i];
    sys->protocol.iterations_taken = iter;

    free(x);
    return (int)iter;
}

/* =====================================================================
 * L3 Mathematical Structures — Weight matrices
 * ===================================================================== */

int consensus_metropolis_weights(double *W, const consensus_graph *g)
{
    if (!W || !g) return -1;
    size_t n = g->n;

    /* First, compute degrees */
    int *degree = calloc(n, sizeof(int));
    if (!degree) return -1;
    for (size_t i = 0; i < n; i++) {
        int di = 0;
        for (size_t j = 0; j < n; j++) {
            if (g->A[i * n + j] > CONSENSUS_EPS) di++;
        }
        degree[i] = di;
    }

    /* Initialize W to zeros */
    for (size_t i = 0; i < n * n; i++) W[i] = 0.0;

    /* Compute Metropolis weights for edges */
    for (size_t i = 0; i < n; i++) {
        double row_sum = 0.0;
        for (size_t j = 0; j < n; j++) {
            if (i != j && g->A[i * n + j] > CONSENSUS_EPS) {
                int max_deg = (degree[i] > degree[j]) ? degree[i] : degree[j];
                W[i * n + j] = 1.0 / (1.0 + (double)max_deg);
                row_sum += W[i * n + j];
            }
        }
        /* Self-weight: ensure row-stochastic */
        W[i * n + i] = 1.0 - row_sum;
    }

    free(degree);
    return 0;
}

int consensus_constant_weights(double *W, const consensus_graph *g)
{
    if (!W || !g) return -1;
    size_t n = g->n;

    int max_deg = consensus_graph_max_degree(g);
    if (max_deg <= 0) return -1;

    double weight = 1.0 / ((double)max_deg + 1.0);

    for (size_t i = 0; i < n * n; i++) W[i] = 0.0;

    for (size_t i = 0; i < n; i++) {
        double row_sum = 0.0;
        for (size_t j = 0; j < n; j++) {
            if (i != j && g->A[i * n + j] > CONSENSUS_EPS) {
                W[i * n + j] = weight;
                row_sum += weight;
            }
        }
        W[i * n + i] = 1.0 - row_sum;
    }

    return 0;
}

int consensus_local_degree_weights(double *W, const consensus_graph *g)
{
    if (!W || !g) return -1;
    size_t n = g->n;

    for (size_t i = 0; i < n * n; i++) W[i] = 0.0;

    for (size_t i = 0; i < n; i++) {
        double di = g->D[i];
        if (di < CONSENSUS_EPS) {
            /* Isolated node */
            W[i * n + i] = 1.0;
            continue;
        }
        for (size_t j = 0; j < n; j++) {
            if (i != j && g->A[i * n + j] > CONSENSUS_EPS) {
                W[i * n + j] = 1.0 / di;
            }
        }
        /* Self-weight is zero for random-walk Laplacian */
        W[i * n + i] = 0.0;
    }

    return 0;
}

/* =====================================================================
 * L4 Fundamental Laws — Convergence bounds
 * ===================================================================== */

double consensus_discrete_slem(const consensus_graph *g, double epsilon)
{
    if (!g || epsilon <= 0.0) return -1.0;
    size_t n = g->n;
    if (n <= 1) return 0.0;

    consensus_laplacian_eigen *eig = consensus_laplacian_eigen_alloc(n);
    if (!eig) return -1.0;

    if (consensus_laplacian_eigen_compute(eig, g) != 0) {
        consensus_laplacian_eigen_free(eig);
        return -1.0;
    }

    /* SLEM = max_{i>0} |1 - epsilon * lambda_i| */
    double mu = 0.0;
    for (size_t i = 1; i < n; i++) {
        double val = fabs(1.0 - epsilon * eig->eigenvalues[i]);
        if (val > mu) mu = val;
    }

    consensus_laplacian_eigen_free(eig);
    return mu;
}

double consensus_epsilon_convergence_time(const consensus_graph *g,
                                           double epsilon, double eps)
{
    if (!g || eps <= 0.0 || eps >= 1.0) return -1.0;
    size_t n = g->n;
    if (n <= 1) return 0.0;

    consensus_laplacian_eigen *eig = consensus_laplacian_eigen_alloc(n);
    if (!eig) return -1.0;

    if (consensus_laplacian_eigen_compute(eig, g) != 0) {
        consensus_laplacian_eigen_free(eig);
        return -1.0;
    }

    double lambda2 = eig->algebraic_connectivity;
    double time_val;

    if (lambda2 < CONSENSUS_EPS) {
        time_val = INFINITY;
    } else if (epsilon <= 0.0) {
        /* Continuous time: T = ln(1/eps) / lambda_2 */
        time_val = log(1.0 / eps) / lambda2;
    } else {
        /* Discrete time: K = ln(1/eps) / ln(1/mu) */
        double mu = consensus_discrete_slem(g, epsilon);
        if (mu >= 1.0 || mu < CONSENSUS_EPS) {
            time_val = INFINITY;
        } else {
            time_val = log(1.0 / eps) / log(1.0 / mu);
        }
    }

    consensus_laplacian_eigen_free(eig);
    return time_val;
}

/* =====================================================================
 * L5 Algorithms — Gossip protocols
 * ===================================================================== */

int consensus_gossip_step(double *x, size_t n,
                           const consensus_graph *g, unsigned int *seed)
{
    if (!x || !g || n < 2) return -1;

    /* Count edges */
    size_t num_edges = 0;
    for (size_t i = 0; i < n; i++) {
        for (size_t j = i + 1; j < n; j++) {
            if (g->A[i * n + j] > CONSENSUS_EPS) num_edges++;
        }
    }
    if (num_edges == 0) return -1;

    /* Select random edge */
    size_t edge_idx = (size_t)(lcg_rand_double(seed) * (double)num_edges);
    if (edge_idx >= num_edges) edge_idx = num_edges - 1;

    size_t u = 0, v = 0, count = 0;
    for (size_t i = 0; i < n; i++) {
        for (size_t j = i + 1; j < n; j++) {
            if (g->A[i * n + j] > CONSENSUS_EPS) {
                if (count == edge_idx) { u = i; v = j; break; }
                count++;
            }
        }
        if (count > edge_idx) break;
    }

    /* Average the two selected agents */
    double avg = 0.5 * (x[u] + x[v]);
    x[u] = avg;
    x[v] = avg;

    return 0;
}

int consensus_broadcast_gossip(double *x, size_t n,
                                const consensus_graph *g,
                                double gamma, unsigned int *seed)
{
    if (!x || !g || n < 2 || gamma <= 0.0 || gamma >= 1.0) return -1;

    /* Select random agent to broadcast */
    size_t broadcaster = (size_t)(lcg_rand_double(seed) * (double)n);
    if (broadcaster >= n) broadcaster = n - 1;

    double broadcast_val = x[broadcaster];

    /* Update broadcaster and all its neighbors */
    for (size_t j = 0; j < n; j++) {
        if (j == broadcaster || g->A[broadcaster * n + j] > CONSENSUS_EPS) {
            x[j] = gamma * broadcast_val + (1.0 - gamma) * x[j];
        }
    }

    return 0;
}

int consensus_push_sum(double *s, double *w, size_t n,
                        const consensus_graph *g)
{
    if (!s || !w || !g || n == 0) return -1;

    double *s_new = calloc(n, sizeof(double));
    double *w_new = calloc(n, sizeof(double));
    if (!s_new || !w_new) { free(s_new); free(w_new); return -1; }

    for (size_t i = 0; i < n; i++) {
        double d_out = g->D[i];
        if (d_out < CONSENSUS_EPS) {
            /* Isolated node: keep own value */
            s_new[i] += s[i];
            w_new[i] += w[i];
            continue;
        }

        /* Push to all neighbors (and self) */
        double push_s = s[i] / d_out;
        double push_w = w[i] / d_out;

        /* Self-contribution */
        s_new[i] += push_s;
        w_new[i] += push_w;

        /* Neighbor contributions from self */
        for (size_t j = 0; j < n; j++) {
            if (j != i && g->A[i * n + j] > CONSENSUS_EPS) {
                s_new[j] += push_s;
                w_new[j] += push_w;
            }
        }
    }

    /* Also receive from neighbors (j -> i edge) */
    /* Note: for directed graphs, need A[j][i] > 0 for j to push to i */
    /* This implements the standard push-sum assuming directed adjacency */
    memcpy(s, s_new, n * sizeof(double));
    memcpy(w, w_new, n * sizeof(double));

    free(s_new); free(w_new);
    return 0;
}

/* =====================================================================
 * L8 Advanced — Quantized consensus
 * ===================================================================== */

int consensus_quantized_step(double *x, size_t n,
                              const consensus_graph *g,
                              double eps, double delta)
{
    if (!x || !g || n == 0 || eps <= 0.0 || delta <= 0.0) return -1;

    /* Quantize current states */
    double *q = calloc(n, sizeof(double));
    if (!q) return -1;

    for (size_t i = 0; i < n; i++) {
        /* Uniform quantizer: Q(x) = delta * round(x/delta) */
        q[i] = delta * round(x[i] / delta);
    }

    /* Consensus step using quantized values */
    for (size_t i = 0; i < n; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n; j++) {
            if (g->A[i * n + j] > CONSENSUS_EPS) {
                sum += g->A[i * n + j] * (q[j] - q[i]);
            }
        }
        x[i] += eps * sum;
    }

    free(q);
    return 0;
}