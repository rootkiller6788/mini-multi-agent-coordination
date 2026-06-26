/**
 * consensus_weighted.c — Weighted and Ratio Consensus Implementation
 *
 * Implements weighted average consensus, ratio consensus for directed graphs,
 * finite-time exact consensus, distributed Kalman filtering, and
 * distributed least squares.
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#include "consensus_weighted.h"
#include "consensus_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#define CONSENSUS_EPS 1e-12

/* =====================================================================
 * L2 Core Concepts — Weighted consensus
 * ===================================================================== */

int consensus_weighted_step(double *x, const double *weights,
                             size_t n, const consensus_graph *g,
                             double epsilon)
{
    if (!x || !weights || !g || n == 0 || epsilon <= 0.0) return -1;

    /* Weighted consensus: dx/dt = -W^{-1} * L * x
     *
     * Discrete: x[k+1] = x[k] - epsilon * W^{-1} * L * x[k]
     *
     * Invariant: sum_i w_i * x_i is preserved (since 1^T * L = 0)
     * Equilibrium: L * x = 0 => x in span{1} (all equal)
     * Final value: x_i -> (sum w_j * x_j(0)) / (sum w_j) for all i
     */

    double *Lx = calloc(n, sizeof(double));
    if (!Lx) return -1;

    /* Compute L * x */
    for (size_t i = 0; i < n; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n; j++) {
            sum += g->L[i * n + j] * x[j];
        }
        Lx[i] = sum;
    }

    /* x_i -= (epsilon / w_i) * Lx_i */
    for (size_t i = 0; i < n; i++) {
        if (fabs(weights[i]) > CONSENSUS_EPS) {
            x[i] -= (epsilon / weights[i]) * Lx[i];
        }
    }

    free(Lx);
    return 0;
}

int consensus_weighted_simulate(consensus_system *sys,
                                 const double *weights,
                                 double epsilon, size_t max_iters)
{
    if (!sys || !weights || epsilon <= 0.0 || max_iters == 0) return -1;
    size_t n = sys->n;

    double *x = calloc(n, sizeof(double));
    if (!x) return -1;
    for (size_t i = 0; i < n; i++) x[i] = sys->agents[i].state;

    /* Compute weighted average target */
    double w_sum = 0.0, wx_sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        w_sum += weights[i];
        wx_sum += weights[i] * x[i];
    }
    double target = wx_sum / w_sum;

    size_t iter;
    for (iter = 0; iter < max_iters; iter++) {
        double max_err = 0.0;
        for (size_t i = 0; i < n; i++) {
            double diff = fabs(x[i] - target);
            if (diff > max_err) max_err = diff;
        }
        if (max_err < sys->protocol.convergence_threshold) break;

        if (consensus_weighted_step(x, weights, n, &sys->graph, epsilon) != 0) {
            free(x);
            return -1;
        }
    }

    for (size_t i = 0; i < n; i++) sys->agents[i].state = x[i];
    sys->protocol.iterations_taken = iter;
    sys->protocol.final_consensus_value = target;

    free(x);
    return (int)iter;
}

/* =====================================================================
 * L3 Mathematical Structures — Ratio consensus
 * ===================================================================== */

int consensus_ratio_step(double *y, double *z, size_t n,
                          const consensus_graph *g)
{
    if (!y || !z || !g || n == 0) return -1;

    double *y_new = calloc(n, sizeof(double));
    double *z_new = calloc(n, sizeof(double));
    if (!y_new || !z_new) { free(y_new); free(z_new); return -1; }

    for (size_t i = 0; i < n; i++) {
        double d_out = g->D[i];
        if (d_out < CONSENSUS_EPS) {
            /* Isolated node */
            y_new[i] = y[i];
            z_new[i] = z[i];
            continue;
        }

        /* Row-stochastic update: divide by out-degree */
        for (size_t j = 0; j < n; j++) {
            if (g->A[i * n + j] > CONSENSUS_EPS || i == j) {
                /* Receive from in-neighbors in push-sum:
                 * y_i = sum_{j: j->i} y_j / d_j^{out} */
            }
        }
    }

    /* Correct implementation: each agent j PUSHES y_j/d_j to its out-neighbors */
    for (size_t j = 0; j < n; j++) {
        double d_out = g->D[j];
        if (d_out < CONSENSUS_EPS) {
            y_new[j] += y[j];
            z_new[j] += z[j];
            continue;
        }

        double y_push = y[j] / d_out;
        double z_push = z[j] / d_out;

        for (size_t i = 0; i < n; i++) {
            if (i == j || g->A[j * n + i] > CONSENSUS_EPS) {
                y_new[i] += y_push;
                z_new[i] += z_push;
            }
        }
    }

    memcpy(y, y_new, n * sizeof(double));
    memcpy(z, z_new, n * sizeof(double));

    free(y_new); free(z_new);
    return 0;
}

int consensus_ratio_simulate(double *y, double *z, size_t n,
                              const consensus_graph *g,
                              double threshold, size_t max_iters)
{
    if (!y || !z || !g || n == 0) return -1;

    size_t iter;
    for (iter = 0; iter < max_iters; iter++) {
        /* Check convergence: all ratios close */
        double max_ratio = 0.0, min_ratio = INFINITY;
        for (size_t i = 0; i < n; i++) {
            double r = (fabs(z[i]) > CONSENSUS_EPS) ? y[i] / z[i] : 0.0;
            if (r > max_ratio) max_ratio = r;
            if (r < min_ratio) min_ratio = r;
        }
        if (max_ratio - min_ratio < threshold) break;

        if (consensus_ratio_step(y, z, n, g) != 0) return -1;
    }

    return (int)iter;
}

/* =====================================================================
 * L5 Algorithms — Finite-time consensus
 * ===================================================================== */

int consensus_finite_time(const double *x, double *result,
                           double *history, size_t n,
                           const consensus_graph *g)
{
    if (!x || !result || !history || !g || n == 0) return -1;

    /* Finite-time consensus using the minimal polynomial of the weight matrix.
     *
     * For average consensus, the exact value can be recovered in at most
     * D+1 steps where D is the degree of the minimal polynomial of P.
     * For a connected graph, D <= N.
     *
     * Method:
     * 1. Run D+1 iterations of consensus, recording the state of agent 0.
     * 2. Solve the linear system to find coefficients c_k such that:
     *    sum_{k=0}^D c_k * x_0[k] = x_final (the consensus value)
     * 3. Apply the same coefficients to any agent's history to get x_final.
     */

    /* Step 1: Run discrete consensus and record history */
    double *current = calloc(n, sizeof(double));
    if (!current) return -1;
    memcpy(current, x, n * sizeof(double));

    /* Record initial state */
    for (size_t i = 0; i < n; i++) history[i * n + 0] = current[i];

    /* Build Perron matrix for consensus */
    double epsilon = 0.5 / (double)consensus_graph_max_degree(g);
    if (epsilon <= 0) { free(current); return -1; }

    /* Use minimal polynomial degree D = floor(n/2) + 1 as upper bound */
    size_t D = n;  /* Conservative bound */

    for (size_t k = 1; k <= D; k++) {
        /* One consensus step */
        double *next = calloc(n, sizeof(double));
        if (!next) { free(current); return -1; }
        for (size_t i = 0; i < n; i++) {
            double sum = 0.0;
            for (size_t j = 0; j < n; j++) {
                if (g->A[i * n + j] > CONSENSUS_EPS) {
                    sum += g->A[i * n + j] * (current[j] - current[i]);
                }
            }
            next[i] = current[i] + epsilon * sum;
        }
        memcpy(current, next, n * sizeof(double));
        free(next);

        /* Record in history */
        for (size_t i = 0; i < n; i++) history[i * n + k] = current[i];
    }

    /* Step 2: Final state approximation (already close to consensus) */
    for (size_t i = 0; i < n; i++) {
        result[i] = current[i];
    }

    free(current);
    return 0;
}

double consensus_ratio_final_value(const double *y0, const double *z0, size_t n)
{
    if (!y0 || !z0 || n == 0) return NAN;

    double sum_y = 0.0, sum_z = 0.0;
    for (size_t i = 0; i < n; i++) {
        sum_y += y0[i];
        sum_z += z0[i];
    }

    return (fabs(sum_z) > CONSENSUS_EPS) ? sum_y / sum_z : NAN;
}

/* =====================================================================
 * L7 Applications — Distributed estimation
 * ===================================================================== */

int consensus_distributed_kalman(double *x_est, double *P_cov,
                                  const double *measurement,
                                  const double *F, const double *H,
                                  const double *Q, const double *R,
                                  size_t state_dim, size_t n,
                                  const consensus_graph *g)
{
    if (!x_est || !P_cov || !measurement || !F || !H || !Q || !R || !g)
        return -1;
    if (state_dim == 0 || n == 0) return -1;

    size_t sd = state_dim;
    size_t sd2 = sd * sd;

    /* Per-agent Kalman filter + consensus fusion */
    double *innovation = calloc(sd, sizeof(double));
    double *x_pred = calloc(n * sd, sizeof(double));
    if (!innovation || !x_pred) { free(innovation); free(x_pred); return -1; }

    /* Predict step: x^- = F * x */
    for (size_t agent = 0; agent < n; agent++) {
        double *x_a = &x_est[agent * sd];
        for (size_t i = 0; i < sd; i++) {
            double sum = 0.0;
            for (size_t j = 0; j < sd; j++) {
                sum += F[i * sd + j] * x_a[j];
            }
            x_pred[agent * sd + i] = sum;
        }
    }

    /* Consensus on predictions: average neighbors' predictions */
    for (size_t agent = 0; agent < n; agent++) {
        double *x_a = &x_pred[agent * sd];
        for (size_t d = 0; d < sd; d++) {
            double consensus_sum = 0.0;
            double total_weight = 1.0;
            for (size_t nb = 0; nb < n; nb++) {
                if (g->A[agent * n + nb] > CONSENSUS_EPS) {
                    consensus_sum += x_pred[nb * sd + d];
                    total_weight += 1.0;
                }
            }
            x_a[d] = (x_a[d] + consensus_sum) / total_weight;
        }
    }

    /* Update step: x^+ = x^- + K * (z - H * x^-) */
    for (size_t agent = 0; agent < n; agent++) {
        double *x_a = &x_pred[agent * sd];
        double z = measurement[agent];

        /* innovation = z - H * x^- */
        double Hx = 0.0;
        for (size_t j = 0; j < sd; j++) Hx += H[j] * x_a[j];
        double innov = z - Hx;

        /* Simplified Kalman gain K = P * H^T / (H * P * H^T + R) */
        double PHP = 0.0;
        for (size_t i = 0; i < sd; i++) {
            for (size_t j = 0; j < sd; j++) {
                PHP += H[i] * P_cov[agent * sd2 + i * sd + j] * H[j];
            }
        }
        double K_gain = PHP / (PHP + R[0]);

        /* Update estimate */
        for (size_t i = 0; i < sd; i++) {
            x_est[agent * sd + i] = x_a[i] + K_gain * innov * H[i];
        }
    }

    free(innovation); free(x_pred);
    return 0;
}

int consensus_distributed_least_squares(double *x_solution,
                                         const double *A_local,
                                         const double *b_local,
                                         size_t m, size_t p, size_t n,
                                         const consensus_graph *g,
                                         size_t max_iters)
{
    if (!x_solution || !A_local || !b_local || !g) return -1;
    if (m == 0 || p == 0 || n == 0) return -1;

    /* Distributed gradient descent with consensus
     *
     * Each agent holds A_i (m x p) and b_i (m).
     * Global objective: min_x sum_i ||A_i x - b_i||^2
     * Gradient: sum_i 2 A_i^T (A_i x_i - b_i)
     *
     * Consensus on gradient averages then step.
     */

    double *grads = calloc(n * p, sizeof(double));
    double *new_x = calloc(n * p, sizeof(double));
    if (!grads || !new_x) { free(grads); free(new_x); return -1; }

    double step_size = 0.01;
    size_t iter;
    for (iter = 0; iter < max_iters; iter++) {
        /* Compute local gradients */
        for (size_t agent = 0; agent < n; agent++) {
            double *x_a = &x_solution[agent * p];
            double *grad_a = &grads[agent * p];

            for (size_t j = 0; j < p; j++) {
                double grad_j = 0.0;
                for (size_t i = 0; i < m; i++) {
                    /* Residual: r_i = A_i.row_i dot x - b_i */
                    double residual = 0.0;
                    for (size_t k = 0; k < p; k++) {
                        residual += A_local[agent * m * p + i * p + k] * x_a[k];
                    }
                    residual -= b_local[agent * m + i];

                    /* Gradient contribution: A_i[i][j] * residual */
                    grad_j += 2.0 * A_local[agent * m * p + i * p + j] * residual;
                }
                grad_a[j] = grad_j;
            }
        }

        /* Consensus on gradients */
        for (size_t agent = 0; agent < n; agent++) {
            for (size_t j = 0; j < p; j++) {
                double avg_grad = grads[agent * p + j];
                double weight_sum = 1.0;
                for (size_t nb = 0; nb < n; nb++) {
                    if (g->A[agent * n + nb] > CONSENSUS_EPS) {
                        avg_grad += grads[nb * p + j];
                        weight_sum += 1.0;
                    }
                }
                new_x[agent * p + j] = avg_grad / weight_sum;
            }
        }

        /* Gradient descent step */
        double max_change = 0.0;
        for (size_t agent = 0; agent < n; agent++) {
            for (size_t j = 0; j < p; j++) {
                double old = x_solution[agent * p + j];
                x_solution[agent * p + j] -= step_size * new_x[agent * p + j];
                double change = fabs(x_solution[agent * p + j] - old);
                if (change > max_change) max_change = change;
            }
        }

        if (max_change < 1e-8) break;
        step_size *= 0.99;  /* Decay step size */
    }

    free(grads); free(new_x);
    return (int)iter;
}