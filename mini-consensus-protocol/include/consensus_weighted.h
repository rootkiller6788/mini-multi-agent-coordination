/**
 * consensus_weighted.h — Weighted and Ratio Consensus Protocols
 *
 * Weighted Consensus: agents converge to a weighted average
 *   x_i(t) -> (sum_j w_j x_j(0)) / (sum_j w_j)
 *
 * Ratio Consensus: for directed graphs, achieves average consensus
 * without requiring doubly stochastic weight matrices. Each agent
 * maintains two variables (numerator y_i, denominator z_i) and
 * computes the ratio y_i/z_i which converges to:
 *   y_i/z_i -> (sum_j y_j(0)) / (sum_j z_j(0))
 *
 * This is essential for digraphs where standard consensus fails
 * unless the weight matrix is column-stochastic.
 *
 * Key references:
 *   [1] Dominguez-Garcia A.D., Hadjicostis C.N. (2010) "Coordination
 *       and Control of Distributed Energy Resources" CDC 2010.
 *   [2] Benezit F. et al. (2010) "Interval Consensus: From Quantized
 *       Gossip to Voting" IEEE TAC 55(3).
 *   [3] Charalambous T. et al. (2015) "When to Stop Iterating in
 *       Digraphs of Arbitrary Topology" IEEE TAC 60(3).
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#ifndef CONSENSUS_WEIGHTED_H
#define CONSENSUS_WEIGHTED_H

#include "consensus_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L2 Core Concepts — Weighted consensus
 * ========================================================================= */

/**
 * consensus_weighted_step — Single weighted-average consensus step.
 *
 * Each agent i has a weight w_i > 0. The protocol converges to:
 *   x* = (sum w_i x_i(0)) / (sum w_i)
 *
 * This generalizes standard average consensus (w_i = 1 for all i).
 * Applications: weighted sensor fusion, prioritized agent opinions.
 *
 * Modified Laplacian:
 *   L_w = W^{-1} L    (left-multiplied by inverse weight matrix)
 *
 * Complexity: O(N^2).
 *
 * @param x       State vector (input/output)
 * @param weights Agent importance weights
 * @param n       Number of agents
 * @param g       Graph
 * @param epsilon Step size
 * @return 0 on success
 */
int consensus_weighted_step(double *x, const double *weights,
                             size_t n, const consensus_graph *g,
                             double epsilon);

/**
 * consensus_weighted_simulate — Run weighted consensus to convergence.
 *
 * @param sys       Consensus system
 * @param weights   Agent weights
 * @param epsilon   Step size
 * @param max_iters Maximum iterations
 * @return Iterations taken
 */
int consensus_weighted_simulate(consensus_system *sys,
                                 const double *weights,
                                 double epsilon, size_t max_iters);

/* =========================================================================
 * L3 Mathematical Structures — Ratio consensus
 * ========================================================================= */

/**
 * consensus_ratio_step — Single ratio-consensus iteration.
 *
 * For directed graphs, each agent i maintains (y_i, z_i):
 *   y_i[k+1] = sum_{j in N_i} y_j[k] / d_j^{out}
 *   z_i[k+1] = sum_{j in N_i} z_j[k] / d_j^{out}
 *
 * The state estimate is: x_i[k] = y_i[k] / z_i[k]
 *
 * This converges to x_i -> (sum y_i(0)) / (sum z_i(0)) for any
 * strongly connected digraph, without requiring column-stochasticity.
 *
 * Reference: Dominguez-Garcia & Hadjicostis (2010), CDC.
 *
 * Complexity: O(N^2) per step.
 *
 * @param y       Numerator variables (input/output)
 * @param z       Denominator variables (input/output)
 * @param n       Number of agents
 * @param g       Directed graph
 * @return 0 on success
 */
int consensus_ratio_step(double *y, double *z, size_t n,
                          const consensus_graph *g);

/**
 * consensus_ratio_simulate — Run ratio consensus to convergence.
 *
 * Convergence criterion: max |y_i/z_i - y_j/z_j| < threshold.
 *
 * @param y          Numerator variables
 * @param z          Denominator variables
 * @param n          Number of agents
 * @param g          Directed graph
 * @param threshold  Convergence threshold
 * @param max_iters  Maximum iterations
 * @return Iterations taken
 */
int consensus_ratio_simulate(double *y, double *z, size_t n,
                              const consensus_graph *g,
                              double threshold, size_t max_iters);

/* =========================================================================
 * L5 Algorithms — Finite-time consensus
 * ========================================================================= */

/**
 * consensus_finite_time — Exact consensus in finite steps.
 *
 * Uses the minimal polynomial of the weight matrix to compute the
 * exact consensus value in at most N steps (for N agents).
 *
 * Method: Each agent maintains a history of its last D+1 values
 * (where D is the degree of the minimal polynomial of P).
 * Using the annihilating polynomial coefficients, the agent
 * can compute the exact final consensus value.
 *
 * This is fundamentally different from asymptotic consensus:
 * the exact value is recovered, not approximated.
 *
 * Reference: Sundaram S., Hadjicostis C.N. (2007) "Finite-Time
 *   Distributed Consensus in Graphs with Time-Invariant Topologies"
 *   ACC 2007.
 *
 * @param x        State vector (input)
 * @param result   Exact consensus values (output, length n)
 * @param history  Agent state history (n * (N+1) matrix, row-major)
 * @param n        Number of agents
 * @param g        Graph
 * @return 0 on success
 */
int consensus_finite_time(const double *x, double *result,
                           double *history, size_t n,
                           const consensus_graph *g);

/**
 * consensus_ratio_final_value — Compute the theoretical ratio consensus value.
 *
 * Given initial conditions, computes what ratio consensus converges to.
 * Useful for verification and testing.
 *
 * @param y0      Initial numerators
 * @param z0      Initial denominators
 * @param n       Number of agents
 * @return Theoretical consensus value
 */
double consensus_ratio_final_value(const double *y0, const double *z0, size_t n);

/* =========================================================================
 * L7 Applications — Distributed estimation
 * ========================================================================= */

/**
 * consensus_distributed_kalman — Consensus-based distributed Kalman filter.
 *
 * Each agent runs a local Kalman filter and fuses estimates via consensus:
 *   Prediction: x_i^- = F x_i + B u_i
 *   Consensus:  x_i = sum_j w_{ij} x_j^-  (fuse predictions)
 *   Update:     x_i^+ = x_i + K_i (z_i - H x_i)
 *
 * This achieves globally optimal estimation asymptotically without
 * a central fusion center. Used in distributed target tracking,
 * UAV formation navigation, and smart grid state estimation.
 *
 * Reference: Olfati-Saber R. (2007) "Distributed Kalman Filtering
 *   for Sensor Networks" CDC 2007.
 *
 * Complexity: O(N^2 + N*d_state^2) per step.
 *
 * @param x_est        Agent state estimates (n * state_dim, row-major)
 * @param P_cov        Agent covariances (n * state_dim^2, row-major)
 * @param measurement  Per-agent measurement
 * @param F            State transition matrix
 * @param H            Observation matrix
 * @param Q            Process noise covariance
 * @param R            Measurement noise covariance
 * @param state_dim    State dimension
 * @param n            Number of agents
 * @param g            Communication graph
 * @return 0 on success
 */
int consensus_distributed_kalman(double *x_est, double *P_cov,
                                  const double *measurement,
                                  const double *F, const double *H,
                                  const double *Q, const double *R,
                                  size_t state_dim, size_t n,
                                  const consensus_graph *g);

/**
 * consensus_distributed_least_squares — Distributed least squares via consensus.
 *
 * Solves min_x ||A x - b||^2 in a distributed manner where each agent
 * holds a block row of A and b. Consensus is used to average local
 * gradient or Hessian information.
 *
 * @param x_solution  Output solution vector
 * @param A_local     Local data matrix (per agent)
 * @param b_local     Local observation vector (per agent)
 * @param m           Rows per agent
 * @param p           Solution dimension
 * @param n           Number of agents
 * @param g           Graph
 * @param max_iters   Maximum iterations
 * @return 0 on success
 */
int consensus_distributed_least_squares(double *x_solution,
                                         const double *A_local,
                                         const double *b_local,
                                         size_t m, size_t p, size_t n,
                                         const consensus_graph *g,
                                         size_t max_iters);

#ifdef __cplusplus
}
#endif

#endif /* CONSENSUS_WEIGHTED_H */