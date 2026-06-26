/**
 * consensus_discrete.h — Discrete-Time Consensus Protocols
 *
 * In discrete time, the consensus update equation is:
 *   x[k+1] = P x[k]
 * where P = I - epsilon*L is the Perron matrix (0 < epsilon < 2/lambda_N).
 *
 * For connected undirected graphs with epsilon in the proper range,
 * P is doubly stochastic and primitive, so by the Perron-Frobenius theorem:
 *   lim_{k->inf} P^k = (1/N) 1*1^T  (the rank-1 averaging matrix)
 *
 * The convergence rate is geometric with factor mu = SLEM(P).
 *
 * Weight selection (Metropolis-Hastings weights):
 *   w_{ij} = 1 / (1 + max(d_i, d_j))     for j in N_i
 *   w_{ii} = 1 - sum_{j in N_i} w_{ij}
 *
 * These weights guarantee fastest convergence (Boyd et al., 2004).
 *
 * Key references:
 *   [1] Xiao L., Boyd S. (2004) "Fast Linear Iterations for Distributed
 *       Averaging" Systems & Control Letters 53(1).
 *   [2] Xiao L., Boyd S., Kim S.-J. (2007) "Distributed Average Consensus
 *       with Least-Mean-Square Deviation" J. Parallel Dist. Comp. 67(1).
 *   [3] Olshevsky A., Tsitsiklis J.N. (2009) "Convergence Speed in
 *       Distributed Consensus and Averaging" SIAM Review 53(4).
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#ifndef CONSENSUS_DISCRETE_H
#define CONSENSUS_DISCRETE_H

#include "consensus_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L2 Core Concepts — Discrete-time consensus
 * ========================================================================= */

/** Single discrete-time consensus iteration. O(N^2). */
int consensus_discrete_step(double *x, size_t n,
                             const consensus_graph *g, double epsilon);

/** Sparse O(|E|) discrete consensus step. */
int consensus_discrete_step_sparse(double *x, size_t n,
                                    const consensus_graph *g, double epsilon);

/** Run discrete consensus to convergence. */
int consensus_discrete_simulate(consensus_system *sys,
                                 double epsilon, size_t max_iters);

/** Simulate and record state trajectory. */
int consensus_discrete_simulate_history(consensus_system *sys,
                                         double epsilon, size_t max_iters,
                                         size_t record_every);

/* =========================================================================
 * L3 Mathematical Structures — Weight matrices
 * ========================================================================= */

/** Compute Metropolis-Hastings weights for optimal convergence. */
int consensus_metropolis_weights(double *W, const consensus_graph *g);

/** Compute constant edge weights (simplest convergent scheme). */
int consensus_constant_weights(double *W, const consensus_graph *g);

/** Compute local-degree-based weights (row-stochastic). */
int consensus_local_degree_weights(double *W, const consensus_graph *g);

/* =========================================================================
 * L4 Fundamental Laws — Convergence bounds
 * ========================================================================= */

/** Compute Second Largest Eigenvalue Modulus (SLEM) of Perron matrix. */
double consensus_discrete_slem(const consensus_graph *g, double epsilon);

/** Estimate iterations/time to reach epsilon-accuracy. */
double consensus_epsilon_convergence_time(const consensus_graph *g,
                                           double epsilon, double eps);

/* =========================================================================
 * L5 Algorithms — Gossip and asynchronous protocols
 * ========================================================================= */

/** Randomized pairwise gossip step. O(1). */
int consensus_gossip_step(double *x, size_t n,
                           const consensus_graph *g, unsigned int *seed);

/** Broadcast gossip: one agent broadcasts to all neighbors. */
int consensus_broadcast_gossip(double *x, size_t n,
                                const consensus_graph *g,
                                double gamma, unsigned int *seed);

/** Push-Sum protocol for directed graphs (Kempe et al., 2003). */
int consensus_push_sum(double *s, double *w, size_t n,
                        const consensus_graph *g);

/* =========================================================================
 * L8 Advanced — Quantized consensus
 * ========================================================================= */

/** Consensus with quantized communication (finite bit-rate). */
int consensus_quantized_step(double *x, size_t n,
                              const consensus_graph *g,
                              double eps, double delta);

#ifdef __cplusplus
}
#endif

#endif /* CONSENSUS_DISCRETE_H */