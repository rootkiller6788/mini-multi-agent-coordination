/**
 * consensus_maxmin.h — Max-Consensus and Min-Consensus Protocols
 *
 * Unlike average consensus which computes the mean, max/min consensus
 * protocols compute the element-wise maximum or minimum of initial states.
 *
 * Max-Consensus:
 *   x_i[k+1] = max_{j in N_i U {i}} x_j[k]
 *
 * After D iterations (where D is the graph diameter), all agents agree
 * on max_i x_i(0). This is fundamentally different from average consensus:
 * convergence is in finite time, not asymptotic.
 *
 * Min-Consensus:
 *   x_i[k+1] = min_{j in N_i U {i}} x_j[k]
 *
 * Symmetric to max-consensus. Combined, they enable distributed computation
 * of order statistics, range, and quantiles.
 *
 * Applications:
 *   - Leader election in distributed systems
 *   - Distributed clock synchronization (max-consensus on timestamps)
 *   - Sensor networks: max temperature, min pressure detection
 *   - Distributed constraint satisfaction
 *
 * Key references:
 *   [1] Iutzeler F., Ciblat P., Jakubowicz J. (2013) "Analysis of
 *       Max-Consensus Algorithms in Wireless Channels" IEEE TSP 60(11).
 *   [2] Nejad B.M. et al. (2009) "Distributed Median Solver via
 *       Max-Min Consensus" CDC 2009.
 *   [3] Cortes J. (2008) "Distributed Algorithms for Reaching Consensus
 *       on General Functions" Automatica 44(3).
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#ifndef CONSENSUS_MAXMIN_H
#define CONSENSUS_MAXMIN_H

#include "consensus_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L2 Core Concepts — Max/Min consensus
 * ========================================================================= */

/**
 * consensus_max_step — Single max-consensus iteration.
 *
 *   x_i[k+1] = max_{j in N_i U {i}} x_j[k]
 *
 * After at most D iterations (graph diameter), all x_i equal max_i x_i(0).
 *
 * Monotonicity: x_i[k+1] >= x_i[k] for all i (non-decreasing).
 *
 * Complexity: O(|E|) per step.
 *
 * @param x       State vector (input/output, length n)
 * @param n       Number of agents
 * @param g       Graph (defines neighborhoods)
 * @return 0 on success
 */
int consensus_max_step(double *x, size_t n, const consensus_graph *g);

/**
 * consensus_min_step — Single min-consensus iteration.
 *
 *   x_i[k+1] = min_{j in N_i U {i}} x_j[k]
 *
 * After at most D iterations, all x_i equal min_i x_i(0).
 * Monotonicity: x_i[k+1] <= x_i[k] for all i (non-increasing).
 *
 * Complexity: O(|E|) per step.
 *
 * @param x       State vector (input/output)
 * @param n       Number of agents
 * @param g       Graph
 * @return 0 on success
 */
int consensus_min_step(double *x, size_t n, const consensus_graph *g);

/**
 * consensus_max_simulate — Run max-consensus to convergence.
 *
 * Converges in at most graph_diameter iterations. Detects convergence
 * when no state changes between iterations.
 *
 * @param sys        Consensus system
 * @param max_iters  Maximum iterations (typically diameter is sufficient)
 * @return Iterations taken, or -1 on error
 */
int consensus_max_simulate(consensus_system *sys, size_t max_iters);

/**
 * consensus_min_simulate — Run min-consensus to convergence.
 *
 * @param sys        Consensus system
 * @param max_iters  Maximum iterations
 * @return Iterations taken, or -1 on error
 */
int consensus_min_simulate(consensus_system *sys, size_t max_iters);

/* =========================================================================
 * L3 Mathematical Structures — Graph diameter and propagation
 * ========================================================================= */

/**
 * consensus_graph_diameter — Compute the graph diameter.
 *
 * The diameter D is the maximum shortest-path distance between any two
 * vertices. For max/min consensus:
 *   - Convergence time = D iterations (worst case)
 *   - The value propagates one hop per iteration
 *
 * Computed via all-pairs shortest paths (Floyd-Warshall for dense,
 * BFS from each vertex for sparse).
 *
 * Complexity: O(N^3) Floyd-Warshall.
 *
 * @param g       Graph
 * @param diameter Output: graph diameter
 * @return 0 on success, -1 if graph disconnected
 */
int consensus_graph_diameter(const consensus_graph *g, size_t *diameter);

/**
 * consensus_graph_eccentricity — Compute eccentricity of each vertex.
 *
 * Eccentricity of vertex i = max_j distance(i,j).
 * The diameter is max_i eccentricity(i).
 * The radius is min_i eccentricity(i).
 *
 * @param g             Graph
 * @param eccentricity  Output array of length n
 * @param radius        Output: graph radius
 * @return 0 on success
 */
int consensus_graph_eccentricity(const consensus_graph *g,
                                  size_t *eccentricity, size_t *radius);

/* =========================================================================
 * L5 Algorithms — Combined max-min for order statistics
 * ========================================================================= */

/**
 * consensus_median — Distributed median computation via max-min.
 *
 * Uses the power method on graphs to compute the median of initial states.
 * Each agent alternates between max and min consensus to converge
 * to the median value. Requires max-min consensus on two parallel
 * state variables.
 *
 * Reference: Franceschelli M., Giua A., Seatzu C. (2009) "Distributed
 *   Median Consensus" IEEE CDC 2009.
 *
 * @param states     State vector (input/output)
 * @param n          Number of agents
 * @param g          Graph
 * @param max_iters  Maximum iterations
 * @return Iterations taken
 */
int consensus_median(double *states, size_t n,
                      const consensus_graph *g, size_t max_iters);

/**
 * consensus_quantile — Distributed quantile computation.
 *
 * Computes the q-th quantile (0 <= q <= 1) of initial states via
 * iterative max-min filtering.
 *
 * @param states     State vector
 * @param n          Number of agents
 * @param g          Graph
 * @param q          Quantile [0,1]
 * @param max_iters  Maximum iterations
 * @return 0 on success
 */
int consensus_quantile(double *states, size_t n,
                        const consensus_graph *g, double q, size_t max_iters);

/**
 * consensus_range — Distributed computation of value range.
 *
 * Computes max - min across all initial states using parallel
 * max-consensus and min-consensus.
 *
 * @param states   State vector (modified in-place)
 * @param range_out Output: max(state) - min(state)
 * @param n        Number of agents
 * @param g        Graph
 * @return 0 on success
 */
int consensus_range(double *states, double *range_out,
                     size_t n, const consensus_graph *g);

/* =========================================================================
 * L7 Applications — Clock synchronization
 * ========================================================================= */

/**
 * consensus_clock_sync — Distributed clock synchronization via max-consensus.
 *
 * Each agent has a local clock value. Max-consensus drives all clocks
 * to the maximum (fastest) clock, achieving synchronization.
 *
 * This is the basis of the IEEE 1588 Precision Time Protocol (PTP)
 * and many wireless sensor network time sync protocols.
 *
 * Reference: Schenato L., Fiorentin F. (2011) "Average TimeSynch:
 *   A Consensus-Based Protocol for Clock Synchronization in
 *   Wireless Sensor Networks" Automatica 47(9).
 *
 * @param clocks       Agent clock values (input/output)
 * @param n            Number of agents
 * @param g            Graph
 * @param drift_rate   Per-agent clock drift (ppm)
 * @param interval     Resynchronization interval (seconds)
 * @return 0 on success
 */
int consensus_clock_sync(double *clocks, const double *drift_rate,
                          size_t n, const consensus_graph *g,
                          double interval);

/**
 * consensus_leader_election — Distributed leader election via max-consensus.
 *
 * Each agent has a unique ID. After max-consensus, all agents agree
 * on the maximum ID, which becomes the leader.
 *
 * Time complexity: O(diameter) message hops.
 * Message complexity: O(|E| * diameter).
 *
 * @param ids         Agent IDs (must be unique, input: IDs, output: leader ID for all)
 * @param n           Number of agents
 * @param g           Graph
 * @param leader_id   Output: the elected leader ID
 * @return 0 on success
 */
int consensus_leader_election(double *ids, size_t n,
                               const consensus_graph *g, double *leader_id);

#ifdef __cplusplus
}
#endif

#endif /* CONSENSUS_MAXMIN_H */