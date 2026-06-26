/**
 * consensus_core.h — Core Consensus Protocol Data Structures and Graph Theory
 *
 * Consensus in multi-agent systems: a collection of N autonomous agents
 * achieve agreement on a common value through local information exchange.
 *
 * Mathematical Foundation:
 *   Consider N agents with scalar states x_i(t). The graph G = (V, E)
 *   represents the communication topology where edge (i,j) means agent i
 *   can receive information from agent j.
 *
 *   Graph Laplacian: L = D - A
 *     D = diag(d_1, ..., d_N) where d_i = sum_j a_{ij} (degree)
 *     A = [a_{ij}] adjacency matrix (a_{ij} > 0 if (j,i) in E)
 *
 *   Continuous-time consensus: x_dot(t) = -L x(t)
 *   Discrete-time consensus:   x[k+1] = P x[k], P = I - epsilon*L, 0 < epsilon < 2/lambda_max(L)
 *
 * Key references:
 *   [1] Olfati-Saber R., Fax J.A., Murray R.M. "Consensus and Cooperation
 *       in Networked Multi-Agent Systems" Proc. IEEE 95(1), 2007.
 *   [2] Ren W., Beard R.W. "Distributed Consensus in Multi-vehicle
 *       Cooperative Control" Springer, 2008.
 *   [3] Mesbahi M., Egerstedt M. "Graph Theoretic Methods in Multiagent
 *       Networks" Princeton University Press, 2010.
 *   [4] Bullo F., Cortes J., Martinez S. "Distributed Control of Robotic
 *       Networks" Princeton University Press, 2009.
 *   [5] Jadbabaie A., Lin J., Morse A.S. "Coordination of Groups of
 *       Mobile Autonomous Agents Using Nearest Neighbor Rules"
 *       IEEE TAC 48(6), 2003.
 *   [6] Tsitsiklis J.N. "Problems in Decentralized Decision Making and
 *       Computation" PhD Thesis, MIT, 1984 (LIDS-TH-1429).
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#ifndef CONSENSUS_CORE_H
#define CONSENSUS_CORE_H

#include <stddef.h>
#include <stdint.h>
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1 Definitions — Core Data Types (>=5 independent struct definitions)
 * ========================================================================= */

/**
 * consensus_graph — Undirected/directed communication graph descriptor.
 *
 * Properties of Laplacian L = D - A:
 *   - L * 1 = 0 (row sums are zero, 1 is a right eigenvector)
 *   - L is symmetric positive semi-definite (undirected case)
 *   - lambda_1(L) = 0 with eigenvector 1
 *   - lambda_2(L) > 0 iff G is connected (algebraic connectivity / Fiedler value)
 */
typedef struct {
    size_t   n;          /**< Number of agents (vertices) */
    double  *A;          /**< Adjacency matrix, n*n row-major */
    double  *L;          /**< Graph Laplacian matrix, n*n row-major */
    double  *D;          /**< Degree matrix (diagonal, stored as n-vector) */
    int      directed;   /**< 1 if directed graph (digraph), 0 if undirected */
    double   lambda2;    /**< Algebraic connectivity (Fiedler eigenvalue) */
} consensus_graph;

/**
 * consensus_agent — Individual agent state and local information.
 */
typedef struct {
    size_t   id;             /**< Agent identifier [0, N-1] */
    double   state;          /**< Current consensus state x_i */
    double   initial_state;  /**< Initial value (for averaging verification) */
    double   consensus_error;/**< Local consensus error: max_j |x_i - x_j| */
    size_t   num_neighbors;  /**< Number of neighbors (in-degree) */
    size_t  *neighbors;      /**< Array of neighbor indices */
    double  *weights;        /**< Communication weights a_{ij} */
} consensus_agent;

/**
 * consensus_protocol — Protocol configuration and convergence metrics.
 */
typedef struct {
    int      protocol_type;      /**< CONSENSUS_AVG, CONSENSUS_MAX, CONSENSUS_MIN, CONSENSUS_WEIGHTED */
    int      time_domain;        /**< CONSENSUS_CONTINUOUS or CONSENSUS_DISCRETE */
    double   step_size;          /**< epsilon for discrete-time */
    double   convergence_threshold;/**< Stop when max error < threshold */
    size_t   max_iterations;     /**< Maximum protocol iterations */
    double   convergence_rate;   /**< Estimated asymptotic convergence rate */
    double   final_consensus_value;/**< The value agents converge to */
    size_t   iterations_taken;   /**< Actual iterations until convergence */
} consensus_protocol;

/**
 * consensus_laplacian_eigen — Eigen-decomposition of graph Laplacian.
 *
 * lambda_2 (algebraic connectivity) determines:
 *   - Convergence rate of continuous consensus: O(e^{-lambda_2 t})
 *   - Connectivity robustness: larger lambda_2 -> more robust to edge failures
 * lambda_N / lambda_2 (eigenratio) determines:
 *   - Step size bound for discrete consensus: epsilon < 2/lambda_N
 */
typedef struct {
    size_t   n;          /**< Number of eigenvalues */
    double  *eigenvalues;/**< Sorted [lambda_1=0, lambda_2, ..., lambda_N] */
    double  *eigenvectors;/**< n*n row-major eigenvector matrix U */
    double   algebraic_connectivity; /**< lambda_2 (Fiedler value) */
    double   eigenratio;  /**< lambda_N / lambda_2 */
    double   total_variation; /**< sum |x_i - x_bar|^2 = x^T L x */
} consensus_laplacian_eigen;

/**
 * consensus_metrics — Detailed convergence analysis metrics.
 */
typedef struct {
    double   max_disagreement;  /**< max_{i,j} |x_i - x_j| */
    double   mse;               /**< (1/N)sum(x_i - x_bar)^2 */
    double   disagreement_energy;/**< x^T L x */
    double   tau;               /**< Time constant: 1/lambda_2 (continuous) */
    int      converged;         /**< 1 if max_disagreement < threshold */
} consensus_metrics;

/**
 * consensus_system — Complete multi-agent consensus system descriptor.
 */
typedef struct {
    consensus_graph        graph;        /**< Communication topology */
    consensus_agent       *agents;       /**< Array of N agents */
    size_t                 n;            /**< Number of agents */
    consensus_protocol     protocol;     /**< Active protocol parameters */
    consensus_metrics      metrics;      /**< Current convergence metrics */
    consensus_laplacian_eigen eigen;     /**< Spectral decomposition */
    double               **state_history;/**< Optional: state trajectory */
    size_t                 history_len;  /**< Length of recorded history */
} consensus_system;

/* Protocol type constants */
#define CONSENSUS_AVG      0
#define CONSENSUS_MAX      1
#define CONSENSUS_MIN      2
#define CONSENSUS_WEIGHTED 3
#define CONSENSUS_RATIO    4
#define CONSENSUS_PUSH_SUM 5

/* Time domain constants */
#define CONSENSUS_CONTINUOUS 0
#define CONSENSUS_DISCRETE   1

/* Graph type constants */
#define CONSENSUS_GRAPH_UNDIRECTED 0
#define CONSENSUS_GRAPH_DIRECTED   1

/* =========================================================================
 * L2 Core Concepts — Graph operations, consensus evaluation
 * ========================================================================= */

int consensus_graph_init(consensus_graph *g, size_t n, int directed);
void consensus_graph_free(consensus_graph *g);
int consensus_graph_add_edge(consensus_graph *g, size_t i, size_t j, double weight);
int consensus_graph_update_laplacian(consensus_graph *g);
int consensus_graph_is_connected(const consensus_graph *g);
int consensus_graph_degree(const consensus_graph *g, size_t i);
int consensus_graph_max_degree(const consensus_graph *g);

/* =========================================================================
 * L3 Mathematical Structures — Laplacian spectral analysis
 * ========================================================================= */

int consensus_laplacian_eigen_compute(consensus_laplacian_eigen *eig,
                                       const consensus_graph *g);
void consensus_laplacian_eigen_free(consensus_laplacian_eigen *eig);
double consensus_rayleigh_quotient(const consensus_graph *g,
                                    const double *x, size_t n);
double consensus_average(const double *x, size_t n);
int consensus_degree_matrix(consensus_graph *g);

/* =========================================================================
 * L4 Fundamental Laws — Convergence theorems
 * ========================================================================= */

int consensus_check_convergence_condition(const consensus_graph *g,
                                           const consensus_protocol *protocol);
int consensus_perron_matrix(double *P, const consensus_graph *g, double epsilon);
double consensus_verify_average_invariance(const consensus_graph *g);
double consensus_estimate_convergence_rate(const consensus_graph *g,
                                            const consensus_protocol *protocol);

/* =========================================================================
 * Memory management
 * ========================================================================= */

consensus_graph *consensus_graph_alloc(size_t n, int directed);
consensus_agent *consensus_agents_alloc(size_t n);
consensus_laplacian_eigen *consensus_laplacian_eigen_alloc(size_t n);
consensus_system *consensus_system_alloc(size_t n, int directed);
void consensus_system_free(consensus_system *sys);
void consensus_agents_free(consensus_agent *agents, size_t n);

/* Graph topology generators */
int consensus_graph_complete(consensus_graph *g);
int consensus_graph_cycle(consensus_graph *g);
int consensus_graph_path(consensus_graph *g);
int consensus_graph_star(consensus_graph *g);
int consensus_graph_random_geometric(consensus_graph *g, double radius);

#ifdef __cplusplus
}
#endif

#endif /* CONSENSUS_CORE_H */