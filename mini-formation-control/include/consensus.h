/**
 * @file consensus.h
 * @brief Consensus protocols for multi-agent coordination.
 *
 * Knowledge Coverage: L2 Core Concepts, L5 Algorithms
 *
 * Consensus is the fundamental building block of distributed
 * multi-agent control. All formation control strategies rely
 * on consensus or its variants to achieve agreement on shared
 * quantities (positions, velocities, formation center, etc.).
 *
 * References:
 * - Olfati-Saber & Murray (2004) "Consensus problems in networks"
 * - Ren & Beard (2008) Distributed Consensus in Multi-vehicle Cooperative Control
 * - Mesbahi & Egerstedt (2010) Graph Theoretic Methods in Multiagent Networks
 *
 * Curriculum:
 * - MIT 6.832 Underactuated Robotics
 * - Stanford AA 274A Principles of Robot Autonomy
 * - CMU 16-715 Advanced Robot Control
 */

#ifndef CONSENSUS_H
#define CONSENSUS_H

#include "formation_types.h"

/* ================================================================
 * L2: Consensus Variants
 * ================================================================ */

/*
 * Continuous-time first-order consensus:
 *   x_dot_i = - sum_{j in N_i} a_ij (x_i - x_j)
 *
 * In vector form: x_dot = -L x where L is the graph Laplacian.
 *
 * Convergence: For connected undirected graph,
 *   ||x_i(t) - x_avg|| <= ||x(0)|| * e^{-lambda_2 t}
 * where lambda_2 = algebraic connectivity of L.
 *
 * The final consensus value is x_avg = (1/n) sum_i x_i(0)
 * for undirected balanced graphs (average consensus).
 */
void consensus_continuous_first_order(const FormationGraph *g,
    const double x0[], double t_max, double dt, double result[]);

/*
 * Discrete-time consensus:
 *   x[k+1] = x[k] - epsilon * sum_{j in N_i} a_ij (x_i[k] - x_j[k])
 *
 * In matrix form: x[k+1] = (I - epsilon L) x[k] = P x[k]
 * where P is the Perron matrix (doubly stochastic if graph is balanced).
 *
 * Convergence condition: 0 < epsilon < 2 / lambda_n(L)
 * Optimal epsilon* = 2 / (lambda_2 + lambda_n) minimizes convergence time.
 */
void consensus_discrete_iteration(const FormationGraph *g,
    const double x0[], double epsilon, int max_steps,
    double result[]);

/*
 * Consensus on velocity — second-order consensus:
 *   p_dot_i = v_i
 *   v_dot_i = - sum a_ij [ (p_i - p_j) + gamma (v_i - v_j) ]
 *
 * This achieves agreement on both position AND velocity,
 * crucial for formation flight where agents must match speeds.
 *
 * Ren (2007): Consensus is reached iff the directed graph
 * contains a spanning tree and gamma > gamma_critical.
 */
void consensus_second_order(const FormationGraph *g,
    const double p0[], const double v0[],
    double gamma, double t_max, double dt,
    double p_result[], double v_result[]);

/*
 * Max-consensus: x_i[k+1] = max_{j in N_i cup {i}} x_j[k]
 *
 * Convergence in at most diam(G) steps on any graph.
 * Used for leader election, extrema finding in sensor networks.
 * Not a linear protocol — requires max operator.
 */
void consensus_max(const FormationGraph *g,
    const double x0[], int max_steps, double result[]);

/*
 * Min-consensus: x_i[k+1] = min_{j in N_i cup {i}} x_j[k]
 *
 * Dual of max-consensus. Same convergence properties.
 * Used for finding minimum sensor readings, safe distance bounds.
 */
void consensus_min(const FormationGraph *g,
    const double x0[], int max_steps, double result[]);

/*
 * Weighted consensus with heterogeneous weights:
 *   x_dot_i = - sum w_ij (x_i - x_j) + b_i (u_i - x_i)
 *
 * The term b_i (u_i - x_i) introduces a reference input,
 * enabling formation offset tracking. b_i > 0 for leaders.
 *
 * This is the foundation of leader-follower formation control
 * where leaders track desired trajectories and followers
 * consensus to maintain the formation shape.
 */
void consensus_weighted_with_input(const FormationGraph *g,
    const double x0[], const double weights[],
    const double input[], const double input_gain[],
    double t_max, double dt, double result[]);

/*
 * Consensus convergence rate estimation.
 *
 * For undirected graphs, the worst-case convergence rate is
 * determined by the algebraic connectivity lambda_2(L):
 *
 *   t_epsilon = (1/lambda_2) * ln(||x(0)|| / epsilon)
 *
 * This function computes both the theoretical rate and
 * an empirical estimate from simulation.
 */
double consensus_estimate_convergence_rate(const FormationGraph *g,
    double epsilon);

/*
 * Laplacian flow reconstruction:
 * Given the graph Laplacian L, simulate the heat equation on the graph:
 *   x_dot = -L x
 *
 * This is equivalent to consensus but generalized to:
 * - Graph heat kernel: H(t) = exp(-L t)
 * - Diffusion distances based on L^+ pseudoinverse
 * - Spectral clustering via Fiedler vector (eigenvector of lambda_2)
 */
void laplacian_flow(const FormationGraph *g,
    const double x0[], double t, double result[]);

/*
 * Compute the Fiedler vector (eigenvector corresponding to lambda_2).
 * The Fiedler vector is fundamental to spectral graph partitioning:
 * positive entries form one partition, negative entries the other.
 *
 * Used in formation splitting/merging: agents with same sign
 * naturally cluster together.
 */
int  consensus_fiedler_vector(const FormationGraph *g, double fiedler[]);

/*
 * Finite-time consensus via ratio consensus:
 *
 * Each agent maintains two variables (y_i, z_i):
 *   y_i[k+1] = sum_j P_ij y_j[k]
 *   z_i[k+1] = sum_j P_ij z_j[k]
 * Then x_i[k] = y_i[k] / z_i[k] converges to the weighted average.
 *
 * This works even with time-varying directed graphs (digraphs)
 * provided the graph is "jointly strongly connected".
 */
void consensus_ratio(const FormationGraph *g,
    const double x0[], int max_steps, double result[]);

/*
 * Event-triggered consensus (L8 Advanced Topic).
 *
 * Agents only communicate when their local error exceeds a threshold:
 *   e_i(t) = x_i(t_k) - x_i(t)   (measurement error since last event)
 *   Trigger when |e_i(t)| > sigma |sum_j a_ij (x_i(t_k) - x_j(t'_k))|
 *
 * This dramatically reduces communication while preserving
 * asymptotic convergence. Key result (Dimarogonas et al., 2012):
 * Zeno behavior is excluded (minimum inter-event time > 0).
 */
void consensus_event_triggered(const FormationGraph *g,
    const double x0[], double sigma, double t_max,
    int *event_counts, double result[]);

#endif /* CONSENSUS_H */
