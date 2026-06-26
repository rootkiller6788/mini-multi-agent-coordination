#ifndef CONSENSUS_H
#define CONSENSUS_H

/**
 * mini-flocking-swarming: Consensus Protocols (L2 Core Concepts, L5 Algorithms)
 *
 * Distributed consensus algorithms for multi-agent coordination.
 * Agents exchange information with neighbors to reach agreement on
 * a common value (position, velocity, heading, etc.).
 *
 * Core Theorem (Olfati-Saber & Murray 2004):
 *   For a connected undirected graph G = (V, E) with Laplacian L,
 *   the continuous-time consensus protocol dx/dt = -Lx achieves
 *   average consensus: x_i(t) -> (1/N)*sum_j x_j(0) as t -> infinity.
 *
 * References:
 *   Olfati-Saber & Murray (2004) "Consensus problems in networks..." IEEE TAC
 *   Jadbabaie, Lin, Morse (2003) "Coordination of groups of mobile agents"
 *   Ren & Beard (2005) "Consensus seeking in multiagent systems"
 *
 * Course Mapping:
 *   MIT 6.832 - Consensus and distributed estimation
 *   Stanford AA278 - Multi-vehicle consensus
 *   Berkeley CS278 - Distributed algorithmic mechanisms
 */

#include "agent.h"

/**
 * struct consensus_protocol - Configuration for consensus protocol
 * @protocol_type: 0=discrete, 1=continuous
 * @gain: Consensus gain (step size for discrete, coupling for continuous)
 * @max_iterations: Maximum iterations for discrete consensus
 * @tolerance: Convergence tolerance
 * @use_max_consensus: 1 for max-consensus, 0 for average consensus
 */
typedef struct {
    int protocol_type;
    double gain;
    int max_iterations;
    double tolerance;
    int use_max_consensus;
} consensus_protocol_t;

/* ===== Discrete-Time Consensus (L5 Algorithms) ===== */

/**
 * consensus_discrete_average - Discrete-time average consensus
 * @values: Array of agent values (length N), modified in place
 * @adjacency: Adjacency matrix (N x N, flattened row-major)
 * @N: Number of agents
 * @params: Protocol parameters
 * @iterations: Output: actual iterations to convergence
 * @returns: 0 on convergence, -1 if max iterations exceeded
 *
 * Update rule: x_i(k+1) = x_i(k) + eps * sum_j a_ij * (x_j(k) - x_i(k))
 *
 * Theorem (Jadbabaie et al. 2003):
 *   Convergence guaranteed if: 0 < eps < 1/max_degree
 *   and the union graph is connected over bounded intervals.
 */
int consensus_discrete_average(double *values,
                               const double *adjacency,
                               int N,
                               const consensus_protocol_t *params,
                               int *iterations);

/**
 * consensus_discrete_max - Discrete-time max/min consensus
 * @values: Array of values (modified in place)
 * @adjacency: Adjacency matrix
 * @N: Number of agents
 * @params: Protocol parameters
 * @iterations: Output iterations
 * @use_max: 1 for max consensus, 0 for min consensus
 *
 * Update rule: x_i(k+1) = max_{j in N_i} x_j(k)  (or min)
 *
 * Theorem: Max consensus converges in at most D steps where D is the
 *   graph diameter (for fixed connected graphs).
 */
int consensus_discrete_max(double *values,
                           const double *adjacency,
                           int N,
                           const consensus_protocol_t *params,
                           int *iterations,
                           int use_max);

/* ===== Continuous-Time Consensus (L5 Algorithms) ===== */

/**
 * consensus_continuous_euler - Continuous-time consensus via Euler integration
 * @values: Agent values (modified in place)
 * @laplacian: Laplacian matrix L = D - A (N x N, row-major)
 * @N: Number of agents
 * @dt: Time step for Euler integration
 * @num_steps: Number of integration steps
 *
 * ODE: dx/dt = -L * x
 * Euler: x(t+dt) = x(t) - dt * L * x(t)
 *
 * Theorem (Olfati-Saber 2004):
 *   If G is connected, x(t) -> alpha * 1 where alpha = (1/N)*sum x_i(0).
 *   Convergence rate bounded by lambda_2(L), the algebraic connectivity.
 */
void consensus_continuous_euler(double *values,
                                const double *laplacian,
                                int N,
                                double dt,
                                int num_steps);

/**
 * consensus_position_rendezvous - Achieve rendezvous via position consensus
 * @swarm: Swarm state (agents converge to common position)
 * @laplacian: Laplacian matrix
 * @dt: Time step
 * @num_steps: Number of steps
 *
 * L6 Canonical Problem: Rendezvous
 * Each agent moves according to: dx_i/dt = sum_j a_ij * (x_j - x_i)
 * All agents converge to centroid if graph is connected.
 */
void consensus_position_rendezvous(swarm_state_t *swarm,
                                   const double *laplacian,
                                   double dt,
                                   int num_steps);

/**
 * consensus_velocity_matching - Achieve velocity consensus (flocking alignment)
 * @swarm: Swarm state
 * @laplacian: Laplacian matrix
 * @dt: Time step
 * @num_steps: Number of steps
 *
 * ODE: dv_i/dt = sum_j a_ij * (v_j - v_i)
 * All velocities converge to common value if graph connected.
 */
void consensus_velocity_matching(swarm_state_t *swarm,
                                 const double *laplacian,
                                 double dt,
                                 int num_steps);

/**
 * consensus_check_convergence - Check if consensus has been reached
 * @values: Array of values
 * @N: Number of agents
 * @tolerance: Maximum allowed deviation from mean
 * @returns: 1 if converged, 0 if not
 *
 * Convergence criterion: max_i |x_i - avg(x)| < tolerance
 */
int consensus_check_convergence(const double *values,
                                int N,
                                double tolerance);

/**
 * consensus_convergence_rate - Estimate algebraic connectivity from convergence
 * @value_history: Values at each step (num_steps x N, row-major)
 * @N: Number of agents
 * @num_steps: Number of time steps
 * @returns: Estimated lambda_2 (algebraic connectivity)
 *
 * Uses the asymptotic decay rate of ||x(t) - avg|| ~ exp(-lambda_2 * t).
 */
double consensus_convergence_rate(const double *value_history,
                                  int N,
                                  int num_steps);

#endif /* CONSENSUS_H */
