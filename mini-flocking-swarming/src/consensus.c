/**
 * mini-flocking-swarming: Consensus Protocols (L5 Algorithms)
 *
 * Distributed consensus algorithms: agents exchange information with
 * neighbors to agree on a common value. Consensus is the fundamental
 * coordination primitive underlying flocking, rendezvous, and formation.
 *
 * Knowledge Points:
 *   L2: Distributed agreement, convergence
 *   L4: Convergence theorems (Olfati-Saber, Jadbabaie)
 *   L5: Discrete/continuous consensus, max-consensus
 *   L6: Rendezvous canonical problem
 *
 * Core Theorem (Olfati-Saber & Murray 2004):
 *   If the interaction graph G is connected, the continuous-time
 *   protocol dx/dt = -L(G)*x achieves average consensus:
 *     lim_{t->inf} x_i(t) = (1/N) * sum_j x_j(0),  for all i.
 *   Convergence rate is bounded by lambda_2(L), the algebraic connectivity.
 *
 * Core Theorem (Jadbabaie, Lin, Morse 2003):
 *   Under switching topologies, consensus is achieved if the union
 *   graph over bounded time intervals remains connected.
 *
 * References:
 *   Olfati-Saber & Murray (2004) IEEE TAC 49:1520-1533
 *   Jadbabaie, Lin, Morse (2003) IEEE TAC 48:988-1001
 *   Ren & Beard (2005) IEEE TAC 50:655-661
 *   Tsitsiklis (1984) "Problems in decentralized decision making"
 */

#include "consensus.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ===== Discrete-Time Consensus (L5 Algorithms) ===== */

int consensus_discrete_average(double *values,
                               const double *adjacency,
                               int N,
                               const consensus_protocol_t *params,
                               int *iterations) {
    /* Discrete-time average consensus using Metropolis-Hastings weights.
     *
     * Update rule:
     *   x_i(k+1) = x_i(k) + eps * sum_{j != i} a_ij * (x_j(k) - x_i(k))
     *
     * Where a_ij are elements of the weighted adjacency matrix.
     * This is equivalent to:
     *   x(k+1) = (I - eps*L) * x(k)
     *
     * Convergence condition:
     *   0 < eps < 2 / max_degree(G)
     *
     * Theorem: If G is connected and eps satisfies the bound,
     *   x_i(k) -> (1/N)*sum_j x_j(0) exponentially fast.
     *   The convergence rate is bounded by:
     *     ||x(k) - x_avg|| <= ||x(0)|| * rho(I - eps*L - (1/N)11^T)^k
     */
    double *x_new, *x_old;
    int k, i, j;
    double max_diff;

    if (values == NULL || adjacency == NULL || params == NULL) return -1;
    if (N <= 1) { if (iterations) *iterations = 0; return 0; }

    x_new = (double *)malloc(N * sizeof(double));
    x_old = (double *)malloc(N * sizeof(double));
    if (x_new == NULL || x_old == NULL) {
        if (x_new) free(x_new);
        if (x_old) free(x_old);
        return -1;
    }

    /* Copy initial values */
    memcpy(x_old, values, N * sizeof(double));

    for (k = 0; k < params->max_iterations; k++) {
        /* One consensus iteration */
        for (i = 0; i < N; i++) {
            double sum_weighted_diff = 0.0;
            double row_sum = 0.0;

            for (j = 0; j < N; j++) {
                if (i == j) continue;
                double a_ij = adjacency[i * N + j];
                if (a_ij > 0.0) {
                    sum_weighted_diff += a_ij * (x_old[j] - x_old[i]);
                    row_sum += a_ij;
                }
            }

            /* Metropolis weights: scale by 1/(1 + max(deg_i, deg_j)) */
            if (row_sum > 0.0) {
                x_new[i] = x_old[i] + params->gain * sum_weighted_diff / row_sum;
            } else {
                x_new[i] = x_old[i];  /* Isolated vertex: no change */
            }
        }

        /* Check convergence */
        max_diff = 0.0;
        for (i = 0; i < N; i++) {
            double diff = fabs(x_new[i] - x_old[i]);
            if (diff > max_diff) max_diff = diff;
        }

        if (max_diff < params->tolerance) {
            if (iterations) *iterations = k + 1;
            memcpy(values, x_new, N * sizeof(double));
            free(x_new);
            free(x_old);
            return 0;
        }

        /* Swap buffers */
        memcpy(x_old, x_new, N * sizeof(double));
    }

    /* Max iterations reached */
    memcpy(values, x_old, N * sizeof(double));
    if (iterations) *iterations = params->max_iterations;

    free(x_new);
    free(x_old);

    /* Check if actually converged */
    return consensus_check_convergence(values, N, params->tolerance) ? 0 : -1;
}

int consensus_discrete_max(double *values,
                           const double *adjacency,
                           int N,
                           const consensus_protocol_t *params,
                           int *iterations,
                           int use_max) {
    /* Discrete-time max/min consensus.
     *
     * Max consensus: x_i(k+1) = max_{j in N_i} x_j(k)
     * Min consensus: x_i(k+1) = min_{j in N_i} x_j(k)
     *
     * Theorem: For a connected undirected graph with diameter D,
     *   max consensus converges in exactly D steps.
     *   The final value is max_i x_i(0) (or min_i x_i(0)).
     *
     * This is much faster than average consensus for graphs
     * with small diameter (e.g., complete graphs converge in 1 step).
     *
     * Application: Leader election, extreme value detection in sensor networks.
     */
    double *x_old, *x_new;
    int k, i, j;
    int converged;

    if (values == NULL || adjacency == NULL || params == NULL) return -1;
    if (N <= 1) { if (iterations) *iterations = 0; return 0; }

    x_old = (double *)malloc(N * sizeof(double));
    x_new = (double *)malloc(N * sizeof(double));
    if (x_old == NULL || x_new == NULL) {
        if (x_old) free(x_old);
        if (x_new) free(x_new);
        return -1;
    }

    memcpy(x_old, values, N * sizeof(double));

    for (k = 0; k < params->max_iterations; k++) {
        for (i = 0; i < N; i++) {
            x_new[i] = x_old[i];  /* Start with self */
            for (j = 0; j < N; j++) {
                if (adjacency[i * N + j] > 0.0) {
                    if (use_max) {
                        if (x_old[j] > x_new[i]) x_new[i] = x_old[j];
                    } else {
                        if (x_old[j] < x_new[i]) x_new[i] = x_old[j];
                    }
                }
            }
        }

        /* Check convergence: all values equal */
        converged = 1;
        for (i = 1; i < N; i++) {
            if (fabs(x_new[i] - x_new[0]) > params->tolerance) {
                converged = 0;
                break;
            }
        }

        if (converged) {
            if (iterations) *iterations = k + 1;
            memcpy(values, x_new, N * sizeof(double));
            free(x_old);
            free(x_new);
            return 0;
        }

        memcpy(x_old, x_new, N * sizeof(double));
    }

    memcpy(values, x_old, N * sizeof(double));
    if (iterations) *iterations = params->max_iterations;
    free(x_old);
    free(x_new);
    return -1;
}

/* ===== Continuous-Time Consensus (L5 Algorithms) ===== */

void consensus_continuous_euler(double *values,
                                const double *laplacian,
                                int N,
                                double dt,
                                int num_steps) {
    /* Simulate continuous-time consensus via Euler integration.
     *
     * ODE: dx/dt = -L * x
     *
     * Euler discretization:
     *   x(t + dt) = x(t) - dt * L * x(t)
     *
     * Stability condition: dt < 2 / lambda_max(L)
     *   where lambda_max(L) is the largest eigenvalue of L.
     *   For a graph, lambda_max(L) <= 2 * max_degree.
     *
     * Theorem (Olfati-Saber 2004):
     *   If G is connected, then x(t) converges exponentially to
     *   the average consensus value. The convergence rate is
     *   lambda_2(L), the algebraic connectivity (Fiedler eigenvalue).
     */
    double *x_dot;
    int step, i, j;

    if (values == NULL || laplacian == NULL) return;
    if (N <= 1 || dt <= 0.0 || num_steps <= 0) return;

    x_dot = (double *)malloc(N * sizeof(double));
    if (x_dot == NULL) return;

    for (step = 0; step < num_steps; step++) {
        /* Compute dx/dt = -L * x */
        for (i = 0; i < N; i++) {
            x_dot[i] = 0.0;
            for (j = 0; j < N; j++) {
                x_dot[i] -= laplacian[i * N + j] * values[j];
            }
        }

        /* Euler step */
        for (i = 0; i < N; i++) {
            values[i] += dt * x_dot[i];
        }
    }

    free(x_dot);
}

void consensus_position_rendezvous(swarm_state_t *swarm,
                                   const double *laplacian,
                                   double dt,
                                   int num_steps) {
    /* Position consensus for rendezvous.
     *
     * L6 Canonical Problem: Rendezvous
     *
     * The rendezvous problem: agents starting at arbitrary positions
     * must converge to a common meeting point using only local information.
     *
     * Control law: u_i = sum_j a_ij * (x_j - x_i)
     * Equivalent to: dx/dt = -L*x  (continuous consensus)
     *
     * Convergence: If the graph is connected, all agents converge
     * to the initial centroid (which is invariant).
     *
     * Application: Robot swarm meeting, satellite cluster formation.
     */
    double *x_coords, *y_coords;
    int i;

    if (swarm == NULL || laplacian == NULL) return;
    if (swarm->agents == NULL) return;

    int N = swarm->config.num_agents;
    if (N <= 1) return;

    x_coords = (double *)malloc(N * sizeof(double));
    y_coords = (double *)malloc(N * sizeof(double));
    if (x_coords == NULL || y_coords == NULL) {
        if (x_coords) free(x_coords);
        if (y_coords) free(y_coords);
        return;
    }

    /* Extract positions */
    for (i = 0; i < N; i++) {
        x_coords[i] = swarm->agents[i].pos.x;
        y_coords[i] = swarm->agents[i].pos.y;
    }

    /* Simulate continuous consensus */
    consensus_continuous_euler(x_coords, laplacian, N, dt, num_steps);
    consensus_continuous_euler(y_coords, laplacian, N, dt, num_steps);

    /* Write back positions */
    for (i = 0; i < N; i++) {
        swarm->agents[i].pos.x = x_coords[i];
        swarm->agents[i].pos.y = y_coords[i];
    }

    swarm->centroid = swarm_compute_centroid(swarm);

    free(x_coords);
    free(y_coords);
}

void consensus_velocity_matching(swarm_state_t *swarm,
                                 const double *laplacian,
                                 double dt,
                                 int num_steps) {
    /* Velocity consensus for flocking alignment.
     *
     * ODE: dv_i/dt = sum_j a_ij * (v_j - v_i) = -[L * v]_i
     *
     * This is the velocity alignment component of flocking:
     * without positional coupling, agents match velocities but
     * positions may diverge.
     *
     * Combined with attractive potential -> full flocking.
     *
     * Theorem: If the interaction graph is connected, all velocities
     *   converge to the average initial velocity.
     *   Kinetic energy decreases monotonically (Lyapunov function).
     */
    double *vx, *vy;
    int i;

    if (swarm == NULL || laplacian == NULL) return;
    if (swarm->agents == NULL) return;

    int N = swarm->config.num_agents;
    if (N <= 1) return;

    vx = (double *)malloc(N * sizeof(double));
    vy = (double *)malloc(N * sizeof(double));
    if (vx == NULL || vy == NULL) {
        if (vx) free(vx);
        if (vy) free(vy);
        return;
    }

    for (i = 0; i < N; i++) {
        vx[i] = swarm->agents[i].vel.x;
        vy[i] = swarm->agents[i].vel.y;
    }

    consensus_continuous_euler(vx, laplacian, N, dt, num_steps);
    consensus_continuous_euler(vy, laplacian, N, dt, num_steps);

    for (i = 0; i < N; i++) {
        swarm->agents[i].vel.x = vx[i];
        swarm->agents[i].vel.y = vy[i];
        swarm->agents[i].speed = vec2d_norm(swarm->agents[i].vel);
    }

    swarm->order_parameter = swarm_compute_order_parameter(swarm);

    free(vx);
    free(vy);
}

/* ===== Consensus Diagnostics (L4 Fundamental Laws) ===== */

int consensus_check_convergence(const double *values, int N, double tolerance) {
    /* Check if consensus has been reached.
     *
     * Consensus criterion:
     *   max_i |x_i - mean(x)| < tolerance
     *
     * Returns 1 if converged, 0 otherwise.
     */
    double mean = 0.0, max_dev = 0.0;
    int i;

    if (values == NULL || N <= 0) return 0;

    /* Compute mean */
    for (i = 0; i < N; i++) {
        mean += values[i];
    }
    mean /= N;

    /* Compute maximum deviation */
    for (i = 0; i < N; i++) {
        double dev = fabs(values[i] - mean);
        if (dev > max_dev) max_dev = dev;
    }

    return (max_dev < tolerance) ? 1 : 0;
}

double consensus_convergence_rate(const double *value_history,
                                  int N, int num_steps) {
    /* Estimate algebraic connectivity from convergence rate.
     *
     * The deviation from average decays as:
     *   ||delta(t)|| ~ ||delta(0)|| * exp(-lambda_2 * t)
     *
     * Therefore: lambda_2 ~ -(1/t) * log(||delta(t)|| / ||delta(0)||)
     *
     * This provides an empirical estimate of the Fiedler eigenvalue.
     */
    double *avg, *dev_norm;
    int step, i;
    double rate_estimate;

    if (value_history == NULL || N <= 1 || num_steps < 2) return 0.0;

    avg = (double *)malloc(num_steps * sizeof(double));
    dev_norm = (double *)malloc(num_steps * sizeof(double));
    if (avg == NULL || dev_norm == NULL) {
        if (avg) free(avg);
        if (dev_norm) free(dev_norm);
        return 0.0;
    }

    /* Compute mean and deviation norm at each step */
    for (step = 0; step < num_steps; step++) {
        double sum = 0.0, sum_sq_dev = 0.0;

        for (i = 0; i < N; i++) {
            sum += value_history[step * N + i];
        }
        avg[step] = sum / N;

        for (i = 0; i < N; i++) {
            double dev = value_history[step * N + i] - avg[step];
            sum_sq_dev += dev * dev;
        }
        dev_norm[step] = sqrt(sum_sq_dev);
    }

    /* Estimate rate from late-time behavior (skip transient) */
    int start = num_steps / 2;
    if (dev_norm[start] < 1e-12) {
        rate_estimate = 100.0;  /* Very fast convergence */
    } else if (dev_norm[num_steps - 1] < 1e-12) {
        rate_estimate = 10.0;
    } else {
        rate_estimate = -log(dev_norm[num_steps - 1] / dev_norm[start]) /
                        (num_steps - start);
    }

    free(avg);
    free(dev_norm);
    return rate_estimate;
}
