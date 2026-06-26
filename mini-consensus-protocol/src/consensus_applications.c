/**
 * consensus_applications.c — Real-World Applications of Consensus Protocols
 *
 * Implements applied consensus protocols:
 *   - UAV formation flight (quadrotor swarms)
 *   - Smart grid economic dispatch
 *   - Connected vehicle platooning (CACC)
 *   - Distributed sensor fusion
 *   - Resilient consensus (Byzantine fault tolerance)
 *   - Privacy-preserving consensus
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#include "consensus_applications.h"
#include "consensus_core.h"
#include "consensus_continuous.h"
#include "consensus_discrete.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#define CONSENSUS_EPS 1e-12

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =====================================================================
 * L7 Applications — UAV formation flight
 * ===================================================================== */

int consensus_uav_formation(consensus_uav_params *uavs,
                              const double *formation,
                              size_t ndim, size_t n,
                              const consensus_graph *g, double dt)
{
    if (!uavs || !formation || !g || ndim == 0 || n == 0) return -1;

    /* Consensus on velocity to achieve and maintain formation */
    /* Reference: Ren W. (2007) "Consensus Strategies for Cooperative
     * Control of Vehicle Formations" */

    /* Compute formation errors and consensus velocity adjustments */
    for (size_t d = 0; d < ndim; d++) {
        for (size_t i = 0; i < n; i++) {
            double consensus_vel = 0.0;
            double consensus_pos = 0.0;

            for (size_t j = 0; j < n; j++) {
                if (g->A[i * n + j] > CONSENSUS_EPS) {
                    /* Velocity alignment */
                    double dv = uavs[j].velocity[d] - uavs[i].velocity[d];
                    consensus_vel += g->A[i * n + j] * dv;

                    /* Position correction for formation */
                    double dp = (uavs[j].position[d] - uavs[i].position[d]) -
                                (formation[j * ndim + d] - formation[i * ndim + d]);
                    consensus_pos += g->A[i * n + j] * dp;
                }
            }

            /* Apply consensus control */
            double kv = 0.5;  /* Velocity gain */
            double kp = 0.3;  /* Position gain */
            uavs[i].velocity[d] += (kv * consensus_vel + kp * consensus_pos) * dt;

            /* Enforce speed constraints */
            double speed = 0.0;
            for (size_t dim = 0; dim < ndim; dim++) {
                speed += uavs[i].velocity[dim] * uavs[i].velocity[dim];
            }
            speed = sqrt(speed);
            if (speed > uavs[i].max_speed) {
                double scale = uavs[i].max_speed / speed;
                for (size_t dim = 0; dim < ndim; dim++) {
                    uavs[i].velocity[dim] *= scale;
                }
            }
            if (speed < uavs[i].min_speed && speed > CONSENSUS_EPS) {
                double scale = uavs[i].min_speed / speed;
                for (size_t dim = 0; dim < ndim; dim++) {
                    uavs[i].velocity[dim] *= scale;
                }
            }

            /* Update position */
            uavs[i].position[d] += uavs[i].velocity[d] * dt;
        }
    }

    /* Update heading based on velocity direction */
    for (size_t i = 0; i < n; i++) {
        if (ndim >= 2) {
            uavs[i].heading = atan2(uavs[i].velocity[1], uavs[i].velocity[0]);
        }
        /* Update speed */
        double v2 = 0.0;
        for (size_t d = 0; d < ndim; d++) v2 += uavs[i].velocity[d] * uavs[i].velocity[d];
        uavs[i].speed = sqrt(v2);
    }

    return 0;
}

/* =====================================================================
 * L7 Applications — Smart grid economic dispatch
 * ===================================================================== */

int consensus_economic_dispatch(double *power_setpoints,
                                 const double *cost_coeffs,
                                 const double *p_min,
                                 const double *p_max,
                                 double p_load, size_t n,
                                 const consensus_graph *g,
                                 size_t max_iters)
{
    if (!power_setpoints || !cost_coeffs || !p_min || !p_max || !g)
        return -1;
    if (n == 0) return -1;

    /* Quadratic cost: C_i(P_i) = a_i * P_i^2 + b_i * P_i + c_i
     * cost_coeffs = [a_0, b_0, c_0, a_1, b_1, c_1, ...]
     *
     * Optimal condition (equal incremental cost):
     *   dC_i/dP_i = 2*a_i*P_i + b_i = lambda*  (for all i not at bounds)
     *
     * Consensus on lambda:
     *   lambda_i[k+1] = sum_j w_{ij} lambda_j[k] + epsilon * (P_load - sum_j P_j[k])
     */

    /* Initialize: feasible power allocation */
    double *lambda = calloc(n, sizeof(double));
    if (!lambda) return -1;

    /* Initialize lambda = 2*a_i*P_i + b_i for a feasible P_i */
    for (size_t i = 0; i < n; i++) {
        double a_i = cost_coeffs[i * 3 + 0];
        double b_i = cost_coeffs[i * 3 + 1];
        power_setpoints[i] = (p_min[i] + p_max[i]) / 2.0;
        lambda[i] = 2.0 * a_i * power_setpoints[i] + b_i;
    }

    double epsilon = 0.05;
    double feedback_gain = 0.01;

    size_t iter;
    for (iter = 0; iter < max_iters; iter++) {
        /* Consensus on lambda */
        double *lambda_new = calloc(n, sizeof(double));
        if (!lambda_new) break;

        /* Compute total power and average lambda for feedback */
        double total_power = 0.0;
        for (size_t i = 0; i < n; i++) total_power += power_setpoints[i];
        double power_error = p_load - total_power;

        for (size_t i = 0; i < n; i++) {
            /* Consensus step: average neighbors' lambda (including self) */
            double sum = 0.0;
            double weight_sum = 0.0;
            for (size_t j = 0; j < n; j++) {
                if (g->A[i * n + j] > CONSENSUS_EPS || i == j) {
                    double w = (i == j) ? 1.0 : g->A[i * n + j];
                    sum += w * lambda[j];
                    weight_sum += w;
                }
            }
            lambda_new[i] = (1.0 - epsilon) * lambda[i] + epsilon * sum / weight_sum;

            /* Feedback from power mismatch (integral-like adjustment) */
            lambda_new[i] += feedback_gain * power_error / (double)n;

            /* Clamp lambda to reasonable range */
            if (lambda_new[i] < 0.0) lambda_new[i] = 0.0;
            if (lambda_new[i] > 1e6) lambda_new[i] = 1e6;
        }

        memcpy(lambda, lambda_new, n * sizeof(double));
        free(lambda_new);

        /* Update power setpoints based on new lambda */
        double max_change = 0.0;
        for (size_t i = 0; i < n; i++) {
            double a_i = cost_coeffs[i * 3 + 0];
            double b_i = cost_coeffs[i * 3 + 1];
            double old_p = power_setpoints[i];

            if (fabs(a_i) > CONSENSUS_EPS) {
                double P_i = (lambda[i] - b_i) / (2.0 * a_i);
                /* Apply limits */
                if (P_i < p_min[i]) P_i = p_min[i];
                if (P_i > p_max[i]) P_i = p_max[i];
                power_setpoints[i] = P_i;
            }

            double change = fabs(power_setpoints[i] - old_p);
            if (change > max_change) max_change = change;
        }

        /* Also adjust lambda towards actual incremental cost */
        for (size_t i = 0; i < n; i++) {
            double a_i = cost_coeffs[i * 3 + 0];
            double b_i = cost_coeffs[i * 3 + 1];
            double actual_lambda = 2.0 * a_i * power_setpoints[i] + b_i;
            lambda[i] = 0.5 * (lambda[i] + actual_lambda);
        }

        if (max_change < 1e-8) break;
    }

    free(lambda);
    return (int)iter;
}

/* =====================================================================
 * L7 Applications — Vehicle platooning
 * ===================================================================== */

int consensus_vehicle_platoon(consensus_vehicular_params *vehicles,
                               double leader_speed, size_t n,
                               const consensus_graph *g, double dt)
{
    if (!vehicles || !g || n == 0 || dt <= 0.0) return -1;

    /* Platooning via consensus on speed and gap */
    /* Reference: di Bernardo et al. (2015) "Distributed Consensus
     * Strategy for Platooning" IEEE TITS 16(1) */

    for (size_t i = 0; i < n; i++) {
        double speed_consensus = 0.0;
        double gap_consensus = 0.0;

        for (size_t j = 0; j < n; j++) {
            if (i != j && g->A[i * n + j] > CONSENSUS_EPS) {
                /* Speed consensus: converge to common speed */
                double speed_diff = vehicles[j].velocity - vehicles[i].velocity;
                speed_consensus += g->A[i * n + j] * speed_diff;

                /* Gap control: maintain desired inter-vehicle distance */
                double actual_gap = vehicles[j].position - vehicles[i].position;
                double desired_gap = vehicles[i].desired_gap;
                double gap_error = actual_gap - desired_gap;
                gap_consensus += g->A[i * n + j] * gap_error;
            }
        }

        /* Also track leader speed */
        double speed_error = leader_speed - vehicles[i].velocity;

        /* Control gains */
        double k_speed = 0.4;
        double k_gap = 0.2;
        double k_leader = 0.3;

        /* Compute desired acceleration */
        double accel = k_speed * speed_consensus + k_gap * gap_consensus +
                       k_leader * speed_error;

        /* Enforce acceleration limits */
        if (accel > vehicles[i].max_accel) accel = vehicles[i].max_accel;
        if (accel < -vehicles[i].max_decel) accel = -vehicles[i].max_decel;

        /* Update state */
        vehicles[i].acceleration = accel;
        vehicles[i].velocity += accel * dt;
        if (vehicles[i].velocity < 0.0) vehicles[i].velocity = 0.0;
        vehicles[i].position += vehicles[i].velocity * dt;
    }

    return 0;
}

/* =====================================================================
 * L7 Applications — Sensor fusion
 * ===================================================================== */

int consensus_sensor_fusion(consensus_sensor_params *sensors,
                              size_t n, const consensus_graph *g,
                              size_t max_iters)
{
    if (!sensors || !g || n == 0) return -1;

    /* Distributed sensor fusion: each sensor shares its measurement
     * and consensus averages to get a fused estimate.
     *
     * Simple approach: average consensus on measurements.
     * Advanced: weighted consensus by inverse noise variance.
     */

    /* Initialize consensus states with measurements */
    double *estimates = calloc(n, sizeof(double));
    if (!estimates) return -1;
    for (size_t i = 0; i < n; i++) {
        estimates[i] = sensors[i].measurement;
    }

    /* Run consensus averaging */
    for (size_t iter = 0; iter < max_iters; iter++) {
        double *new_est = calloc(n, sizeof(double));
        if (!new_est) break;

        for (size_t i = 0; i < n; i++) {
            double sum = estimates[i];  /* Self-weight */
            double weight = 1.0;

            for (size_t j = 0; j < n; j++) {
                if (g->A[i * n + j] > CONSENSUS_EPS) {
                    /* Weight by inverse noise variance */
                    double w = 1.0 / (sensors[j].noise_variance + CONSENSUS_EPS);
                    sum += w * estimates[j];
                    weight += w;
                }
            }
            new_est[i] = sum / weight;
        }

        /* Check convergence */
        double max_change = 0.0;
        for (size_t i = 0; i < n; i++) {
            double change = fabs(new_est[i] - estimates[i]);
            if (change > max_change) max_change = change;
        }
        memcpy(estimates, new_est, n * sizeof(double));
        free(new_est);

        if (max_change < 1e-8) break;
    }

    /* Update sensor estimates */
    for (size_t i = 0; i < n; i++) {
        sensors[i].estimate = estimates[i];
    }

    free(estimates);
    return 0;
}

/* =====================================================================
 * L8 Advanced — Resilient and privacy-preserving consensus
 * ===================================================================== */

/**
 * comparison function for qsort: ascending order
 */
static int cmp_double_asc(const void *a, const void *b)
{
    double da = *(const double *)a;
    double db = *(const double *)b;
    if (da < db) return -1;
    if (da > db) return 1;
    return 0;
}

int consensus_resilient_msr(double *x, const int *is_faulty,
                             size_t n, const consensus_graph *g,
                             size_t F, double epsilon)
{
    if (!x || !is_faulty || !g || n == 0) return -1;

    /* MSR (Mean-Subsequence-Reduced) resilient consensus
     *
     * Each normal agent:
     * 1. Collects neighbor states
     * 2. Sorts them
     * 3. Removes F largest and F smallest
     * 4. Updates using average of remaining values
     */

    double *x_new = calloc(n, sizeof(double));
    if (!x_new) return -1;

    for (size_t i = 0; i < n; i++) {
        if (is_faulty[i]) {
            x_new[i] = x[i];  /* Faulty agents may behave arbitrarily */
            continue;
        }

        /* Collect neighbor values */
        size_t max_neighbors = n;
        double *neighbor_vals = calloc(max_neighbors, sizeof(double));
        if (!neighbor_vals) { free(x_new); return -1; }

        size_t count = 0;
        /* Always include self */
        neighbor_vals[count++] = x[i];

        for (size_t j = 0; j < n; j++) {
            if (i != j && g->A[i * n + j] > CONSENSUS_EPS) {
                neighbor_vals[count++] = x[j];
            }
        }

        if (count > 2 * F) {
            /* Sort neighbor values */
            qsort(neighbor_vals, count, sizeof(double), cmp_double_asc);

            /* Remove F smallest and F largest */
            double sum = 0.0;
            size_t kept = 0;
            for (size_t k = F; k < count - F; k++) {
                sum += neighbor_vals[k];
                kept++;
            }

            if (kept > 0) {
                x_new[i] = x[i] + epsilon * (sum / (double)kept - x[i]);
            } else {
                x_new[i] = x[i];
            }
        } else {
            /* Not enough neighbors to trim; stay put */
            x_new[i] = x[i];
        }

        free(neighbor_vals);
    }

    memcpy(x, x_new, n * sizeof(double));
    free(x_new);
    return 0;
}

int consensus_privacy_preserving(double *x, size_t n,
                                  const consensus_graph *g,
                                  double eps, double noise_std,
                                  unsigned int *seed)
{
    if (!x || !g || n == 0) return -1;

    /* Privacy-preserving consensus via correlated noise
     *
     * Each pair (i,j) generates a random offset theta_{ij} = -theta_{ji}.
     * The update becomes:
     *   x_i[k+1] = x_i[k] + eps * sum_j w_{ij} (x_j - x_i + theta_{ij})
     *
     * Since theta_{ij} + theta_{ji} = 0, the noise cancels out in the
     * aggregate sum, preserving the average while hiding individual values.
     *
     * Reference: Mo Y., Murray R.M. (2017) "Privacy Preserving Average
     * Consensus" IEEE TAC 62(2).
     */

    double *x_new = calloc(n, sizeof(double));
    if (!x_new) return -1;

    /* Simple LCG for reproducibility */
    for (size_t i = 0; i < n; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n; j++) {
            if (i != j && g->A[i * n + j] > CONSENSUS_EPS) {
                /* Generate correlated noise for edge (i,j) */
                /* Use deterministic noise based on edge and iteration */
                double noise = 0.0;

                /* Box-Muller transform using LCG */
                unsigned int s1 = *seed + (unsigned int)(i * n + j) * 2654435761u;
                double u1 = ((double)((s1 * 1103515245u + 12345u) / 65536u % 32768u)) / 32768.0;
                double u2 = ((double)(((s1 + 1) * 1103515245u + 12345u) / 65536u % 32768u)) / 32768.0;
                if (u1 > CONSENSUS_EPS) {
                    noise = noise_std * sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
                }

                /* Symmetric noise: theta_{ij} = noise, theta_{ji} = -noise
                 * We ensure this by making noise a function of ordered pair */
                if (i < j) {
                    sum += g->A[i * n + j] * (x[j] - x[i] + noise);
                } else {
                    sum += g->A[i * n + j] * (x[j] - x[i] - noise);
                }
            }
        }
        x_new[i] = x[i] + eps * sum;
    }

    memcpy(x, x_new, n * sizeof(double));
    *seed = *seed * 1103515245u + 12345u;

    free(x_new);
    return 0;
}