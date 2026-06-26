/**
 * mini-flocking-swarming: Cucker-Smale Model (L5 Algorithms, L4 Fundamental Laws)
 *
 * Implements the Cucker-Smale (2007) model of emergent flocking behavior.
 * This model is notable for providing rigorous mathematical conditions
 * under which unconditional flocking occurs.
 *
 * Knowledge Points:
 *   L4: Cucker-Smale convergence theorem (conditional vs unconditional flocking)
 *   L5: Cucker-Smale algorithm with communication weights
 *   L8: Time-delayed Cucker-Smale (advanced)
 *
 * Cucker-Smale dynamics:
 *   dv_i/dt = (K/N) * sum_{j} psi(||x_j - x_i||) * (v_j - v_i)
 *   dx_i/dt = v_i
 *
 * Communication weight:
 *   psi(r) = K / (sigma^2 + r^2)^beta
 *
 * Key Theorem (Cucker & Smale 2007):
 *   - If beta < 1/2: Unconditional flocking.
 *     For ANY initial positions and velocities, all agents converge
 *     to a common velocity as t -> infinity.
 *   - If beta >= 1/2: Conditional flocking.
 *     Flocking occurs only if initial positions and velocities satisfy
 *     certain closeness conditions.
 *
 * The parameter beta controls the "communication range":
 *   - Small beta: long-range communication, agents influence each other
 *     even when far apart -> global coupling -> unconditional convergence.
 *   - Large beta: short-range communication, distant agents decouple,
 *     clusters may form with different velocities.
 *
 * References:
 *   Cucker & Smale (2007) "Emergent behavior in flocks" IEEE TAC 52:852-862
 *   Cucker & Smale (2007) "On the mathematics of emergence" JJM 27:3-50
 *   Ha & Liu (2009) "A simple proof of Cucker-Smale flocking" CMS 7:297-325
 */

#include "flocking.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ===== Cucker-Smale Communication Weight (L4 Fundamental Laws) ===== */

double cucker_smale_communication_weight(double distance_sq,
                                         const cucker_smale_params_t *params) {
    /* Compute the communication weight function psi.
     *
     * psi(r^2) = K / (sigma^2 + r^2)^beta
     *
     * Properties:
     *   - Monotonically decreasing: farther agents have less influence
     *   - psi(0) = K / sigma^(2*beta) (maximum at zero distance)
     *   - psi -> 0 as r -> infinity (asymptotic decay like 1/r^(2*beta))
     *
     * The parameter sigma prevents singularity at r = 0 and controls
     * the "near-field" coupling strength.
     *
     * The exponent beta is the critical parameter:
     *   beta = 0: uniform coupling (all pairs equally weighted)
     *   beta > 0: distance-dependent coupling
     *   beta -> infinity: nearest-neighbor coupling only
     */
    if (params == NULL) return 0.0;

    double denominator = params->sigma * params->sigma + distance_sq;
    double weight = params->K / pow(denominator, params->beta);
    return weight;
}

/* ===== Cucker-Smale Flocking Step (L5 Algorithms) ===== */

void cucker_smale_update_step(swarm_state_t *swarm,
                              const cucker_smale_params_t *params) {
    /* Single time step of Cucker-Smale flocking.
     *
     * Algorithm:
     *   For each agent i:
     *     1. Compute acceleration from velocity consensus with weights:
     *        a_i = (K/N) * sum_j psi(||x_j - x_i||) * (v_j - v_i)
     *     2. Update velocity: v_i += a_i * dt
     *     3. Update position: x_i += v_i * dt
     *
     * The coupling term (v_j - v_i) aligns velocities: if agent j is
     * faster than i, i accelerates toward j's direction.
     *
     * The weight psi ensures that closer agents influence each other
     * more strongly than distant ones.
     *
     * Complexity: O(N^2) per step (all-pairs interaction)
     *
     * Note: The factor 1/N is the "mean-field" normalization.
     *   This ensures the dynamics are well-defined in the N -> infinity limit.
     */
    vec2d_t *accelerations;
    int i, j;
    double inv_N;

    if (swarm == NULL || params == NULL || swarm->agents == NULL) return;
    if (swarm->config.num_agents <= 1) return;

    int N = swarm->config.num_agents;
    inv_N = 1.0 / N;

    accelerations = (vec2d_t *)malloc(N * sizeof(vec2d_t));
    if (accelerations == NULL) return;

    /* Compute accelerations for all agents */
    for (i = 0; i < N; i++) {
        vec2d_t a_i = vec2d_init(0.0, 0.0);

        for (j = 0; j < N; j++) {
            if (i == j) continue;

            double d_sq = vec2d_distance_sq(swarm->agents[i].pos,
                                            swarm->agents[j].pos);
            double psi = cucker_smale_communication_weight(d_sq, params);

            /* Velocity difference scaled by communication weight */
            vec2d_t v_diff = vec2d_sub(swarm->agents[j].vel,
                                       swarm->agents[i].vel);
            a_i = vec2d_add(a_i, vec2d_scale(v_diff, psi));
        }

        accelerations[i] = vec2d_scale(a_i, inv_N);
    }

    /* Apply accelerations and update positions */
    for (i = 0; i < N; i++) {
        /* Clamp acceleration */
        accelerations[i] = vec2d_clamp_norm(accelerations[i],
            swarm->config.max_acceleration);

        /* Velocity update */
        swarm->agents[i].vel = vec2d_add(swarm->agents[i].vel,
            vec2d_scale(accelerations[i], params->time_step));

        /* Clamp speed */
        swarm->agents[i].vel = vec2d_clamp_norm(swarm->agents[i].vel,
            swarm->config.max_speed);
        swarm->agents[i].speed = vec2d_norm(swarm->agents[i].vel);

        /* Position update */
        swarm->agents[i].pos = vec2d_add(swarm->agents[i].pos,
            vec2d_scale(swarm->agents[i].vel, params->time_step));
    }

    swarm_apply_boundary(swarm);
    swarm->order_parameter = swarm_compute_order_parameter(swarm);
    swarm->centroid = swarm_compute_centroid(swarm);
    swarm->step++;
    swarm->time += params->time_step;

    free(accelerations);
}

void cucker_smale_simulate(swarm_state_t *swarm,
                           const cucker_smale_params_t *params,
                           int num_steps,
                           double *velocity_dispersion) {
    /* Run Cucker-Smale simulation, tracking velocity dispersion.
     *
     * Velocity dispersion:
     *   D(t) = max_{i,j} ||v_i(t) - v_j(t)||
     *
     * This is the natural convergence measure for the Cucker-Smale model.
     *
     * Flocking condition (theoretical):
     *   D(t) <= D(0) * exp(-lambda * t)   for unconditional case (beta < 1/2)
     *   where lambda > 0 is the convergence rate.
     *
     * For conditional flocking (beta >= 1/2):
     *   Flocking occurs iff initial D(0) is sufficiently small relative
     *   to a quantity depending on initial positions.
     */
    int step;

    if (swarm == NULL || params == NULL) return;

    for (step = 0; step < num_steps; step++) {
        cucker_smale_update_step(swarm, params);

        if (velocity_dispersion != NULL) {
            /* Compute maximum pairwise velocity difference */
            int i, j, N = swarm->config.num_agents;
            double max_disp = 0.0;

            for (i = 0; i < N; i++) {
                for (j = i + 1; j < N; j++) {
                    double d = vec2d_distance(swarm->agents[i].vel,
                                              swarm->agents[j].vel);
                    if (d > max_disp) max_disp = d;
                }
            }
            velocity_dispersion[step] = max_disp;
        }
    }
}
