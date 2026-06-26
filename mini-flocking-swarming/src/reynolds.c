/**
 * mini-flocking-swarming: Reynolds Flocking (L5 Algorithms, L6 Canonical Problem)
 *
 * Implements Reynolds (1987) boids model: separation, alignment, cohesion.
 * This is the foundational algorithm for behavioral animation of flocks.
 *
 * Knowledge Points:
 *   L2: Emergent behavior from simple local rules
 *   L5: Reynolds three-rule algorithm
 *   L6: Reynolds flocking canonical problem
 *   L8: Advanced steering behaviors (boundary avoidance, obstacle avoidance)
 *
 * Reynolds' three rules (1987, SIGGRAPH):
 *   1. Separation: steer to avoid crowding local flockmates
 *   2. Alignment: steer towards the average heading of local flockmates
 *   3. Cohesion: steer to move toward the average position of local flockmates
 *
 * Key insight: each rule is a simple steering force. The emergent flocking
 * behavior arises from the combination, even though no agent has global knowledge.
 *
 * References:
 *   Reynolds (1987) "Flocks, herds, and schools" SIGGRAPH 21(4):25-34
 *   Reynolds (1999) "Steering behaviors for autonomous characters" GDC
 */

#include "flocking.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ===== Reynolds Steering Forces (L5 Algorithms) ===== */

vec2d_t reynolds_separation(const agent_state_t *agent,
                            const agent_neighborhood_t *neighborhood,
                            const reynolds_params_t *params) {
    /* Separation: steer away from nearby flockmates.
     *
     * For each neighbor j within separation_range:
     *   diff = x_i - x_j
     *   F_sep += diff / |diff|^2   (inverse-square repulsion)
     *
     * This creates a strong short-range repulsion to prevent collisions.
     * The 1/r^2 weighting ensures that only very close neighbors matter.
     *
     * Edge cases:
     *   - No neighbors: returns zero vector
     *   - Neighbor at exact same position: skips (division by zero)
     */
    vec2d_t force = vec2d_init(0.0, 0.0);
    double sep_range_sq = params->separation_range * params->separation_range;
    int i, valid_count = 0;

    if (agent == NULL || neighborhood == NULL || params == NULL) {
        return force;
    }

    for (i = 0; i < neighborhood->num_neighbors; i++) {
        vec2d_t diff = vec2d_sub(agent->pos, neighborhood->positions[i]);
        double d_sq = vec2d_norm_sq(diff);

        /* Only consider neighbors within separation range */
        if (d_sq < sep_range_sq && d_sq > 1e-12) {
            /* Weight by inverse distance squared */
            double weight = 1.0 / d_sq;
            force = vec2d_add(force, vec2d_scale(diff, weight));
            valid_count++;
        }
    }

    /* Normalize and scale by separation weight */
    if (valid_count > 0) {
        force = vec2d_normalize(force);
        force = vec2d_scale(force, params->max_force);
    }

    return vec2d_scale(force, params->separation_weight);
}

vec2d_t reynolds_alignment(const agent_state_t *agent,
                           const agent_neighborhood_t *neighborhood,
                           const reynolds_params_t *params) {
    /* Alignment: steer towards average heading of local flockmates.
     *
     * F_align = (average neighbor velocity) - v_i
     *
     * If no neighbors within alignment_range, aligns with own current velocity
     * (maintains current direction).
     *
     * The alignment force implements a form of local velocity consensus.
     */
    vec2d_t avg_velocity = vec2d_init(0.0, 0.0);
    vec2d_t force;
    double align_range_sq = params->alignment_range * params->alignment_range;
    int i, valid_count = 0;

    if (agent == NULL || neighborhood == NULL || params == NULL) {
        return vec2d_init(0.0, 0.0);
    }

    for (i = 0; i < neighborhood->num_neighbors; i++) {
        double d_sq = vec2d_distance_sq(agent->pos, neighborhood->positions[i]);
        if (d_sq <= align_range_sq) {
            avg_velocity = vec2d_add(avg_velocity, neighborhood->velocities[i]);
            valid_count++;
        }
    }

    if (valid_count > 0) {
        avg_velocity = vec2d_scale(avg_velocity, 1.0 / valid_count);
    } else {
        /* No aligned neighbors: maintain current direction */
        avg_velocity = agent->vel;
    }

    /* Steering = desired velocity - current velocity */
    force = vec2d_sub(avg_velocity, agent->vel);

    /* Clamp and scale */
    force = vec2d_clamp_norm(force, params->max_force);
    return vec2d_scale(force, params->alignment_weight);
}

vec2d_t reynolds_cohesion(const agent_state_t *agent,
                          const agent_neighborhood_t *neighborhood,
                          const reynolds_params_t *params) {
    /* Cohesion: steer towards the average position of local flockmates.
     *
     * F_coh = (center_of_mass of neighbors) - x_i
     *
     * This creates an attractive force toward the group center,
     * preventing the flock from dispersing.
     *
     * Only neighbors within cohesion_range are considered.
     */
    vec2d_t center = vec2d_init(0.0, 0.0);
    vec2d_t force;
    double coh_range_sq = params->cohesion_range * params->cohesion_range;
    int i, valid_count = 0;

    if (agent == NULL || neighborhood == NULL || params == NULL) {
        return vec2d_init(0.0, 0.0);
    }

    for (i = 0; i < neighborhood->num_neighbors; i++) {
        double d_sq = vec2d_distance_sq(agent->pos, neighborhood->positions[i]);
        if (d_sq <= coh_range_sq) {
            center = vec2d_add(center, neighborhood->positions[i]);
            valid_count++;
        }
    }

    if (valid_count > 0) {
        center = vec2d_scale(center, 1.0 / valid_count);
        force = vec2d_sub(center, agent->pos);

        /* Clamp and scale */
        force = vec2d_clamp_norm(force, params->max_force);
        return vec2d_scale(force, params->cohesion_weight);
    }

    return vec2d_init(0.0, 0.0);
}

/* ===== Combined Reynolds Flocking (L5 Algorithms) ===== */

void reynolds_flocking_step(swarm_state_t *swarm, const reynolds_params_t *params) {
    /* Single step of Reynolds flocking for all agents.
     *
     * Algorithm:
     *   For each agent i:
     *     1. Detect neighbors within max(sensing ranges)
     *     2. Compute separation force F_sep
     *     3. Compute alignment force F_align
     *     4. Compute cohesion force F_coh
     *     5. Combined steering = w_sep*F_sep + w_align*F_align + w_coh*F_coh
     *     6. Update velocity: v += steering * dt
     *     7. Clamp velocity magnitude to max_speed
     *     8. Update position: x += v * dt
     *
     * Complexity: O(N^2) per step (N = swarm size)
     *   Each agent checks distances to all other agents for neighbor detection.
     *
     * Space complexity: O(N) (one neighborhood buffer reused per agent)
     */
    int i;
    agent_neighborhood_t neighborhood;
    double max_range;
    vec2d_t *steering_forces;

    if (swarm == NULL || params == NULL || swarm->agents == NULL) return;

    /* Compute max range for neighbor detection */
    max_range = params->separation_range;
    if (params->alignment_range > max_range) max_range = params->alignment_range;
    if (params->cohesion_range > max_range) max_range = params->cohesion_range;

    /* Allocate steering force array */
    steering_forces = (vec2d_t *)malloc(swarm->config.num_agents * sizeof(vec2d_t));
    if (steering_forces == NULL) return;

    /* Compute steering forces for all agents (parallelizable step) */
    for (i = 0; i < swarm->config.num_agents; i++) {
        /* Set temporary sensing radius for neighbor detection */
        double orig_radius = swarm->agents[i].sensing_radius;
        swarm->agents[i].sensing_radius = max_range;

        agent_detect_neighbors(&swarm->agents[i], swarm, &neighborhood);

        /* Compute three steering forces */
        vec2d_t f_sep = reynolds_separation(&swarm->agents[i], &neighborhood, params);
        vec2d_t f_align = reynolds_alignment(&swarm->agents[i], &neighborhood, params);
        vec2d_t f_coh = reynolds_cohesion(&swarm->agents[i], &neighborhood, params);

        /* Combine forces (weighted sum) */
        vec2d_t total_force = vec2d_add(vec2d_add(f_sep, f_align), f_coh);

        /* Clamp total steering force */
        steering_forces[i] = vec2d_clamp_norm(total_force, params->max_force);

        /* Restore sensing radius */
        swarm->agents[i].sensing_radius = orig_radius;
    }

    /* Apply steering forces (integration step) */
    for (i = 0; i < swarm->config.num_agents; i++) {
        swarm->agents[i].vel = vec2d_add(swarm->agents[i].vel,
            vec2d_scale(steering_forces[i], swarm->config.time_step));

        /* Clamp velocity magnitude */
        swarm->agents[i].vel = vec2d_clamp_norm(swarm->agents[i].vel,
            swarm->config.max_speed);

        /* Update position */
        swarm->agents[i].pos = vec2d_add(swarm->agents[i].pos,
            vec2d_scale(swarm->agents[i].vel, swarm->config.time_step));

        /* Update speed and heading */
        swarm->agents[i].speed = vec2d_norm(swarm->agents[i].vel);
        if (swarm->agents[i].speed > 1e-12) {
            swarm->agents[i].heading = atan2(swarm->agents[i].vel.y,
                                             swarm->agents[i].vel.x);
        }
    }

    /* Apply boundary conditions */
    swarm_apply_boundary(swarm);

    /* Update swarm statistics */
    swarm->order_parameter = swarm_compute_order_parameter(swarm);
    swarm->centroid = swarm_compute_centroid(swarm);
    swarm->step++;
    swarm->time += swarm->config.time_step;

    free(steering_forces);
}

void reynolds_flocking_simulate(swarm_state_t *swarm,
                                const reynolds_params_t *params,
                                int num_steps,
                                void (*callback)(const swarm_state_t*, int step, void*),
                                void *callback_data) {
    /* Run full Reynolds flocking simulation.
     *
     * Iterates reynolds_flocking_step for num_steps iterations.
     * An optional callback is called after each step for monitoring/logging.
     *
     * Typical usage:
     *   - Callback records positions for visualization
     *   - Callback tracks order parameter for convergence analysis
     *   - Callback checks for flock fragmentation
     */
    int step;

    if (swarm == NULL || params == NULL) return;

    for (step = 0; step < num_steps; step++) {
        reynolds_flocking_step(swarm, params);

        if (callback != NULL) {
            callback(swarm, step, callback_data);
        }
    }
}
