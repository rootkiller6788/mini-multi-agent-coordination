/**
 * mini-flocking-swarming: Potential Functions (L3 Math Structures, L5 Algorithms)
 *
 * Artificial potential field methods for multi-agent coordination.
 * Potential functions encode desired collective behavior through
 * energy landscapes; control forces are negative gradients.
 *
 * Knowledge Points:
 *   L3: Pairwise potential functions (Lennard-Jones, Morse, polynomial)
 *   L4: Lyapunov stability via collective potential
 *   L5: Gradient-based flocking control
 *   L7: Obstacle avoidance (UAV), adaptive repulsion (autonomous vehicles)
 *   L8: Navigation functions (non-gradient basins)
 *
 * Key insight (Tanner et al. 2007):
 *   A collective potential V(x) that is:
 *     (a) coercive (V -> infinity as ||x|| -> infinity or agents collide)
 *     (b) smooth (C1 or C2)
 *     (c) has minimum at desired formation
 *   provides Lyapunov stability for the multi-agent system under
 *   gradient control u_i = -grad_{x_i} V(x).
 *
 * References:
 *   Tanner, Jadbabaie, Pappas (2007) IEEE TAC 52:863-868
 *   Olfati-Saber (2006) IEEE TAC 51:401-420
 *   Khatib (1986) Int. J. Robotics Research 5:90-98
 */

#include "potential.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>

/* ===== Pairwise Potential Functions (L3 Math Structures) ===== */

double potential_lennard_jones(double r, const collective_potential_t *params) {
    /* Lennard-Jones 12-6 potential.
     *
     * V(r) = epsilon * ((d_eq/r)^12 - 2*(d_eq/r)^6)
     *
     * Properties:
     *   - V(d_eq) = -epsilon (global minimum at equilibrium distance)
     *   - V(r) -> +inf as r -> 0 (hard-core repulsion)
     *   - V(r) -> 0 from below as r -> inf
     *   - Force F = -dV/dr = 12*epsilon/r * ((d_eq/r)^12 - (d_eq/r)^6)
     *
     * The 12-6 exponents are standard from molecular dynamics.
     * The factor 2 in the attractive term ensures the minimum is at d_eq.
     *
     * For flocking: d_eq = desired inter-agent spacing.
     *   Agents closer than d_eq repel (collision avoidance)
     *   Agents farther than d_eq attract (flock cohesion)
     */
    if (r < 1e-12) return 1e10;  /* Avoid division by zero */

    double ratio = params->d_eq / r;
    double r6 = ratio * ratio * ratio;   /* (d_eq/r)^3 */
    r6 = r6 * r6;                         /* (d_eq/r)^6 */
    double r12 = r6 * r6;                 /* (d_eq/r)^12 */

    return params->epsilon * (r12 - 2.0 * r6);
}

double potential_morse(double r, const collective_potential_t *params) {
    /* Morse potential (exponential form).
     *
     * V(r) = epsilon * (e^{-2*a*(r - d_eq)} - 2*e^{-a*(r - d_eq)})
     *
     * where a is derived from the cutoff parameter (a = 6/d_eq typically).
     *
     * Properties:
     *   - Minimum at r = d_eq with V(d_eq) = -epsilon
     *   - Repulsive core for r < d_eq (exponential, not power-law)
     *   - Attractive tail for r > d_eq
     *   - More tunable than Lennard-Jones (via parameter a)
     *
     * The Morse potential is commonly used in molecular physics and
     * has been adopted for flocking due to its adjustable range.
     *
     * Application: Chemical swarm optimization, molecular-inspired robotics.
     */
    double a = 6.0 / params->d_eq;  /* Standard width parameter */
    double dr = r - params->d_eq;
    double exp_term = exp(-a * dr);

    return params->epsilon * (exp_term * exp_term - 2.0 * exp_term);
}

double potential_polynomial(double r, const collective_potential_t *params) {
    /* Polynomial potential with compact support.
     *
     * V(r) = epsilon * (1 - r^2/cutoff^2)^2   for r < cutoff
     *      = 0                                  for r >= cutoff
     *
     * This is a C1 function at r = cutoff (value and derivative vanish).
     *
     * Advantages for flocking:
     *   - Compact support: agents beyond cutoff don't interact
     *     (computationally efficient, O(N * avg_degree) vs O(N^2))
     *   - C1 smooth: avoids force discontinuities at cutoff
     *
     * The derivative vanishes at r = cutoff, ensuring smooth transition.
     */
    if (r >= params->cutoff || params->cutoff < 1e-12) return 0.0;

    double ratio = r / params->cutoff;
    double term = 1.0 - ratio * ratio;

    return params->epsilon * term * term;
}

double potential_action_function(double z, double d_sigma) {
    /* Olfati-Saber action function phi_alpha(z).
     *
     * This is the pairwise potential used in the Olfati-Saber (2006)
     * flocking algorithm. It combines a sigma-norm distance with a
     * smooth bump function for compact support.
     *
     * phi_alpha(z) = rho_h(z / r_alpha) * phi(z - d_alpha)
     * where:
     *   phi(s) = 0.5 * ((a+b)*sigma_1(s + c) + (a-b))
     *   sigma_1(s) = s / sqrt(1 + s^2)  (sigmoid normalization)
     *   rho_h is a bump function with support [0, h]
     *
     * This function is C2 smooth (continuous second derivative),
     * ensuring smooth control forces for flocking.
     *
     * Reference: Olfati-Saber (2006) IEEE TAC 51:401-420, Eq.(15)-(18)
     */
    double a = 5.0, b = 5.0;
    double s = z - d_sigma;
    double sigma_1 = s / sqrt(1.0 + s * s);
    double phi_s = 0.5 * ((a + b) * sigma_1 + (a - b));

    return phi_s;
}

/* ===== Collective Potential Energy (L4 Fundamental Laws) ===== */

double potential_collective_energy(const swarm_state_t *swarm,
                                   const collective_potential_t *params) {
    /* Total collective potential energy of the swarm.
     *
     * V_total = sum_{i} sum_{j>i} V(||x_j - x_i||)
     *
     * This is a Lyapunov function candidate for flocking stability.
     * Under gradient-based control, dV/dt <= 0 (non-increasing).
     *
     * For connected graphs, the only equilibrium configurations
     * (where grad V = 0) correspond to desired inter-agent spacings.
     *
     * Complexity: O(N^2) for complete pairwise summation
     */
    double total = 0.0;
    int i, j;
    double cutoff_sq;

    if (swarm == NULL || params == NULL) return 0.0;
    if (swarm->agents == NULL) return 0.0;

    cutoff_sq = params->cutoff * params->cutoff;

    for (i = 0; i < swarm->config.num_agents; i++) {
        for (j = i + 1; j < swarm->config.num_agents; j++) {
            double d = vec2d_distance(swarm->agents[i].pos,
                                      swarm->agents[j].pos);

            /* Apply cutoff for efficiency (skip if beyond cutoff) */
            double d_sq = d * d;
            if (d_sq > cutoff_sq && params->cutoff > 0.0) continue;

            switch (params->type) {
                case 0:
                    total += potential_lennard_jones(d, params);
                    break;
                case 1:
                    total += potential_morse(d, params);
                    break;
                case 2:
                    total += potential_polynomial(d, params);
                    break;
                default:
                    total += potential_lennard_jones(d, params);
            }
        }
    }

    return total;
}

/* ===== Gradient-Based Control (L5 Algorithms) ===== */

vec2d_t potential_force_on_agent(int agent_index,
                                 const swarm_state_t *swarm,
                                 const collective_potential_t *params) {
    /* Compute negative gradient force on a single agent.
     *
     * F_i = -grad_{x_i} V = -sum_{j != i} dV/dr_ij * (x_i - x_j) / r_ij
     *
     * For Lennard-Jones:
     *   dV/dr = -12*epsilon/r * ((d_eq/r)^12 - (d_eq/r)^6)
     *
     * The force is repulsive when r < d_eq (dV/dr > 0)
     * and attractive when r > d_eq (dV/dr < 0).
     */
    vec2d_t force = vec2d_init(0.0, 0.0);
    int j;
    double cutoff_sq;

    if (swarm == NULL || params == NULL) return force;
    if (agent_index < 0 || agent_index >= swarm->config.num_agents) return force;

    cutoff_sq = params->cutoff * params->cutoff;

    for (j = 0; j < swarm->config.num_agents; j++) {
        if (j == agent_index) continue;

        vec2d_t diff = vec2d_sub(swarm->agents[agent_index].pos,
                                 swarm->agents[j].pos);
        double r = vec2d_norm(diff);
        double r_sq = r * r;

        if (r < 1e-12) continue;  /* Skip self/overlapping agents */
        if (r_sq > cutoff_sq && params->cutoff > 0.0) continue;

        /* Derivative of potential w.r.t. distance */
        double dV_dr;

        if (params->type == 0) {
            /* d/dr of Lennard-Jones:
             * dV/dr = -12*epsilon/r * ((d_eq/r)^12 - (d_eq/r)^6) */
            double ratio = params->d_eq / r;
            double r6 = ratio * ratio * ratio;
            r6 = r6 * r6;
            double r12 = r6 * r6;
            dV_dr = -12.0 * params->epsilon / r * (r12 - r6);
        } else if (params->type == 2) {
            /* d/dr of polynomial potential:
             * dV/dr = -4*epsilon*r/cutoff^2 * (1 - r^2/cutoff^2) */
            double ratio = r / params->cutoff;
            dV_dr = -4.0 * params->epsilon * r / cutoff_sq * (1.0 - ratio * ratio);
        } else {
            /* Default: numerical derivative */
            double h = 1e-6;
            double v_plus, v_minus;
            collective_potential_t p = *params;
            p.type = 0;
            v_plus = potential_lennard_jones(r + h, &p);
            v_minus = potential_lennard_jones(r - h, &p);
            dV_dr = (v_plus - v_minus) / (2.0 * h);
        }

        /* Unit vector from i to j: (x_i - x_j) / r */
        vec2d_t unit = vec2d_scale(diff, 1.0 / r);

        /* Force contribution: -dV/dr * unit (gradient descent) */
        force = vec2d_add(force, vec2d_scale(unit, -dV_dr));
    }

    return force;
}

void potential_flocking_step(swarm_state_t *swarm,
                             const collective_potential_t *params,
                             double dt) {
    /* Single time step of potential-based flocking.
     *
     * For each agent i:
     *   u_i = f_i^g + f_i^d
     *   where:
     *     f_i^g = -grad_{x_i} V  (gradient of collective potential)
     *     f_i^d = -c * v_i        (velocity damping/dissipation)
     *
     * This is the Olfati-Saber (2006) Algorithm 1 without
     * the navigational feedback term (pure flocking).
     *
     * Theorem (Tanner et al. 2007):
     *   If the potential V is coercive and the graph remains
     *   connected, the swarm converges to a configuration
     *   where all velocities are zero and the potential is
     *   at a local minimum (flocking equilibrium).
     */
    int i;
    double damping = 0.5;  /* Velocity damping coefficient */

    if (swarm == NULL || params == NULL) return;

    for (i = 0; i < swarm->config.num_agents; i++) {
        /* Gradient force */
        vec2d_t f_grad = potential_force_on_agent(i, swarm, params);

        /* Damping force */
        vec2d_t f_damp = vec2d_scale(swarm->agents[i].vel, -damping);

        /* Total control (acceleration) */
        vec2d_t control = vec2d_add(f_grad, f_damp);

        /* Clamp acceleration */
        control = vec2d_clamp_norm(control, swarm->config.max_acceleration);

        /* Update with double integrator */
        agent_update_double_integrator(&swarm->agents[i], control, dt);
    }

    swarm_apply_boundary(swarm);
    swarm->order_parameter = swarm_compute_order_parameter(swarm);
    swarm->centroid = swarm_compute_centroid(swarm);
    swarm->step++;
    swarm->time += dt;
}

/* ===== Obstacle Avoidance (L7 Applications) ===== */

vec2d_t potential_obstacle_force(const agent_state_t *agent,
                                 const obstacle_field_t *obstacles) {
    /* Compute repulsive force from circular obstacles.
     *
     * Potential for each obstacle k:
     *   V_obs_k(r) = eta/2 * (1/r - 1/rho_0)^2  if r < rho_0
     *              = 0                           otherwise
     *   where r = ||x - x_obs|| - R_obs (distance to obstacle surface)
     *
     * Force: F_obs = -grad V_obs
     *
     * This is the classical Khatib (1986) obstacle avoidance potential.
     * The 1/r dependence creates strong repulsion near obstacles.
     *
     * L7 Application: UAV obstacle avoidance in urban environments.
     */
    vec2d_t force = vec2d_init(0.0, 0.0);
    int k;
    double eta = 100.0;  /* Repulsion strength */

    if (agent == NULL || obstacles == NULL) return force;

    for (k = 0; k < obstacles->num_obstacles; k++) {
        vec2d_t to_center = vec2d_sub(agent->pos,
            vec2d_init(obstacles->obstacles[k].cx, obstacles->obstacles[k].cy));
        double dist_to_center = vec2d_norm(to_center);
        double r = dist_to_center - obstacles->obstacles[k].radius;
        double rho_0 = obstacles->obstacles[k].influence_radius;

        if (r < rho_0 && r > 1e-12) {
            /* dV/dr = eta * (1/r - 1/rho_0) * (-1/r^2) */
            double dV_dr = eta * (1.0 / r - 1.0 / rho_0) * (-1.0 / (r * r));
            vec2d_t direction = vec2d_normalize(to_center);
            force = vec2d_add(force, vec2d_scale(direction, -dV_dr));
        } else if (r <= 1e-12) {
            /* Very close to obstacle: maximum repulsion away from center */
            vec2d_t direction = vec2d_normalize(to_center);
            force = vec2d_add(force, vec2d_scale(direction, 1000.0));
        }
    }

    return force;
}

vec2d_t potential_navigation_function(const agent_state_t *agent,
                                      vec2d_t goal,
                                      const swarm_state_t *swarm,
                                      const collective_potential_t *params,
                                      const obstacle_field_t *obstacles) {
    /* Navigation function combining goal attraction with obstacle avoidance.
     *
     * F_total = F_goal + F_formation + F_obstacles
     *
     * Goal attraction:
     *   F_goal = k_g * (goal - x_i)  (linear spring to goal)
     *
     * The navigation function approach ensures:
     *   - Goal is the unique global minimum
     *   - No local minima (for sphere worlds with Koditschek-Rimon function)
     *
     * L7 Application: UAV formation flight with waypoint navigation.
     *   Used in practice for drone swarm shows, search-and-rescue, etc.
     */
    vec2d_t force = vec2d_init(0.0, 0.0);
    double k_goal = 0.1;  /* Goal attraction gain */

    if (agent == NULL) return force;

    /* Goal attraction */
    vec2d_t to_goal = vec2d_sub(goal, agent->pos);
    force = vec2d_add(force, vec2d_scale(to_goal, k_goal));

    /* Inter-agent potential (formation maintenance) */
    if (swarm != NULL && params != NULL) {
        /* Find agent index */
        int i;
        for (i = 0; i < swarm->config.num_agents; i++) {
            if (swarm->agents[i].id == agent->id) {
                vec2d_t f_form = potential_force_on_agent(i, swarm, params);
                force = vec2d_add(force, f_form);
                break;
            }
        }
    }

    /* Obstacle avoidance */
    if (obstacles != NULL) {
        vec2d_t f_obs = potential_obstacle_force(agent, obstacles);
        force = vec2d_add(force, f_obs);
    }

    return force;
}

vec2d_t potential_adaptive_repulsion(const agent_state_t *agent,
                                     const agent_neighborhood_t *neighbors,
                                     const collective_potential_t *params,
                                     double safety_margin) {
    /* Adaptive repulsion with velocity-dependent safety radius.
     *
     * The repulsion radius increases with relative approach speed:
     *   r_adaptive = r_base + k_v * |v_rel_approach|
     *
     * This provides "anticipatory" collision avoidance:
     *   fast-approaching agents are repelled from farther away.
     *
     * L7 Application: Autonomous vehicle collision avoidance.
     *   This is a simplified version of the Reciprocal Velocity
     *   Obstacle (RVO) concept used in autonomous driving.
     *
     * Reference: van den Berg et al. (2011) "Reciprocal n-body collision avoidance"
     */
    vec2d_t force = vec2d_init(0.0, 0.0);
    double k_v = 0.5;  /* Velocity-to-radius scaling */
    double repulse_strength = 2.0;
    int i;

    if (agent == NULL || neighbors == NULL || params == NULL) return force;

    for (i = 0; i < neighbors->num_neighbors; i++) {
        vec2d_t diff = vec2d_sub(agent->pos, neighbors->positions[i]);
        double dist = vec2d_norm(diff);

        if (dist < 1e-12) continue;

        /* Relative velocity of neighbor approaching us */
        vec2d_t rel_vel = vec2d_sub(neighbors->velocities[i], agent->vel);
        double approach_speed = -vec2d_dot(rel_vel, vec2d_normalize(diff));
        if (approach_speed < 0.0) approach_speed = 0.0;

        /* Adaptive radius */
        double adaptive_radius = safety_margin + k_v * approach_speed;

        if (dist < adaptive_radius) {
            /* Repulsive force magnitude increases as distance decreases */
            double penetration = adaptive_radius - dist;
            double magnitude = repulse_strength * penetration * penetration;
            vec2d_t direction = vec2d_normalize(diff);
            force = vec2d_add(force, vec2d_scale(direction, magnitude));
        }
    }

    return force;
}
