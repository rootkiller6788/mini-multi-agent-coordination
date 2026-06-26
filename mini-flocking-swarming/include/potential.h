#ifndef POTENTIAL_H
#define POTENTIAL_H

/**
 * mini-flocking-swarming: Potential Functions (L3 Math Structures, L5 Algorithms)
 *
 * Artificial potential functions for multi-agent coordination:
 * collective potentials for flocking, obstacle avoidance, and formation.
 *
 * Core Concept:
 *   An artificial potential field V(x) defines control forces as
 *   negative gradient: u_i = -grad_{x_i} V(x)
 *   This ensures the closed-loop system evolves to minimize V.
 *
 * References:
 *   Khatib (1986) "Real-time obstacle avoidance..." IJRR 5:90-98
 *   Tanner, Jadbabaie, Pappas (2007) "Flocking in fixed and switching networks"
 *   Olfati-Saber (2006) "Flocking for multi-agent dynamic systems"
 *
 * Course Mapping:
 *   Princeton COS 551 - Lyapunov methods in multi-agent control
 *   MIT 6.832 - Potential fields and navigation functions
 *   ETH 263-4650 - Collective potential theory
 */

#include "agent.h"

/**
 * struct collective_potential - Collective potential for flocking
 * @type: 0=Lennard-Jones, 1=Morse, 2=polynomial, 3=tanh-based
 * @d_eq: Equilibrium distance (desired inter-agent spacing)
 * @epsilon: Depth/strength parameter
 * @cutoff: Cutoff distance beyond which potential is zero
 * @smooth: 1=smooth cutoff (C2 continuous), 0=hard cutoff
 */
typedef struct {
    int type;
    double d_eq;
    double epsilon;
    double cutoff;
    int smooth;
} collective_potential_t;

/**
 * struct obstacle - Circular obstacle definition
 * @cx, cy: Center position
 * @radius: Obstacle radius
 * @influence_radius: Distance at which repulsion begins
 */
typedef struct {
    double cx, cy;
    double radius;
    double influence_radius;
} obstacle_t;

/**
 * struct obstacle_field - Set of obstacles
 * @obstacles: Array of obstacles
 * @num_obstacles: Number of obstacles
 */
typedef struct {
    obstacle_t *obstacles;
    int num_obstacles;
} obstacle_field_t;

/* ===== Pairwise Potential Functions (L3 Math Structures) ===== */

/**
 * potential_lennard_jones - Lennard-Jones pairwise potential
 * @r: Inter-agent distance
 * @params: Collective potential parameters
 * @returns: V(r) = epsilon * ((d_eq/r)^12 - 2*(d_eq/r)^6)
 *
 * Properties:
 *   - Minimum at r = d_eq with V(d_eq) = -epsilon
 *   - Repulsive for r < d_eq (collision avoidance)
 *   - Attractive for r > d_eq (flock cohesion)
 *   - V(r) -> 0 as r -> infinity
 *
 * This potential naturally produces flocking: agents repel at short
 * distances and attract at long distances, maintaining d_eq spacing.
 */
double potential_lennard_jones(double r, const collective_potential_t *params);

/**
 * potential_morse - Morse pairwise potential
 * @r: Inter-agent distance
 * @params: Parameters
 * @returns: V(r) = epsilon * (e^{-2a(r-d_eq)} - 2*e^{-a(r-d_eq)})
 *
 * Similar to Lennard-Jones but with exponential decay.
 * Parameter a controls the width of the potential well.
 */
double potential_morse(double r, const collective_potential_t *params);

/**
 * potential_polynomial - Polynomial pairwise potential
 * @r: Inter-agent distance
 * @params: Parameters
 * @returns: Smooth polynomial potential with compact support
 *
 * V(r) = epsilon * (1 - r^2/cutoff^2)^2 for r < cutoff, 0 otherwise.
 * C2 continuous at cutoff boundary.
 */
double potential_polynomial(double r, const collective_potential_t *params);

/**
 * potential_action_function - Action function (sigma-norm based)
 * @z: Sigma-norm of distance: ||z||_sigma = (1/eps)*(sqrt(1+eps*||z||^2)-1)
 * @d_sigma: Desired sigma-norm distance
 * @returns: phi_alpha(z) = rho_h(z/r_alpha) * phi(z - d_alpha)
 *
 * Reference: Olfati-Saber (2006) flocking algorithm.
 * Uses bump function rho_h for smooth cutoff.
 */
double potential_action_function(double z, double d_sigma);

/* ===== Collective Potential (L5 Algorithms) ===== */

/**
 * potential_collective_energy - Total collective potential energy
 * @swarm: Swarm state
 * @params: Potential parameters
 * @returns: Sum of pairwise potentials V_ij = sum_{i} sum_{j>i} V(||x_j - x_i||)
 *
 * This is the Lyapunov function candidate for flocking stability analysis.
 *
 * Theorem (Tanner et al. 2007):
 *   If the interaction graph remains connected and V is coercive,
 *   the swarm converges to a locally minimal energy configuration.
 */
double potential_collective_energy(const swarm_state_t *swarm,
                                   const collective_potential_t *params);

/**
 * potential_force_on_agent - Compute gradient-based force on one agent
 * @agent: Agent index in swarm
 * @swarm: Swarm state
 * @params: Potential parameters
 * @returns: Force vector F_i = -grad_{x_i} V = -sum_j (dV/dr_ij) * (x_i - x_j)/r_ij
 *
 * Complexity: O(N) per agent
 */
vec2d_t potential_force_on_agent(int agent_index,
                                 const swarm_state_t *swarm,
                                 const collective_potential_t *params);

/**
 * potential_flocking_step - Single step of potential-based flocking
 * @swarm: Swarm state (all agents updated)
 * @params: Potential parameters
 * @dt: Time step
 *
 * For each agent:
 *   1. Compute gradient force from potential
 *   2. Add velocity consensus: dv_i = sum_j a_ij*(v_j - v_i)
 *   3. Euler integration
 *
 * This implements the Olfati-Saber (2006) flocking algorithm:
 *   u_i = -grad_{x_i} V + sum_j a_ij(x)*(v_j - v_i)
 */
void potential_flocking_step(swarm_state_t *swarm,
                             const collective_potential_t *params,
                             double dt);

/* ===== Obstacle Avoidance (L7 Applications) ===== */

/**
 * potential_obstacle_force - Repulsive force from obstacles
 * @agent: Agent state
 * @obstacles: Obstacle field
 * @returns: Repulsive force vector
 *
 * Circular obstacle potential:
 *   V_obs(r) = (1/2) * eta * (1/r - 1/rho_0)^2  for r < rho_0
 *   where r = ||x - x_obs|| - R_obs
 *   and rho_0 is influence radius.
 *
 * Application: UAV obstacle avoidance (L7)
 */
vec2d_t potential_obstacle_force(const agent_state_t *agent,
                                 const obstacle_field_t *obstacles);

/**
 * potential_navigation_function - Navigation function for goal-directed flocking
 * @agent: Agent state
 * @goal: Goal position
 * @swarm: Swarm state
 * @params: Collective potential parameters
 * @obstacles: Obstacles (can be NULL)
 * @returns: Control force combining goal attraction + obstacle avoidance
 *
 * Navigation function phi(x) = ||x - goal||^2 / (||x-goal||^{2k} + beta(x))^{1/k}
 * where beta(x) encodes obstacles.
 *
 * Application: UAV path planning with formation (L7)
 */
vec2d_t potential_navigation_function(const agent_state_t *agent,
                                      vec2d_t goal,
                                      const swarm_state_t *swarm,
                                      const collective_potential_t *params,
                                      const obstacle_field_t *obstacles);

/**
 * potential_adaptive_repulsion - Repulsion with adaptive radius
 * @agent: Agent state
 * @neighbors: Neighborhood
 * @params: Collective potential parameters
 * @safety_margin: Minimum safety distance
 * @returns: Adaptive repulsion force
 *
 * Radius adapts based on relative velocity: larger margin when approaching fast.
 * Application: Autonomous vehicle collision avoidance (L7)
 */
vec2d_t potential_adaptive_repulsion(const agent_state_t *agent,
                                     const agent_neighborhood_t *neighbors,
                                     const collective_potential_t *params,
                                     double safety_margin);

#endif /* POTENTIAL_H */
