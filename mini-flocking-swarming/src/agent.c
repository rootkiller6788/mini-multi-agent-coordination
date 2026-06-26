/**
 * mini-flocking-swarming: Agent Implementation (L1 Definitions, L3 Math Structures)
 *
 * Implements core agent data structures, kinematics, sensing, and
 * swarm management operations.
 *
 * Knowledge Points:
 *   L1: agent_state_t, agent_neighborhood_t, swarm_state_t definitions
 *   L2: Single/double integrator dynamics, unicycle kinematics
 *   L3: Vector operations in R^2, neighborhood construction (computational geometry)
 *   L4: Order parameter computation (Vicsek phase transition measure)
 *
 * References:
 *   Vicsek et al. (1995) PRL 75:1226 - Order parameter definition
 *   Jadbabaie et al. (2003) IEEE TAC 48:988 - Multi-agent kinematics
 */

#include "agent.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ===== Agent Initialization and Update (L1, L2) ===== */

agent_state_t agent_init(int id, double px, double py, double vx, double vy) {
    agent_state_t agent;
    agent.id = id;
    agent.pos = vec2d_init(px, py);
    agent.vel = vec2d_init(vx, vy);
    agent.acc = vec2d_init(0.0, 0.0);
    agent.heading = atan2(vy, vx);
    agent.speed = vec2d_norm(agent.vel);
    agent.mass = 1.0;
    agent.radius = 0.5;
    agent.sensing_radius = 10.0;
    return agent;
}

void agent_update_single_integrator(agent_state_t *agent, vec2d_t control, double dt) {
    /* Dynamics: dx/dt = u
     * Exact discretization: x(t+dt) = x(t) + u * dt
     */
    if (agent == NULL) return;
    if (dt <= 0.0) return;

    agent->pos = vec2d_add(agent->pos, vec2d_scale(control, dt));
    agent->vel = control;  /* Velocity equals control in single integrator */
    agent->speed = vec2d_norm(control);
    if (agent->speed > 1e-12) {
        agent->heading = atan2(agent->vel.y, agent->vel.x);
    }
}

void agent_update_double_integrator(agent_state_t *agent, vec2d_t control, double dt) {
    /* Dynamics: dx/dt = v, dv/dt = u = control
     * Euler discretization:
     *   v(t+dt) = v(t) + u * dt
     *   x(t+dt) = x(t) + v(t) * dt
     *
     * This is first-order accurate in dt.
     * For the Cucker-Smale model, the control is the weighted velocity average.
     */
    if (agent == NULL) return;
    if (dt <= 0.0) return;

    /* Update velocity first (acceleration applied) */
    agent->acc = control;
    agent->vel = vec2d_add(agent->vel, vec2d_scale(control, dt));

    /* Clamp speed */
    agent->speed = vec2d_norm(agent->vel);
    if (agent->speed > 1e-12) {
        agent->heading = atan2(agent->vel.y, agent->vel.x);
    }

    /* Update position */
    agent->pos = vec2d_add(agent->pos, vec2d_scale(agent->vel, dt));
}

void agent_update_unicycle(agent_state_t *agent, double linear_vel,
                           double angular_vel, double dt) {
    /* Dynamics:
     *   dx/dt = v * cos(theta)
     *   dy/dt = v * sin(theta)
     *   dtheta/dt = omega
     *
     * Euler discretization of unicycle kinematics.
     *
     * Reference: LaValle (2006) "Planning Algorithms" Ch.13
     *   The unicycle is a nonholonomic system; linearization around
     *   equilibrium yields controllability via Lie bracket motions.
     */
    if (agent == NULL) return;
    if (dt <= 0.0) return;

    /* Update heading first */
    agent->heading += angular_vel * dt;
    /* Normalize to [-pi, pi] */
    while (agent->heading > M_PI)  agent->heading -= 2.0 * M_PI;
    while (agent->heading < -M_PI) agent->heading += 2.0 * M_PI;

    /* Update speed */
    agent->speed = linear_vel;

    /* Update position */
    agent->pos.x += linear_vel * cos(agent->heading) * dt;
    agent->pos.y += linear_vel * sin(agent->heading) * dt;

    /* Store velocity in Cartesian for compatibility */
    agent->vel.x = linear_vel * cos(agent->heading);
    agent->vel.y = linear_vel * sin(agent->heading);
}

/* ===== Neighbor Detection (L3 Math Structures) ===== */

void agent_detect_neighbors(const agent_state_t *agent,
                            const swarm_state_t *swarm,
                            agent_neighborhood_t *neighborhood) {
    /* Distance-based neighbor detection (metric sensing model).
     *
     * For each agent j != i in the swarm:
     *   if ||x_i - x_j|| <= agent->sensing_radius
     *     add j to neighborhood
     *
     * Also computes neighborhood statistics: center of mass, mean velocity.
     *
     * Complexity: O(N) where N = swarm->config.num_agents
     */
    int i;
    double com_x = 0.0, com_y = 0.0;
    double mv_x = 0.0, mv_y = 0.0;

    if (agent == NULL || swarm == NULL || neighborhood == NULL) return;

    neighborhood->agent = agent;
    neighborhood->num_neighbors = 0;

    for (i = 0; i < swarm->config.num_agents; i++) {
        if (swarm->agents[i].id == agent->id) continue;

        double d_sq = vec2d_distance_sq(agent->pos, swarm->agents[i].pos);
        double r_sq = agent->sensing_radius * agent->sensing_radius;

        if (d_sq <= r_sq && neighborhood->num_neighbors < AGENT_MAX_NEIGHBORS) {
            int idx = neighborhood->num_neighbors;
            neighborhood->neighbors[idx] = swarm->agents[i].id;
            neighborhood->positions[idx] = swarm->agents[i].pos;
            neighborhood->velocities[idx] = swarm->agents[i].vel;
            neighborhood->distances[idx] = sqrt(d_sq);
            com_x += swarm->agents[i].pos.x;
            com_y += swarm->agents[i].pos.y;
            mv_x += swarm->agents[i].vel.x;
            mv_y += swarm->agents[i].vel.y;
            neighborhood->num_neighbors++;
        }
    }

    if (neighborhood->num_neighbors > 0) {
        double inv_n = 1.0 / neighborhood->num_neighbors;
        neighborhood->center_of_mass = vec2d_init(com_x * inv_n, com_y * inv_n);
        neighborhood->mean_velocity = vec2d_init(mv_x * inv_n, mv_y * inv_n);
    } else {
        /* No neighbors: use own state */
        neighborhood->center_of_mass = agent->pos;
        neighborhood->mean_velocity = agent->vel;
    }
}

typedef struct {
    int agent_idx;
    double distance_sq;
} neighbor_candidate_t;

static int compare_candidates(const void *a, const void *b) {
    const neighbor_candidate_t *ca = (const neighbor_candidate_t *)a;
    const neighbor_candidate_t *cb = (const neighbor_candidate_t *)b;
    if (ca->distance_sq < cb->distance_sq) return -1;
    if (ca->distance_sq > cb->distance_sq) return 1;
    return 0;
}

void agent_detect_knn(const agent_state_t *agent,
                      const swarm_state_t *swarm,
                      int k,
                      agent_neighborhood_t *neighborhood) {
    /* K-nearest neighbor detection.
     *
     * For each agent j != i:
     *   compute distance d_ij
     *   select k agents with smallest d_ij
     *
     * Complexity: O(N log k) using partial sorting of distance array.
     *
     * kNN graphs guarantee a minimum degree of k for each vertex,
     * which is useful for maintaining connectivity in sparse environments.
     */
    neighbor_candidate_t *candidates;
    int num_candidates, i, count;
    double com_x, com_y, mv_x, mv_y;

    if (agent == NULL || swarm == NULL || neighborhood == NULL) return;
    if (k <= 0) k = 1;
    if (k > AGENT_MAX_NEIGHBORS) k = AGENT_MAX_NEIGHBORS;

    num_candidates = swarm->config.num_agents;
    candidates = (neighbor_candidate_t *)malloc(
        num_candidates * sizeof(neighbor_candidate_t));
    if (candidates == NULL) {
        neighborhood->num_neighbors = 0;
        return;
    }

    /* Collect all candidates */
    count = 0;
    for (i = 0; i < num_candidates; i++) {
        if (swarm->agents[i].id == agent->id) continue;
        candidates[count].agent_idx = i;
        candidates[count].distance_sq = vec2d_distance_sq(
            agent->pos, swarm->agents[i].pos);
        count++;
    }

    /* Sort by distance */
    qsort(candidates, count, sizeof(neighbor_candidate_t), compare_candidates);

    /* Take top k */
    neighborhood->agent = agent;
    neighborhood->num_neighbors = (count < k) ? count : k;
    com_x = 0.0; com_y = 0.0;
    mv_x = 0.0; mv_y = 0.0;

    for (i = 0; i < neighborhood->num_neighbors; i++) {
        int idx = candidates[i].agent_idx;
        neighborhood->neighbors[i] = swarm->agents[idx].id;
        neighborhood->positions[i] = swarm->agents[idx].pos;
        neighborhood->velocities[i] = swarm->agents[idx].vel;
        neighborhood->distances[i] = sqrt(candidates[i].distance_sq);
        com_x += swarm->agents[idx].pos.x;
        com_y += swarm->agents[idx].pos.y;
        mv_x += swarm->agents[idx].vel.x;
        mv_y += swarm->agents[idx].vel.y;
    }

    if (neighborhood->num_neighbors > 0) {
        double inv = 1.0 / neighborhood->num_neighbors;
        neighborhood->center_of_mass = vec2d_init(com_x * inv, com_y * inv);
        neighborhood->mean_velocity = vec2d_init(mv_x * inv, mv_y * inv);
    }

    free(candidates);
}

/* ===== Swarm Management (L2) ===== */

/* Simple linear congruential generator for reproducibility */
static unsigned int swarm_rng_state = 12345;

static double swarm_random_uniform(void) {
    swarm_rng_state = swarm_rng_state * 1103515245 + 12345;
    return (double)(swarm_rng_state % 1000000) / 1000000.0;
}

swarm_state_t *swarm_init(const swarm_config_t *config) {
    /* Allocate and initialize a swarm with random positions.
     *
     * Positions are uniformly distributed within the boundary box.
     * Velocities are initialized with random directions and unit speed.
     * Each agent gets a unique ID starting from 0.
     *
     * Complexity: O(N) allocation and initialization.
     */
    swarm_state_t *swarm;
    int i;

    if (config == NULL) return NULL;
    if (config->num_agents <= 0) return NULL;

    swarm = (swarm_state_t *)malloc(sizeof(swarm_state_t));
    if (swarm == NULL) return NULL;

    swarm->agents = (agent_state_t *)malloc(
        config->num_agents * sizeof(agent_state_t));
    if (swarm->agents == NULL) {
        free(swarm);
        return NULL;
    }

    swarm->config = *config;
    swarm->time = 0.0;
    swarm->step = 0;
    swarm->order_parameter = 0.0;

    /* Initialize each agent with random position and velocity */
    for (i = 0; i < config->num_agents; i++) {
        double px = swarm_random_uniform() * config->boundary_width;
        double py = swarm_random_uniform() * config->boundary_height;
        /* Random direction for velocity */
        double angle = swarm_random_uniform() * 2.0 * M_PI;
        double v_mag = 0.5 + 0.5 * swarm_random_uniform();  /* [0.5, 1.0] */
        double vx = v_mag * cos(angle);
        double vy = v_mag * sin(angle);

        swarm->agents[i] = agent_init(i, px, py, vx, vy);
        swarm->agents[i].sensing_radius = 5.0;  /* Default sensing radius */
        swarm->agents[i].radius = 0.3;
        swarm->agents[i].mass = 1.0;
    }

    /* Compute initial statistics */
    swarm->order_parameter = swarm_compute_order_parameter(swarm);
    swarm->centroid = swarm_compute_centroid(swarm);
    swarm->mean_velocity = vec2d_init(0.0, 0.0);

    return swarm;
}

void swarm_free(swarm_state_t *swarm) {
    if (swarm == NULL) return;
    if (swarm->agents != NULL) {
        free(swarm->agents);
        swarm->agents = NULL;
    }
    free(swarm);
}

/* ===== Swarm Statistical Measures (L4 Fundamental Laws) ===== */

double swarm_compute_order_parameter(swarm_state_t *swarm) {
    /* Vicsek order parameter: phi = (1/N) * | sum_i v_i / |v_i| |
     *
     * This measures the degree of alignment in the swarm:
     *   phi = 1: perfect alignment (all velocities parallel)
     *   phi = 0: complete disorder (random directions)
     *
     * The order parameter is the key observable in the Vicsek model
     * phase transition. As noise decreases, phi transitions from ~0
     * (disordered gas) to ~1 (ordered flock).
     *
     * Reference: Vicsek et al. (1995) PRL 75:1226
     *
     * Theorem (Toner & Tu 1995):
     *   In the Vicsek model at low noise, the order parameter scales as
     *   phi ~ (eta_c - eta)^beta with beta ? 0.45 in 2D.
     */
    double sum_x = 0.0, sum_y = 0.0;
    int i, valid_count = 0;

    if (swarm == NULL) return 0.0;
    if (swarm->agents == NULL) return 0.0;

    for (i = 0; i < swarm->config.num_agents; i++) {
        double speed = vec2d_norm(swarm->agents[i].vel);
        if (speed > 1e-12) {
            sum_x += swarm->agents[i].vel.x / speed;
            sum_y += swarm->agents[i].vel.y / speed;
            valid_count++;
        }
    }

    if (valid_count == 0) return 0.0;

    double norm = sqrt(sum_x * sum_x + sum_y * sum_y);
    return norm / swarm->config.num_agents;
}

vec2d_t swarm_compute_centroid(const swarm_state_t *swarm) {
    /* Compute swarm centroid (center of mass of all agents).
     *
     * centroid = (1/N) * sum_i x_i
     *
     * For consensus-based flocking, the centroid is invariant under
     * velocity-alignment-only control (no positional coupling).
     *
     * Theorem: Under the consensus protocol dx/dt = -Lx, the centroid
     *   is an invariant of the dynamics: d(centroid)/dt = 0.
     */
    double cx = 0.0, cy = 0.0;
    int i;

    if (swarm == NULL || swarm->agents == NULL) {
        return vec2d_init(0.0, 0.0);
    }

    for (i = 0; i < swarm->config.num_agents; i++) {
        cx += swarm->agents[i].pos.x;
        cy += swarm->agents[i].pos.y;
    }

    double inv = 1.0 / swarm->config.num_agents;
    return vec2d_init(cx * inv, cy * inv);
}

void swarm_apply_boundary(swarm_state_t *swarm) {
    /* Enforce boundary conditions on all agents.
     *
     * boundary_condition:
     *   0 = Periodic: agent wraps around (toroidal boundary)
     *   1 = Reflective: velocity component is reversed at boundary
     *   2 = Absorbing: agent is stopped at boundary
     *
     * Periodic boundaries are standard in Vicsek model simulations
     * to eliminate boundary effects and study bulk phase behavior.
     */
    int i;

    if (swarm == NULL || swarm->agents == NULL) return;

    for (i = 0; i < swarm->config.num_agents; i++) {
        agent_state_t *a = &swarm->agents[i];
        double w = swarm->config.boundary_width;
        double h = swarm->config.boundary_height;

        if (swarm->config.boundary_condition == 0) {
            /* Periodic boundaries (torus) */
            while (a->pos.x < 0.0) a->pos.x += w;
            while (a->pos.x > w)   a->pos.x -= w;
            while (a->pos.y < 0.0) a->pos.y += h;
            while (a->pos.y > h)   a->pos.y -= h;
        } else if (swarm->config.boundary_condition == 1) {
            /* Reflective boundaries */
            if (a->pos.x < 0.0) {
                a->pos.x = -a->pos.x;
                a->vel.x = -a->vel.x;
            } else if (a->pos.x > w) {
                a->pos.x = 2.0 * w - a->pos.x;
                a->vel.x = -a->vel.x;
            }
            if (a->pos.y < 0.0) {
                a->pos.y = -a->pos.y;
                a->vel.y = -a->vel.y;
            } else if (a->pos.y > h) {
                a->pos.y = 2.0 * h - a->pos.y;
                a->vel.y = -a->vel.y;
            }
        } else {
            /* Absorbing boundaries (hard walls) */
            if (a->pos.x < 0.0) {
                a->pos.x = 0.0;
                a->vel.x = 0.0;
            } else if (a->pos.x > w) {
                a->pos.x = w;
                a->vel.x = 0.0;
            }
            if (a->pos.y < 0.0) {
                a->pos.y = 0.0;
                a->vel.y = 0.0;
            } else if (a->pos.y > h) {
                a->pos.y = h;
                a->vel.y = 0.0;
            }
        }
    }
}
