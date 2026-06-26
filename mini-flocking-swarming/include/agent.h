#ifndef AGENT_H
#define AGENT_H

/**
 * mini-flocking-swarming: Agent Definitions (L1 - Definitions)
 *
 * Core definitions for multi-agent systems: agent state, kinematics,
 * sensing models, and interaction primitives.
 *
 * Course Mapping:
 *   MIT 6.832 Underactuated Robotics - Multi-agent systems
 *   Stanford AA278 - Multi-vehicle control
 *   Caltech CS 154 - Limits of distributed computation
 */

#include <stddef.h>
#include <math.h>

#define AGENT_DIM_2D  2
#define AGENT_DIM_3D  3
#define AGENT_MAX_NEIGHBORS 256
#define AGENT_STATE_SIZE 6

typedef enum {
    SENSING_METRIC,
    SENSING_TOPOLOGICAL,
    SENSING_VISIBILITY,
    SENSING_DELAUNAY
} sensing_model_t;

typedef enum {
    DYNAMICS_SINGLE_INTEGRATOR,
    DYNAMICS_DOUBLE_INTEGRATOR,
    DYNAMICS_UNICYCLE,
    DYNAMICS_DUBINS,
    DYNAMICS_QUADROTOR
} dynamics_type_t;

typedef struct {
    double x, y;
} vec2d_t;

typedef struct {
    double x, y, z;
} vec3d_t;

typedef struct {
    int id;
    vec2d_t pos;
    vec2d_t vel;
    vec2d_t acc;
    double heading;
    double speed;
    double mass;
    double radius;
    double sensing_radius;
} agent_state_t;

typedef struct {
    const agent_state_t *agent;
    int neighbors[AGENT_MAX_NEIGHBORS];
    vec2d_t positions[AGENT_MAX_NEIGHBORS];
    vec2d_t velocities[AGENT_MAX_NEIGHBORS];
    double distances[AGENT_MAX_NEIGHBORS];
    int num_neighbors;
    vec2d_t center_of_mass;
    vec2d_t mean_velocity;
} agent_neighborhood_t;

typedef struct {
    int num_agents;
    int dimension;
    double time_step;
    double max_speed;
    double max_acceleration;
    double boundary_width;
    double boundary_height;
    int boundary_condition;
} swarm_config_t;

typedef struct {
    agent_state_t *agents;
    swarm_config_t config;
    double time;
    int step;
    double order_parameter;
    vec2d_t centroid;
    vec2d_t mean_velocity;
} swarm_state_t;

/* Vector operations (L1: Core definitions) */

static inline vec2d_t vec2d_init(double x, double y) {
    vec2d_t v = {x, y};
    return v;
}

static inline vec2d_t vec2d_add(vec2d_t a, vec2d_t b) {
    return vec2d_init(a.x + b.x, a.y + b.y);
}

static inline vec2d_t vec2d_sub(vec2d_t a, vec2d_t b) {
    return vec2d_init(a.x - b.x, a.y - b.y);
}

static inline vec2d_t vec2d_scale(vec2d_t v, double s) {
    return vec2d_init(v.x * s, v.y * s);
}

static inline double vec2d_norm(vec2d_t v) {
    return sqrt(v.x * v.x + v.y * v.y);
}

static inline double vec2d_norm_sq(vec2d_t v) {
    return v.x * v.x + v.y * v.y;
}

static inline vec2d_t vec2d_normalize(vec2d_t v) {
    double n = vec2d_norm(v);
    if (n < 1e-12) return vec2d_init(0.0, 0.0);
    return vec2d_scale(v, 1.0 / n);
}

static inline double vec2d_dot(vec2d_t a, vec2d_t b) {
    return a.x * b.x + a.y * b.y;
}

static inline double vec2d_distance(vec2d_t a, vec2d_t b) {
    return vec2d_norm(vec2d_sub(a, b));
}

static inline double vec2d_distance_sq(vec2d_t a, vec2d_t b) {
    return vec2d_norm_sq(vec2d_sub(a, b));
}

static inline vec2d_t vec2d_clamp_norm(vec2d_t v, double max_val) {
    double n = vec2d_norm(v);
    if (n > max_val && n > 1e-12) {
        return vec2d_scale(v, max_val / n);
    }
    return v;
}

/* Function declarations */

agent_state_t agent_init(int id, double px, double py, double vx, double vy);
void agent_update_single_integrator(agent_state_t *agent, vec2d_t control, double dt);
void agent_update_double_integrator(agent_state_t *agent, vec2d_t control, double dt);
void agent_update_unicycle(agent_state_t *agent, double linear_vel,
                           double angular_vel, double dt);
void agent_detect_neighbors(const agent_state_t *agent,
                            const swarm_state_t *swarm,
                            agent_neighborhood_t *neighborhood);
void agent_detect_knn(const agent_state_t *agent,
                      const swarm_state_t *swarm,
                      int k,
                      agent_neighborhood_t *neighborhood);
swarm_state_t *swarm_init(const swarm_config_t *config);
void swarm_free(swarm_state_t *swarm);
double swarm_compute_order_parameter(swarm_state_t *swarm);
vec2d_t swarm_compute_centroid(const swarm_state_t *swarm);
void swarm_apply_boundary(swarm_state_t *swarm);

#endif /* AGENT_H */
