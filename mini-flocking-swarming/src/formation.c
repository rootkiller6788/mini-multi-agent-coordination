/**
 * mini-flocking-swarming: Formation Control (L5 Algorithms, L7 Applications)
 *
 * Formation control methods: displacement-based, distance-based,
 * bearing-based, and virtual structure formations.
 *
 * Knowledge Points:
 *   L3: Rigid graph theory for formation feasibility
 *   L5: Formation control algorithms
 *   L6: Formation accuracy evaluation
 *   L7: UAV V-formation (biomimetic energy efficiency)
 *
 * References:
 *   Oh, Park, Ahn (2015) "A survey of multi-agent formation control" Automatica
 *   Fax & Murray (2004) IEEE TAC 49:1465-1476
 *   Krick, Broucke, Francis (2009) Automatica 45:1585-1593
 */

#include "formation.h"
#include "topology.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ===== Displacement-Based Formation (L5 Algorithms) ===== */

vec2d_t formation_displacement_control(const agent_state_t *agent,
                                       const agent_state_t *agents,
                                       const formation_spec_t *spec,
                                       const agent_neighborhood_t *neighbors) {
    /* Displacement-based formation control.
     *
     * Each agent maintains desired relative position offsets d_ij = d_i - d_j
     * where d_i are the desired absolute positions in the formation.
     *
     * Control: u_i = -sum_{j in N_i} [(x_i - x_j) - (d_i - d_j)]
     *
     * This is equivalent to consensus on the "displaced state":
     *   x_i^tilde = x_i - d_i
     * The displaced states converge to a common value, so agents
     * achieve the desired formation shape at that consensus point.
     *
     * Translation invariance: the formation can be anywhere;
     * only relative positions matter.
     */
    vec2d_t force = vec2d_init(0.0, 0.0);
    int i;
    double k_p = 1.0;  /* Proportional gain */

    if (agent == NULL || agents == NULL || spec == NULL || neighbors == NULL)
        return force;

    /* Find this agent's index */
    int my_idx = -1;
    for (i = 0; i < spec->num_agents; i++) {
        if (agent->id == agents[i].id) { my_idx = i; break; }
    }
    if (my_idx < 0) return force;

    vec2d_t d_i = vec2d_init(spec->offsets[2 * my_idx],
                             spec->offsets[2 * my_idx + 1]);

    for (i = 0; i < neighbors->num_neighbors; i++) {
        int nbr_id = neighbors->neighbors[i];
        int nbr_idx = -1;
        int j;
        for (j = 0; j < spec->num_agents; j++) {
            if (agents[j].id == nbr_id) { nbr_idx = j; break; }
        }
        if (nbr_idx < 0) continue;

        vec2d_t d_j = vec2d_init(spec->offsets[2 * nbr_idx],
                                 spec->offsets[2 * nbr_idx + 1]);

        /* Displacement error: (x_i - x_j) - (d_i - d_j) */
        vec2d_t actual_diff = vec2d_sub(agent->pos, neighbors->positions[i]);
        vec2d_t desired_diff = vec2d_sub(d_i, d_j);
        vec2d_t error = vec2d_sub(actual_diff, desired_diff);

        /* Negative feedback: steer to reduce error */
        force = vec2d_add(force, vec2d_scale(error, -k_p));
    }

    return force;
}

void formation_displacement_step(swarm_state_t *swarm,
                                 const formation_spec_t *spec,
                                 double dt) {
    /* Apply displacement-based formation control to all agents.
     *
     * Each agent computes its control from local neighbor information
     * and updates its position/velocity.
     */
    int i;
    agent_neighborhood_t nh;

    if (swarm == NULL || spec == NULL) return;

    for (i = 0; i < swarm->config.num_agents; i++) {
        agent_detect_neighbors(&swarm->agents[i], swarm, &nh);
        vec2d_t control = formation_displacement_control(
            &swarm->agents[i], swarm->agents, spec, &nh);
        agent_update_double_integrator(&swarm->agents[i], control, dt);
    }

    swarm->step++;
    swarm->time += dt;
}

/* ===== Distance-Based Formation (L5 Algorithms) ===== */

vec2d_t formation_distance_control(int agent_index,
                                   const swarm_state_t *swarm,
                                   const formation_spec_t *spec) {
    /* Distance-based rigid formation control (gradient descent).
     *
     * Control: u_i = -sum_{j in N_i} (||x_i - x_j||^2 - d_ij^2) * (x_i - x_j)
     *
     * This is the gradient of the distance error potential:
     *   V = (1/4) * sum_{(i,j) in E} (||x_i - x_j||^2 - d_ij^2)^2
     *
     * Properties:
     *   - The desired distances define a "target formation" up to
     *     rigid body motions (translation + rotation).
     *   - If the target is infinitesimally rigid, the formation is
     *     locally exponentially stable.
     *   - Global convergence may fail if the initial configuration
     *     is "flipped" relative to the desired one.
     *
     * Reference: Krick, Broucke, Francis (2009) Automatica 45:1585
     */
    vec2d_t force = vec2d_init(0.0, 0.0);
    int j;

    if (swarm == NULL || spec == NULL) return force;
    if (agent_index < 0 || agent_index >= swarm->config.num_agents)
        return force;

    for (j = 0; j < spec->num_agents; j++) {
        if (j == agent_index) continue;

        double d_ij_desired_sq = spec->distances[agent_index * spec->num_agents + j];
        if (d_ij_desired_sq <= 0.0) continue;  /* No constraint for this pair */

        vec2d_t diff = vec2d_sub(swarm->agents[agent_index].pos,
                                 swarm->agents[j].pos);
        double d_actual_sq = vec2d_norm_sq(diff);

        /* Error = actual distance squared - desired distance squared */
        double error = d_actual_sq - d_ij_desired_sq;

        /* Gradient: -error * (x_i - x_j) */
        force = vec2d_add(force, vec2d_scale(diff, -error));
    }

    return force;
}

void formation_distance_step(swarm_state_t *swarm,
                             const formation_spec_t *spec,
                             double dt) {
    /* Apply distance-based formation control step. */
    int i;

    if (swarm == NULL || spec == NULL) return;

    for (i = 0; i < swarm->config.num_agents; i++) {
        vec2d_t control = formation_distance_control(i, swarm, spec);
        agent_update_double_integrator(&swarm->agents[i], control, dt);
    }

    swarm->step++;
    swarm->time += dt;
}

/* ===== Virtual Structure Formation (L5 Algorithms, L7 Applications) ===== */

vec2d_t formation_virtual_structure_control(const agent_state_t *agent,
                                            vec2d_t virtual_center,
                                            double virtual_orientation,
                                            vec2d_t desired_offset) {
    /* Virtual structure formation control.
     *
     * The virtual structure defines a rigid body with:
     *   - Center x_c (translation)
     *   - Orientation theta (rotation)
     *
     * Each agent's desired position in world frame:
     *   x_i^des = x_c + R(theta) * offset_i
     *
     * where R(theta) = [cos(theta) -sin(theta); sin(theta) cos(theta)]
     *
     * PD control:
     *   u_i = -k_p * (x_i - x_i^des) - k_d * (v_i - v_i^des)
     */
    double k_p = 2.0;
    double c = cos(virtual_orientation);
    double s = sin(virtual_orientation);

    /* Transform desired offset to world frame */
    vec2d_t world_offset;
    world_offset.x = c * desired_offset.x - s * desired_offset.y;
    world_offset.y = s * desired_offset.x + c * desired_offset.y;

    /* Desired position */
    vec2d_t desired_pos = vec2d_add(virtual_center, world_offset);

    /* Position error */
    vec2d_t pos_error = vec2d_sub(desired_pos, agent->pos);

    /* PD control */
    vec2d_t force = vec2d_init(0.0, 0.0);
    force = vec2d_add(force, vec2d_scale(pos_error, k_p));

    return force;
}

void formation_virtual_structure_step(swarm_state_t *swarm,
                                      const formation_spec_t *spec,
                                      vec2d_t virtual_center,
                                      vec2d_t virtual_velocity,
                                      double virtual_omega,
                                      double dt) {
    /* Apply virtual structure formation step.
     *
     * L7 Application: UAV formation flight.
     *   The virtual structure center follows a trajectory (e.g., waypoints).
     *   Agents track their assigned offsets on the virtual rigid body.
     *   This decouples formation shape from trajectory following.
     *
     * This approach is used in:
     *   - Drone light shows (Intel, DJI)
     *   - Satellite formation flying (NASA)
     *   - Autonomous underwater vehicle swarms
     */
    int i;

    if (swarm == NULL || spec == NULL) return;

    /* Update virtual structure pose */
    static double virt_orientation = 0.0;

    /* Integrate orientation */
    virt_orientation += virtual_omega * dt;
    while (virt_orientation > M_PI)  virt_orientation -= 2.0 * M_PI;
    while (virt_orientation < -M_PI) virt_orientation += 2.0 * M_PI;

    for (i = 0; i < swarm->config.num_agents && i < spec->num_agents; i++) {
        vec2d_t offset = vec2d_init(spec->offsets[2 * i],
                                    spec->offsets[2 * i + 1]);

        /* Desired velocity from virtual structure motion */
        vec2d_t virt_vel;
        double c = cos(virt_orientation);
        double s = sin(virt_orientation);
        /* v_des = v_center + omega x offset (cross product in 2D) */
        virt_vel.x = virtual_velocity.x - virtual_omega * (s * offset.x + c * offset.y);
        virt_vel.y = virtual_velocity.y + virtual_omega * (c * offset.x - s * offset.y);

        vec2d_t control = formation_virtual_structure_control(
            &swarm->agents[i], virtual_center, virt_orientation, offset);

        /* Add velocity feedforward */
        control = vec2d_add(control, vec2d_scale(virt_vel, 0.5));

        agent_update_double_integrator(&swarm->agents[i], control, dt);
    }

    swarm->step++;
    swarm->time += dt;
}

/* ===== Formation Evaluation (L6 Canonical Problems) ===== */

double formation_error(const swarm_state_t *swarm,
                       const formation_spec_t *spec) {
    /* Compute formation error after optimal rigid alignment.
     *
     * Uses Procrustes analysis: find optimal translation and
     * rotation to align actual positions to desired formation,
     * then compute residual RMS error.
     *
     * L6 Canonical Problem: Formation Accuracy Evaluation
     */
    int i;
    double cx = 0.0, cy = 0.0;
    double dcx = 0.0, dcy = 0.0;
    double rms_error = 0.0;

    if (swarm == NULL || spec == NULL) return 0.0;

    int n = (swarm->config.num_agents < spec->num_agents) ?
            swarm->config.num_agents : spec->num_agents;

    /* Center both configurations */
    for (i = 0; i < n; i++) {
        cx += swarm->agents[i].pos.x;
        cy += swarm->agents[i].pos.y;
        dcx += spec->offsets[2 * i];
        dcy += spec->offsets[2 * i + 1];
    }
    cx /= n; cy /= n;
    dcx /= n; dcy /= n;

    /* Compute optimal rotation angle via SVD of covariance */
    double sxx = 0.0, sxy = 0.0, syx = 0.0, syy = 0.0;
    for (i = 0; i < n; i++) {
        double ax = swarm->agents[i].pos.x - cx;
        double ay = swarm->agents[i].pos.y - cy;
        double bx = spec->offsets[2 * i] - dcx;
        double by = spec->offsets[2 * i + 1] - dcy;
        sxx += ax * bx; sxy += ax * by;
        syx += ay * bx; syy += ay * by;
    }

    /* Optimal rotation: theta = atan2(sxy - syx, sxx + syy) */
    double theta = atan2(sxy - syx, sxx + syy);
    double c = cos(theta), s = sin(theta);

    /* Compute RMS error after alignment */
    for (i = 0; i < n; i++) {
        double ax = swarm->agents[i].pos.x - cx;
        double ay = swarm->agents[i].pos.y - cy;
        double bx = spec->offsets[2 * i] - dcx;
        double by = spec->offsets[2 * i + 1] - dcy;
        /* Rotated desired */
        double rx = c * bx - s * by;
        double ry = s * bx + c * by;
        rms_error += (ax - rx) * (ax - rx) + (ay - ry) * (ay - ry);
    }

    return sqrt(rms_error / n);
}

int formation_is_rigid(const formation_spec_t *spec) {
    /* Check Laman's condition for generic rigidity in 2D.
     *
     * A framework with n >= 2 vertices is generically rigid in 2D iff:
     *   m = 2n - 3
     *   and every subset of k >= 2 vertices spans at most 2k - 3 edges.
     *
     * Here we check the edge count condition (necessary but not sufficient
     * without the subgraph check, which is NP-hard in general).
     */
    int n, m, i, j;

    if (spec == NULL) return 0;

    n = spec->num_agents;
    if (n < 2) return 0;

    /* Count non-zero distance constraints */
    m = 0;
    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            if (spec->distances[i * n + j] > 0.0) m++;
        }
    }

    /* Laman's edge count: m = 2n - 3 */
    return (m >= 2 * n - 3) ? 1 : 0;
}

/* ===== Formation Specification Helpers ===== */

void formation_spec_create_line(int num_agents, double spacing,
                                formation_spec_t *spec) {
    /* Create line formation: agents equally spaced along x-axis.
     *
     * Agent i at position (i * spacing, 0).
     */
    int i, j;

    if (spec == NULL || num_agents <= 0) return;

    spec->type = 0;  /* Displacement-based */
    spec->num_agents = num_agents;
    spec->leader_id = 0;
    spec->rigidity_rows = 0;
    spec->rigidity_matrix = NULL;

    spec->offsets = (double *)malloc(2 * num_agents * sizeof(double));
    spec->distances = (double *)calloc(num_agents * num_agents, sizeof(double));
    spec->bearings = NULL;

    for (i = 0; i < num_agents; i++) {
        spec->offsets[2 * i] = i * spacing - (num_agents - 1) * spacing / 2.0;
        spec->offsets[2 * i + 1] = 0.0;
    }

    /* Set distances */
    for (i = 0; i < num_agents; i++) {
        for (j = i + 1; j < num_agents; j++) {
            double d = fabs(spec->offsets[2 * i] - spec->offsets[2 * j]);
            spec->distances[i * num_agents + j] = d;
            spec->distances[j * num_agents + i] = d;
        }
    }
}

void formation_spec_create_v(int num_agents, double spacing, double angle,
                             formation_spec_t *spec) {
    /* Create V formation (like migrating birds).
     *
     * L7 Application: UAV V-formation for energy efficiency.
     *   Birds fly in V-formation to take advantage of upwash
     *   from the wingtip vortices of the bird ahead.
     *   studies show 10-14% energy savings.
     *
     * The V has two arms at equal angle from the forward direction.
     * Agent 0 is at the apex, agents alternating on left/right arms.
     */
    int i;

    if (spec == NULL || num_agents <= 0) return;

    spec->type = 0;
    spec->num_agents = num_agents;
    spec->leader_id = 0;
    spec->rigidity_rows = 0;
    spec->rigidity_matrix = NULL;

    spec->offsets = (double *)malloc(2 * num_agents * sizeof(double));
    spec->distances = (double *)calloc(num_agents * num_agents, sizeof(double));
    spec->bearings = NULL;

    /* Agent 0 at apex */
    spec->offsets[0] = 0.0;
    spec->offsets[1] = 0.0;

    /* Alternate agents on left and right arms */
    for (i = 1; i < num_agents; i++) {
        int arm_index = (i + 1) / 2;  /* 1,1,2,2,3,3,... */
        double dist = arm_index * spacing;
        int is_left = (i % 2 == 1);  /* Odd = left, even = right */
        double dir_angle = is_left ? angle : -angle;

        spec->offsets[2 * i] = -dist * cos(angle);
        spec->offsets[2 * i + 1] = dist * sin(dir_angle);
    }

    /* Compute distances */
    int j;
    for (i = 0; i < num_agents; i++) {
        for (j = i + 1; j < num_agents; j++) {
            double dx = spec->offsets[2 * i] - spec->offsets[2 * j];
            double dy = spec->offsets[2 * i + 1] - spec->offsets[2 * j + 1];
            double d = sqrt(dx * dx + dy * dy);
            spec->distances[i * num_agents + j] = d;
            spec->distances[j * num_agents + i] = d;
        }
    }
}

void formation_spec_create_circle(int num_agents, double radius,
                                  formation_spec_t *spec) {
    /* Create circular formation: agents equally spaced on circle. */
    int i, j;

    if (spec == NULL || num_agents <= 0) return;

    spec->type = 0;
    spec->num_agents = num_agents;
    spec->leader_id = 0;
    spec->rigidity_rows = 0;
    spec->rigidity_matrix = NULL;

    spec->offsets = (double *)malloc(2 * num_agents * sizeof(double));
    spec->distances = (double *)calloc(num_agents * num_agents, sizeof(double));
    spec->bearings = NULL;

    for (i = 0; i < num_agents; i++) {
        double angle = 2.0 * M_PI * i / num_agents;
        spec->offsets[2 * i] = radius * cos(angle);
        spec->offsets[2 * i + 1] = radius * sin(angle);
    }

    for (i = 0; i < num_agents; i++) {
        for (j = i + 1; j < num_agents; j++) {
            double dx = spec->offsets[2 * i] - spec->offsets[2 * j];
            double dy = spec->offsets[2 * i + 1] - spec->offsets[2 * j + 1];
            double d = sqrt(dx * dx + dy * dy);
            spec->distances[i * num_agents + j] = d;
            spec->distances[j * num_agents + i] = d;
        }
    }
}

void formation_spec_free(formation_spec_t *spec) {
    if (spec == NULL) return;
    if (spec->offsets) { free(spec->offsets); spec->offsets = NULL; }
    if (spec->distances) { free(spec->distances); spec->distances = NULL; }
    if (spec->bearings) { free(spec->bearings); spec->bearings = NULL; }
    if (spec->rigidity_matrix) { free(spec->rigidity_matrix); spec->rigidity_matrix = NULL; }
}
