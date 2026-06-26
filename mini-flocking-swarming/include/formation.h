#ifndef FORMATION_H
#define FORMATION_H

/**
 * mini-flocking-swarming: Formation Control (L5 Algorithms, L7 Applications)
 *
 * Formation control methods for multi-agent systems:
 *   - Displacement-based: agents maintain relative position offsets
 *   - Distance-based: maintain inter-agent distances (rigid formations)
 *   - Bearing-based: maintain bearing vectors between agents
 *   - Virtual structure: agents track positions on a virtual rigid body
 *
 * References:
 *   Oh, Park, Ahn (2015) "A survey of multi-agent formation control" Automatica
 *   Fax & Murray (2004) "Information flow and cooperative control"
 *   Krick, Broucke, Francis (2009) "Stabilization of infinitesimally rigid formations"
 *
 * Course Mapping:
 *   MIT 6.832 - Formation flight and cooperative manipulation
 *   Stanford AA278 - Formation control architectures
 *   Caltech CS 154 - Distributed formation algorithms
 */

#include "agent.h"

/**
 * struct formation_spec - Desired formation specification
 * @type: 0=displacement, 1=distance, 2=bearing, 3=virtual_structure
 * @num_agents: Number of agents in formation
 * @offsets: Flattened array of relative position offsets (num_agents * 2 for 2D)
 * @distances: Flattened distance matrix (N x N, symmetric)
 * @bearings: Flattened bearing matrix (N x N * 2, bearing_x, bearing_y per entry)
 * @leader_id: ID of leader agent (-1 if leaderless)
 * @rigidity_matrix: Rigidity matrix for distance-based formation (M x 2N)
 * @rigidity_rows: Number of edges in rigidity framework
 */
typedef struct {
    int type;
    int num_agents;
    double *offsets;
    double *distances;
    double *bearings;
    int leader_id;
    double *rigidity_matrix;
    int rigidity_rows;
} formation_spec_t;

/* ===== Displacement-Based Formation (L5 Algorithms) ===== */

/**
 * formation_displacement_control - Displacement-based formation control
 * @agent: Agent being controlled
 * @agents: All agents in formation
 * @spec: Formation specification
 * @neighbors: Agent's neighborhood
 * @returns: Control input for this agent
 *
 * Control law:
 *   u_i = -sum_{j in N_i} [(x_i - x_j) - (d_i - d_j)]
 * where d_i, d_j are desired positions in formation shape.
 *
 * This is equivalent to consensus on the displaced state x_i - d_i.
 * The formation center can drift freely (translational invariance).
 */
vec2d_t formation_displacement_control(const agent_state_t *agent,
                                       const agent_state_t *agents,
                                       const formation_spec_t *spec,
                                       const agent_neighborhood_t *neighbors);

/**
 * formation_displacement_step - Apply displacement-based formation to swarm
 * @swarm: Swarm state
 * @spec: Formation specification
 * @dt: Time step
 *
 * All agents compute displacement-based control and update.
 * The formation converges to the desired shape at a consensus point.
 */
void formation_displacement_step(swarm_state_t *swarm,
                                 const formation_spec_t *spec,
                                 double dt);

/* ===== Distance-Based Formation (L5 Algorithms) ===== */

/**
 * formation_distance_control - Distance-based rigid formation control
 * @agent_index: Index of agent being controlled
 * @swarm: Swarm state
 * @spec: Formation specification with distance constraints
 * @returns: Control input
 *
 * Control law (gradient descent on distance error):
 *   u_i = -sum_{j in N_i} (||x_i - x_j||^2 - d_ij^2) * (x_i - x_j)
 * where d_ij are desired inter-agent distances.
 *
 * Theorem (Krick et al. 2009):
 *   If the desired formation is infinitesimally rigid and the graph
 *   is connected, this controller locally exponentially stabilizes
 *   the formation (up to translation and rotation).
 */
vec2d_t formation_distance_control(int agent_index,
                                   const swarm_state_t *swarm,
                                   const formation_spec_t *spec);

/**
 * formation_distance_step - Apply distance-based formation control
 * @swarm: Swarm state
 * @spec: Formation specification
 * @dt: Time step
 */
void formation_distance_step(swarm_state_t *swarm,
                             const formation_spec_t *spec,
                             double dt);

/* ===== Virtual Structure Formation (L5 Algorithms) ===== */

/**
 * formation_virtual_structure_control - Virtual structure control
 * @agent: Agent state
 * @virtual_center: Center of virtual structure
 * @virtual_orientation: Orientation of virtual structure (radians)
 * @desired_offset: Desired offset from virtual center (in body frame)
 * @returns: Control input
 *
 * The virtual structure is a rigid body with center x_c and orientation theta.
 * Each agent tracks: x_i^desired = x_c + R(theta) * offset_i
 *
 * Control: u_i = -k_p * (x_i - x_i^desired) - k_d * (v_i - v_i^desired)
 */
vec2d_t formation_virtual_structure_control(const agent_state_t *agent,
                                            vec2d_t virtual_center,
                                            double virtual_orientation,
                                            vec2d_t desired_offset);

/**
 * formation_virtual_structure_step - Apply virtual structure to swarm
 * @swarm: Swarm state
 * @spec: Formation specification (offsets define shape)
 * @virtual_center: Center of virtual structure
 * @virtual_velocity: Velocity of virtual structure center
 * @virtual_omega: Angular velocity of virtual structure
 * @dt: Time step
 *
 * L7 Application: UAV formation flight - agents maintain formation
 *   while the virtual structure follows a trajectory.
 */
void formation_virtual_structure_step(swarm_state_t *swarm,
                                      const formation_spec_t *spec,
                                      vec2d_t virtual_center,
                                      vec2d_t virtual_velocity,
                                      double virtual_omega,
                                      double dt);

/* ===== Formation Evaluation (L6 Canonical Problems) ===== */

/**
 * formation_error - Compute formation error relative to desired shape
 * @swarm: Current swarm state
 * @spec: Desired formation specification
 * @returns: Root-mean-square position error after optimal alignment
 *
 * L6 Canonical Problem: Formation Accuracy Evaluation
 * Aligns formation (translation+rotation) to minimize RMS error,
 * then returns the minimal error. Uses Procrustes alignment.
 */
double formation_error(const swarm_state_t *swarm,
                       const formation_spec_t *spec);

/**
 * formation_is_rigid - Check if distance constraints define a rigid formation
 * @spec: Formation specification
 * @returns: 1 if rigid, 0 if flexible
 *
 * A formation with N agents in 2D is rigid if it has at least 2N-3
 * independent distance constraints (Laman's condition for generic rigidity).
 */
int formation_is_rigid(const formation_spec_t *spec);

/**
 * formation_spec_create_line - Create line formation specification
 * @num_agents: Number of agents
 * @spacing: Distance between adjacent agents
 * @spec: Output specification
 */
void formation_spec_create_line(int num_agents, double spacing,
                                formation_spec_t *spec);

/**
 * formation_spec_create_v - Create V formation specification
 * @num_agents: Number of agents
 * @spacing: Distance between adjacent agents
 * @angle: V opening angle (radians)
 * @spec: Output specification
 *
 * L7 Application: UAV V-formation for energy efficiency (like migrating birds)
 */
void formation_spec_create_v(int num_agents, double spacing, double angle,
                             formation_spec_t *spec);

/**
 * formation_spec_create_circle - Create circular formation
 * @num_agents: Number of agents
 * @radius: Circle radius
 * @spec: Output specification
 */
void formation_spec_create_circle(int num_agents, double radius,
                                  formation_spec_t *spec);

/**
 * formation_spec_free - Free formation specification memory
 */
void formation_spec_free(formation_spec_t *spec);

#endif /* FORMATION_H */
