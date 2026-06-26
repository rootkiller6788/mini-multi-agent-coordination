#ifndef GRAPH_COORDINATION_H
#define GRAPH_COORDINATION_H

#include "agent_graph.h"

/* ============================================================================
 * Graph-Based Coordination Primitives
 *
 * Higher-level coordination behaviors built on top of graph abstractions:
 * rendezvous, containment, flocking, coverage, and task allocation.
 *
 * References:
 *   Bullo, Cortés & Martínez, "Distributed Control of Robotic Networks" (2009)
 *   Leonard et al., "Collective Motion, Sensor Networks, and Ocean Sampling" (2007)
 *   Reynolds, "Flocks, Herds, and Schools: A Distributed Behavioral Model" (1987)
 *   Cortés et al., "Coverage Control for Mobile Sensing Networks" (2004)
 *   Ji & Egerstedt, "Distributed Coordination Control of Multiagent Systems" (2007)
 *   Lin, Morse & Anderson, "The Multi-Agent Rendezvous Problem" (2007)
 * ============================================================================ */

/* --- Rendezvous Types --- */

typedef enum {
    RENDEZVOUS_CENTROID = 0,    /* Meet at centroid of positions */
    RENDEZVOUS_LEADER = 1,      /* Meet at leader agent */
    RENDEZVOUS_CIRCUMCENTER = 2,/* Meet at circumcenter */
    RENDEZVOUS_MINMAX = 3,      /* Minimize maximum distance */
    RENDEZVOUS_OBSTACLE_AWARE = 4 /* Rendezvous avoiding obstacles */
} RendezvousType;

typedef struct {
    RendezvousType type;
    double convergence_rate;
    double meeting_point[3];
    double* trajectory;         /* Distance to meeting point over time */
    int trajectory_len;
    bool reached;
} RendezvousState;

/* --- Containment --- */

typedef struct {
    int n_leaders;              /* Number of leaders forming convex hull */
    int* leader_ids;            /* IDs of leader agents */
    double* leader_refs;        /* Reference trajectories [n_leaders * dim] */
    double convex_hull_area;    /* Area of containment region */
    bool agent_contained;       /* Per-agent containment status */
    double* containment_errors; /* Distance to convex hull per agent */
} ContainmentState;

/* --- Flocking Parameters (Reynolds Rules) --- */

typedef struct {
    /* Separation: steer away from nearby agents */
    double separation_weight;
    double separation_range;    /* Neighbor distance for separation */
    double separation_gain;     /* Strength of repulsion */

    /* Alignment: match velocity of neighbors */
    double alignment_weight;
    double alignment_range;
    double alignment_gain;

    /* Cohesion: move toward center of neighbors */
    double cohesion_weight;
    double cohesion_range;
    double cohesion_gain;

    /* Navigation: move toward goal */
    double navigation_weight;
    double goal[3];             /* Navigation goal position */

    /* Obstacle avoidance */
    double obstacle_weight;
    double obstacle_range;
    double* obstacles;          /* Obstacle positions [n_obs * dim] */
    int n_obstacles;

    /* Performance */
    double order_parameter;     /* 0 = random, 1 = perfectly aligned */
    double group_spread;        /* RMS distance from group center */
} FlockingParams;

/* --- Coverage Control (Voronoi-based on Graphs) --- */

typedef struct {
    double* voronoi_areas;      /* Area assigned per agent */
    double* voronoi_centroids;  /* Centroid of Voronoi cell per agent [dim] */
    double* density_function;   /* Spatial density (importance) per point */
    int n_density_points;
    double* density_positions;  /* [n_points * dim] */
    double lloyd_step_size;     /* Step size for Lloyd descent */
    double coverage_cost;       /* Locational optimization cost */
    int lloyd_iterations;       /* Lloyd algorithm iterations */
} CoverageState;

/* --- Target Tracking --- */

typedef struct {
    int n_targets;
    double* target_positions;   /* [n_targets * dim] */
    double* target_velocities;  /* [n_targets * dim] */
    int* target_assignments;    /* Agent -> target assignment */
    double* tracking_errors;    /* Distance to assigned target */
    double total_tracking_error;
} TrackingState;

/* --- Cooperative Transport --- */

typedef struct {
    double object_position[3];
    double object_orientation;
    double object_mass;
    int n_carriers;
    int* carrier_ids;
    double* grip_points;        /* [n_carriers * dim] relative grip pos */
    double* applied_forces;     /* [n_carriers * dim] */
    double resultant_force[3];
    double resultant_torque[3];
} TransportState;

/* --- Task Allocation on Graph --- */

typedef enum {
    TASK_ALLOC_CENTRALIZED = 0,
    TASK_ALLOC_CONSENSUS_BASED = 1,
    TASK_ALLOC_MARKET_BASED = 2,
    TASK_ALLOC_HUNGARIAN = 3,
    TASK_ALLOC_GREEDY = 4,
    TASK_ALLOC_AUCTION = 5
} TaskAllocMethod;

typedef struct {
    int task_id;
    double position[3];
    double priority;
    double time_window_start;
    double time_window_end;
    double required_energy;
    int required_agents;        /* >1 for multi-agent tasks */
    int agent_capability_mask;  /* Bitmask of required capabilities */
} CoordinationTaskDef;

typedef struct {
    TaskAllocMethod method;
    int n_tasks;
    CoordinationTaskDef* tasks;
    int* assignments;           /* [n_tasks] -> assigned agent ID (-1 = unassigned) */
    double** cost_matrix;       /* [n_agents][n_tasks] */
    double total_cost;
    double assignment_quality;  /* 0-1, 1 = optimal */
} TaskAllocation;

/* ============================================================================
 * API: Coordination Functions
 * ============================================================================ */

/* Rendezvous */
RendezvousState* rendezvous_create(RendezvousType type);
void rendezvous_free(RendezvousState* rv);
void rendezvous_update(RendezvousState* rv, AgentGraph* graph, double dt);
bool rendezvous_achieved(const RendezvousState* rv, double tol);
void rendezvous_centroid_law(AgentGraph* graph, double dt);
void rendezvous_circumcenter_law(AgentGraph* graph, double dt);

/* Containment */
ContainmentState* containment_create(int n_leaders, const int* leader_ids);
void containment_free(ContainmentState* ct);
void containment_set_leader_trajectory(ContainmentState* ct, int leader_idx,
                                        const double* trajectory, int len);
void containment_update(ContainmentState* ct, AgentGraph* graph, double dt);
bool containment_check(const ContainmentState* ct, int agent_id);
void containment_convex_hull(ContainmentState* ct, AgentGraph* graph);

/* Flocking */
FlockingParams* flocking_create(void);
void flocking_free(FlockingParams* fp);
void flocking_set_defaults(FlockingParams* fp);
void flocking_update(FlockingParams* fp, AgentGraph* graph, double dt);
void flocking_order_parameter(FlockingParams* fp, const AgentGraph* graph);
void flocking_vicsek_update(FlockingParams* fp, AgentGraph* graph,
                             double noise_amplitude, double dt);
void flocking_cucker_smale_update(FlockingParams* fp, AgentGraph* graph, double dt);
void flocking_olfati_saber_update(FlockingParams* fp, AgentGraph* graph, double dt);

/* Coverage control */
CoverageState* coverage_create(int n_agents, int dim);
void coverage_free(CoverageState* cv);
void coverage_set_density(CoverageState* cv, const double* positions,
                           const double* densities, int n);
void coverage_voronoi_partition(CoverageState* cv, AgentGraph* graph);
void coverage_lloyd_step(CoverageState* cv, AgentGraph* graph);
void coverage_lloyd_algorithm(CoverageState* cv, AgentGraph* graph,
                               int max_iter, double tol);
double coverage_locational_cost(const CoverageState* cv, const AgentGraph* graph);
void coverage_centroidal_voronoi(CoverageState* cv, AgentGraph* graph, double dt);

/* Target tracking */
TrackingState* tracking_create(int n_targets, int n_agents);
void tracking_free(TrackingState* ts);
void tracking_set_target(TrackingState* ts, int idx, double x, double y,
                          double vx, double vy);
void tracking_assign_nearest(TrackingState* ts, AgentGraph* graph);
void tracking_update(TrackingState* ts, AgentGraph* graph, double dt);
void tracking_kalman_predict(TrackingState* ts, AgentGraph* graph, double dt);

/* Cooperative transport */
TransportState* transport_create(double obj_mass, int n_carriers);
void transport_free(TransportState* ts);
void transport_set_grip_points(TransportState* ts, const double* points);
void transport_compute_wrench(TransportState* ts, AgentGraph* graph);
void transport_update(TransportState* ts, AgentGraph* graph, double dt);
void transport_cull_carriers(TransportState* ts, double max_load);

/* Task allocation */
TaskAllocation* task_alloc_create(int n_agents, int n_tasks, TaskAllocMethod method);
void task_alloc_free(TaskAllocation* ta);
void task_alloc_set_task(TaskAllocation* ta, int idx, double x, double y,
                          double priority, double energy);
void task_alloc_compute_costs(TaskAllocation* ta, AgentGraph* graph);
void task_alloc_solve_centralized(TaskAllocation* ta, AgentGraph* graph);
void task_alloc_solve_hungarian(TaskAllocation* ta);
void task_alloc_solve_greedy(TaskAllocation* ta);
void task_alloc_solve_auction(TaskAllocation* ta, AgentGraph* graph, double epsilon);
void task_alloc_solve_consensus(TaskAllocation* ta, AgentGraph* graph, int max_iter);

/* Utilities */
void coord_graph_print_pose_summary(const AgentGraph* graph);
void coord_graph_print_task_assignments(const TaskAllocation* ta);

#endif /* GRAPH_COORDINATION_H */