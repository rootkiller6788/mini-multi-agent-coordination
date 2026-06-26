#ifndef COVERAGE_MULTI_AGENT_H
#define COVERAGE_MULTI_AGENT_H

#include "coverage_core.h"
#include "coverage_lloyd.h"

/* ============================================================================
 * Multi-Agent Coverage Control — Distributed Deployment and Coordination
 *
 * The core problem: deploy n mobile sensing agents in a domain Ω so that
 * they collectively provide optimal coverage according to density φ(q).
 *
 * Key references:
 *   Cortés, Martínez, Bullo (2004) "Spatially-distributed coverage
 *     optimization and control with limited-range interactions"
 *   Schwager, Rus, Slotine (2009) "Decentralized adaptive coverage
 *     control for networked robots"
 *   Bullo, Cortés, Martínez (2009) "Distributed Control of Robotic
 *     Networks" — Princeton University Press
 *   Mesbahi, Egerstedt (2010) "Graph Theoretic Methods in Multiagent
 *     Networks" — Princeton University Press
 * ============================================================================ */

/* --- L1: Agent Deployment Strategies --- */

typedef enum {
    DEPLOY_RANDOM = 0,          /* Random initial positions */
    DEPLOY_GRID = 1,            /* Regular grid initialization */
    DEPLOY_HALTON = 2,          /* Low-discrepancy Halton sequence */
    DEPLOY_BOUNDARY = 3,        /* Along domain boundary */
    DEPLOY_EXPLORATORY = 4,     /* Max dispersion (Furthest Point Sampling) */
    DEPLOY_FROM_FILE = 5        /* Load from configuration file */
} DeploymentStrategy;

/** Multi-agent coverage system */
typedef struct {
    int n_agents;                /* Number of agents */
    CoverageAgent* agents;       /* Agent array */
    CoverageDomain* domain;      /* Coverage domain */
    VoronoiCell* cells;          /* Voronoi cells (n_agents entries) */
    LocationalProblem problem;   /* Optimization problem instance */
    LloydConfig lloyd_config;    /* Lloyd algorithm settings */
    ConvergenceDiagnostics diag; /* Latest convergence diagnostics */
    
    /* Communication graph */
    int* adjacency;              /* Adjacency matrix (n×n, flattened) */
    double comm_radius;          /* Maximum communication range */
    
    /* Performance metrics */
    double coverage_ratio;       /* Fraction of domain covered */
    double energy_efficiency;    /* Cost per unit area */
    double load_balance;         /* Fairness of coverage distribution */
    double response_time;        /* Average time to respond to event */
    
    /* Runtime state */
    bool initialized;
    int step_count;
    double total_elapsed_time;
} MultiAgentCoverage;

/* --- L2: Agent Dynamics --- */

/** Single integrator dynamics: ṗ_i = u_i */
typedef struct {
    double velocity_max;         /* Maximum speed */
    double acceleration_max;     /* Maximum acceleration */
    bool first_order;            /* true: single integrator, false: double */
} AgentDynamics;

/** Double integrator dynamics: ṗ_i = v_i, v̇_i = u_i */
void agent_double_integrator_step(CoverageAgent* agent,
                                    double ux, double uy,
                                    double dt, double vel_max);

/** Unicycle dynamics: ẋ = v cos θ, ẏ = v sin θ, θ̇ = ω */
void agent_unicycle_step(CoverageAgent* agent,
                           double v, double omega, double dt,
                           double vel_max, double omega_max);

/** Coverage control law (Lloyd gradient descent):
 *  u_i = -k_p · Mass(V_i) · (p_i - C_{V_i})
 *  Guarantees monotonic decrease of H under single integrator dynamics.
 *  Theorem (Cortés et al., 2004): asymptotically stable to CVT. */
void coverage_control_law(CoverageAgent* agent, VoronoiCell* cell,
                           double gain, double dt);

/** Coverage control law with collision avoidance:
 *  u_i = coverage_gradient + repulsion_potential
 *  Repulsion: U_rep = Σ_{j} K_rep / ||p_i - p_j||² for ||p_i-p_j|| < d_rep */
void coverage_control_law_with_collision(CoverageAgent* agent,
                                           VoronoiCell* cell,
                                           CoverageAgent* all_agents,
                                           int n_agents,
                                           double gain, double rep_gain,
                                           double rep_dist, double dt);

/* --- Multi-Agent System API --- */

MultiAgentCoverage* mac_create(int n_agents, CoverageDomain* domain);
void mac_free(MultiAgentCoverage* mac);
void mac_deploy(MultiAgentCoverage* mac, DeploymentStrategy strategy);
void mac_set_lloyd_config(MultiAgentCoverage* mac, LloydConfig config);
void mac_set_communication_radius(MultiAgentCoverage* mac, double radius);
ConvergenceDiagnostics mac_run_lloyd(MultiAgentCoverage* mac);
ConvergenceDiagnostics mac_run_distributed(MultiAgentCoverage* mac);
ConvergenceDiagnostics mac_run_weighted(MultiAgentCoverage* mac);
void mac_step(MultiAgentCoverage* mac, double dt);
void mac_print(MultiAgentCoverage* mac);

/* --- L3: Communication Graph --- */

/** Build communication graph: edge(i,j) iff ||p_i - p_j|| ≤ comm_radius */
void mac_build_comm_graph(MultiAgentCoverage* mac);

/** Check if communication graph is connected */
bool mac_comm_graph_connected(MultiAgentCoverage* mac);

/** Compute algebraic connectivity λ₂ (Fiedler eigenvalue) */
double mac_algebraic_connectivity(MultiAgentCoverage* mac);

/** Find k-hop neighbors of an agent */
int mac_khop_neighbors(MultiAgentCoverage* mac, int agent_id, int k,
                        int* neighbor_ids, int capacity);

/** Compute degree centrality for each agent */
void mac_degree_centrality(MultiAgentCoverage* mac, double* centrality);

/* --- L4: Performance Metrics --- */

/** Coverage ratio: fraction of domain within sensing radius of any agent */
double mac_coverage_ratio(MultiAgentCoverage* mac);

/** Worst-case coverage gap: max distance from any domain point to nearest agent */
double mac_max_coverage_gap(MultiAgentCoverage* mac, int grid_n);

/** Load balance (Jain's fairness index over cell masses):
 *  F = (Σ m_i)² / (n · Σ m_i²),  F ∈ [1/n, 1] */
double mac_load_balance(MultiAgentCoverage* mac);

/** Energy efficiency: total cost per unit area covered */
double mac_energy_efficiency(MultiAgentCoverage* mac);

/** Coverage redundancy: average number of agents covering each point
 *  (points covered by k agents contribute k to redundancy average) */
double mac_coverage_redundancy(MultiAgentCoverage* mac, int grid_n);

/** Compute all performance metrics at once */
void mac_compute_all_metrics(MultiAgentCoverage* mac);

/* --- L5: Heterogeneous Agents --- */

/** Assign heterogeneous sensing radii based on agent capabilities */
void mac_assign_heterogeneous_radii(MultiAgentCoverage* mac, double* radii);

/** Weight agents by their sensing quality for weighted coverage */
void mac_set_agent_weights(MultiAgentCoverage* mac, double* weights);

/** Allocate agents to high-density regions proportional to mass */
void mac_allocate_by_density_mass(MultiAgentCoverage* mac);

/** Dynamic re-allocation: agents move to under-covered regions */
void mac_dynamic_reallocation(MultiAgentCoverage* mac, double gain, double dt);

/* --- L6: Event-Driven Coverage --- */

/** Event type for event-driven coverage adaptation */
typedef struct {
    int id;
    double x, y;
    double time;
    double priority;             /* Higher priority → more urgent */
    double duration;             /* How long agent needed at event location */
    bool resolved;
} CoverageEvent;

/** Assign nearest available agents to event locations
 *  Returns number of agents assigned */
int mac_assign_to_events(MultiAgentCoverage* mac,
                          CoverageEvent* events, int n_events);

/** Resume coverage after events resolved */
void mac_resume_coverage(MultiAgentCoverage* mac);

/* --- L7: Application-Specific Coverage --- */

/** Environmental monitoring: deploy agents to track pollution plume */
void mac_monitor_plume(MultiAgentCoverage* mac,
                         double plume_x, double plume_y,
                         double plume_dir_x, double plume_dir_y,
                         double spread_rate, double dt);

/** Surveillance mode: maximize worst-case detection probability */
void mac_surveillance_patrol(MultiAgentCoverage* mac,
                               double* intrusion_prob, int nx, int ny,
                               double dt);

/** Search and rescue: expand search from last known position */
void mac_search_and_rescue(MultiAgentCoverage* mac,
                             double target_x, double target_y,
                             double uncertainty_radius,
                             double time_elapsed, double dt);

/** Wildfire monitoring: agents track fire perimeter */
void mac_wildfire_monitor(MultiAgentCoverage* mac,
                            double fire_x, double fire_y,
                            double fire_radius, double wind_dir_x,
                            double wind_dir_y, double spread_speed,
                            double dt);

/* --- L8: Advanced Topics --- */

/** Time-varying density adaptation using consensus-based estimation */
void mac_time_varying_density_update(MultiAgentCoverage* mac,
                                       double* new_density_field,
                                       int nx, int ny);

/** Coverage under communication constraints: maintain connectivity
 *  while optimizing coverage. Uses potential field approach. */
void mac_coverage_with_connectivity(MultiAgentCoverage* mac,
                                      double coverage_gain,
                                      double connectivity_gain,
                                      double dt);

/** Coverage of non-convex domains using geodesic Voronoi tessellation
 *  approximated via visibility graph. */
void mac_nonconvex_coverage(MultiAgentCoverage* mac,
                              double* obstacles_x, double* obstacles_y,
                              int n_obstacles, double dt);

/** Energy-aware coverage: agents return to charging stations when low */
void mac_energy_aware_coverage(MultiAgentCoverage* mac,
                                 double* charge_stations_x,
                                 double* charge_stations_y,
                                 int n_stations,
                                 double low_battery_threshold,
                                 double dt);

/** Information-guided coverage: maximize mutual information between
 *  agent positions and density field using Gaussian Process regression */
void mac_information_guided_coverage(MultiAgentCoverage* mac,
                                       double* gp_hyperparams,
                                       double dt);

/** Coverage with area constraints (each agent has limited coverage area) */
void mac_area_constrained_coverage(MultiAgentCoverage* mac,
                                     double* max_areas, double dt);

/* --- Utility --- */

/** Export agent positions to CSV file */
void mac_export_positions(MultiAgentCoverage* mac, const char* filename);

/** Import agent positions from CSV file */
int mac_import_positions(MultiAgentCoverage* mac, const char* filename);

/** Compute Voronoi cell areas for all agents */
void mac_compute_cell_areas(MultiAgentCoverage* mac);

/** Print performance report */
void mac_print_report(MultiAgentCoverage* mac);

#endif
