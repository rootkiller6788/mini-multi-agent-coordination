#ifndef AGENT_GRAPH_H
#define AGENT_GRAPH_H

#include <stdbool.h>
#include <stddef.h>

/* ============================================================================
 * Agent Graph: Multi-Agent Systems as Graph Structures
 *
 * Foundational references:
 *   Mesbahi & Egerstedt, "Graph Theoretic Methods in Multiagent Networks" (2010)
 *   Ren & Beard, "Distributed Consensus in Multi-vehicle Cooperative Control" (2008)
 *   Bullo, Cortés & Martínez, "Distributed Control of Robotic Networks" (2009)
 *   Godsil & Royle, "Algebraic Graph Theory" (2001)
 *   Chung, "Spectral Graph Theory" (1997)
 *   Olfati-Saber, Fax & Murray, "Consensus and Cooperation" (2007)
 * ============================================================================ */

typedef enum {
    AGENT_STATIC = 0,
    AGENT_HOLONOMIC = 1,
    AGENT_NONHOLONOMIC = 2,
    AGENT_LEADER = 3,
    AGENT_FOLLOWER = 4,
    AGENT_VIRTUAL = 5
} AgentType;

typedef enum {
    AGENT_IDLE = 0,
    AGENT_MOVING = 1,
    AGENT_CONSENSUS = 2,
    AGENT_FORMATION = 3,
    AGENT_COVERAGE = 4,
    AGENT_EXPLORING = 5,
    AGENT_RENDEZVOUS = 6,
    AGENT_FLOCKING = 7
} AgentState;

typedef enum {
    COORD_CONSENSUS = 0,
    COORD_FORMATION = 1,
    COORD_RENDEZVOUS = 2,
    COORD_COVERAGE = 3,
    COORD_FLOCKING = 4,
    COORD_CONTAINMENT = 5,
    COORD_TARGET_TRACKING = 6,
    COORD_TRANSPORT = 7
} CoordinationTask;

typedef enum {
    TOPO_UNDIRECTED = 0,
    TOPO_DIRECTED = 1,
    TOPO_BIDIRECTIONAL = 2,
    TOPO_SWITCHING = 3,
    TOPO_PROXIMITY = 4,
    TOPO_DELAUNAY = 5,
    TOPO_GABRIEL = 6,
    TOPO_RNG = 7
} GraphTopology;

typedef enum {
    CONN_STRONGLY = 0,
    CONN_WEAKLY = 1,
    CONN_ROOTED_OUT = 2,
    CONN_ROOTED_IN = 3
} ConnectivityType;

typedef struct {
    double x, y;
    double theta;
    double v;
    double omega;
} AgentPose2D;

typedef struct {
    double x, y, z;
    double roll, pitch, yaw;
    double vx, vy, vz;
    double wx, wy, wz;
} AgentPose3D;

typedef struct {
    int id;
    char* label;
    AgentType type;
    AgentState state;
    CoordinationTask task;
    AgentPose2D pose_2d;
    AgentPose3D pose_3d;
    bool use_3d;
    double comm_range;
    double comm_bandwidth;
    double comm_noise;
    double sense_range;
    double sense_accuracy;
    double max_velocity;
    double max_angular;
    double mass;
    double drag_coeff;
    double control_u[3];
    double* control_history;
    int history_len;
    int history_cap;
    double info_state;
    double* info_vector;
    int info_dim;
    double consensus_error;
    double formation_error;
    double energy_level;
    double energy_consumption;
    double computational_load;
    bool is_articulation;
    bool is_bridge_node;
    int component_id;
    double betweenness;
    double eigen_centrality;
    double closeness;
    double degree_centrality;
} GraphAgent;

typedef struct {
    int from_id;
    int to_id;
    double weight;
    double distance;
    double quality;
    double delay_ms;
    double capacity;
    bool is_active;
    bool is_intermittent;
    double reliability;
} AgentEdge;

typedef struct {
    GraphAgent* agents;
    int n_agents;
    int agent_capacity;
    AgentEdge* edges;
    int n_edges;
    int edge_capacity;
    GraphTopology topology;
    ConnectivityType conn_type;
    double** adjacency;
    double** laplacian;
    int** incidence_rows;
    int** incidence_cols;
    double* incidence_vals;
    int incidence_nz;
    double* degrees;
    double lambda2;
    double lambda_max;
    double spectral_radius;
    double* fiedler_vector;
    double effective_resistance_avg;
    double avg_degree;
    double density;
    int diameter;
    double avg_path_length;
    double clustering_coeff;
    double assortativity;
    double modularity;
    int n_components;
    int* component_map;
    double formation_rigidity;
    double controllability;
    double synchronizability;
    double convergence_rate;
    double robustness;
    bool is_directed;
    bool is_weighted;
    bool is_time_varying;
    int dimension;
    double time_step;
    double current_time;
} AgentGraph;

/* Agent lifecycle */
GraphAgent* agent_create(int id, const char* label, AgentType type);
void agent_free(GraphAgent* agent);
void agent_set_pose_2d(GraphAgent* agent, double x, double y, double theta);
void agent_set_pose_3d(GraphAgent* agent, double x, double y, double z,
                       double roll, double pitch, double yaw);
void agent_set_info_state(GraphAgent* agent, double value);
void agent_set_info_vector(GraphAgent* agent, const double* vec, int dim);
void agent_update_energy(GraphAgent* agent, double dt);

/* Agent dynamics */
void agent_integrate_euler(GraphAgent* agent, double dt);
void agent_integrate_rk4(GraphAgent* agent, double dt);
void agent_apply_control(GraphAgent* agent, const double* u, int dim);
double agent_distance_to(const GraphAgent* a, const GraphAgent* b);
double agent_bearing_to(const GraphAgent* a, const GraphAgent* b);
bool agent_within_comm_range(const GraphAgent* a, const GraphAgent* b);
bool agent_within_sense_range(const GraphAgent* a, const GraphAgent* b);

/* Agent graph lifecycle */
AgentGraph* agent_graph_create(int capacity, GraphTopology topo, int dim);
void agent_graph_free(AgentGraph* graph);
int agent_graph_add_agent(AgentGraph* graph, const char* label, AgentType type,
                          double x, double y);
int agent_graph_add_edge(AgentGraph* graph, int from, int to, double weight);
void agent_graph_remove_edge(AgentGraph* graph, int from, int to);
void agent_graph_clear_edges(AgentGraph* graph);

/* Topology construction */
void agent_graph_build_proximity(AgentGraph* graph, double range);
void agent_graph_build_delaunay(AgentGraph* graph);
void agent_graph_build_gabriel(AgentGraph* graph);
void agent_graph_build_rng(AgentGraph* graph);
void agent_graph_build_complete(AgentGraph* graph);
void agent_graph_build_ring(AgentGraph* graph);
void agent_graph_build_star(AgentGraph* graph, int center_id);
void agent_graph_build_line(AgentGraph* graph);
void agent_graph_build_random_geometric(AgentGraph* graph, double radius, int seed);
void agent_graph_build_small_world(AgentGraph* graph, int k_nearest, double p_rewire, int seed);
void agent_graph_build_scale_free(AgentGraph* graph, int m0, int m, int seed);

/* Graph matrices */
void agent_graph_build_adjacency(AgentGraph* graph);
void agent_graph_build_laplacian(AgentGraph* graph);
void agent_graph_build_incidence(AgentGraph* graph);
void agent_graph_build_degree(AgentGraph* graph);

/* Graph analysis */
void agent_graph_compute_metrics(AgentGraph* graph);
void agent_graph_compute_centrality(AgentGraph* graph);
void agent_graph_detect_components(AgentGraph* graph);
void agent_graph_find_articulation_points(AgentGraph* graph);
bool agent_graph_is_connected(AgentGraph* graph);
bool agent_graph_is_strongly_connected(AgentGraph* graph);
bool agent_graph_has_spanning_tree(AgentGraph* graph);
int agent_graph_diameter(AgentGraph* graph);
double agent_graph_average_path_length(AgentGraph* graph);

/* Spectral analysis */
void agent_graph_compute_spectral(AgentGraph* graph);
double agent_graph_algebraic_connectivity(AgentGraph* graph);
double agent_graph_spectral_radius(AgentGraph* graph);
double agent_graph_effective_resistance(AgentGraph* graph, int i, int j);
void agent_graph_fiedler_vector(AgentGraph* graph, double* out);
double agent_graph_natural_connectivity(AgentGraph* graph);
double agent_graph_spanning_tree_count(AgentGraph* graph);

/* Graph operations */
AgentGraph* agent_graph_subgraph(const AgentGraph* graph, const int* agent_ids, int n);
AgentGraph* agent_graph_complement(const AgentGraph* graph);
AgentGraph* agent_graph_line_graph(const AgentGraph* graph);
void agent_graph_union(AgentGraph* result, const AgentGraph* a, const AgentGraph* b);
void agent_graph_intersection(AgentGraph* result, const AgentGraph* a, const AgentGraph* b);
void agent_graph_cartesian_product(AgentGraph* result, const AgentGraph* a, const AgentGraph* b);

/* Utility */
void agent_graph_print(const AgentGraph* graph);
void agent_graph_print_agent(const GraphAgent* agent);
void agent_graph_export_gml(const AgentGraph* graph, const char* filename);
void agent_graph_export_csv(const AgentGraph* graph, const char* filename);

#endif /* AGENT_GRAPH_H */