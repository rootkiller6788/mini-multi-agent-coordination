#ifndef DIST_OPT_TOPOLOGY_H
#define DIST_OPT_TOPOLOGY_H

#include "dist_opt_core.h"

/* ============================================================================
 * Network Topology for Distributed Optimization
 *
 * The communication graph determines the convergence speed and feasibility
 * of distributed algorithms. This module provides graph generation,
 * analysis, and topology optimization tools.
 *
 * Key references:
 *   Chung (1997) - Spectral Graph Theory
 *   Godsil & Royle (2001) - Algebraic Graph Theory
 *   Olfati-Saber & Murray (2004) - Consensus in Networks
 *   Xiao & Boyd (2004) - Fastest Mixing Markov Chain on a Graph
 *   Diestel (2017) - Graph Theory (5th ed.)
 * ============================================================================ */

/* --- Graph Topology Types --- */

typedef enum {
    TOPO_COMPLETE,            /* Complete graph K_n */
    TOPO_CYCLE,               /* Cycle graph C_n */
    TOPO_PATH,                 /* Path graph P_n */
    TOPO_STAR,                /* Star graph S_n */
    TOPO_GRID_2D,             /* 2D grid / mesh */
    TOPO_GRID_3D,             /* 3D grid / mesh */
    TOPO_TORUS_2D,            /* 2D torus (wraparound grid) */
    TOPO_RANDOM_ERDOS_RENYI,  /* Erdos-Renyi random graph G(n,p) */
    TOPO_RANDOM_GEOMETRIC,    /* Random geometric graph */
    TOPO_SMALL_WORLD,         /* Watts-Strogatz small-world */
    TOPO_SCALE_FREE,          /* Barabasi-Albert preferential attachment */
    TOPO_TREE,                /* Random tree */
    TOPO_BIPARTITE,           /* Complete bipartite K_{m,n} */
    TOPO_CUSTOM               /* User-provided adjacency */
} TopologyType;

/* --- Graph Metrics --- */

typedef struct {
    double algebraic_connectivity;   /* lambda_2 (Fiedler eigenvalue) */
    double spectral_radius;          /* lambda_max of adjacency */
    double spectral_gap;             /* 1 - lambda_2(W) for mixing */
    double average_path_length;
    double diameter;
    double clustering_coefficient;
    double degree_assortativity;
    double max_degree;
    double min_degree;
    double avg_degree;
    double edge_density;
    double mixing_time_bound;        /* Upper bound on mixing time */
    int    n_nodes;
    int    n_edges;
    bool   is_connected;
    bool   is_bipartite;
    int    n_connected_components;
} GraphMetrics;

/* --- Topology Generator --- */

typedef struct {
    TopologyType type;

    /* Generation parameters */
    int    n_nodes;
    int    n_edges;
    double param1;    /* Meaning depends on topology type */
    double param2;
    int    seed;

    /* Output */
    DOMatrix* adjacency;
    DOMatrix* laplacian;
    DOMatrix* degree_matrix;
    DOMatrix* incidence_matrix;
    GraphMetrics metrics;

    /* Node positions (for geometric/visualization) */
    double* node_positions;  /* 2*n_nodes array (x,y coords) */
} TopologyGenerator;

/* --- Create / Generate --- */

TopologyGenerator* topology_create(TopologyType type, int n_nodes);
void               topology_free(TopologyGenerator* topo);

/* Generate adjacency and Laplacian matrices for the specified topology */
void topology_generate(TopologyGenerator* topo);

/* --- Specific Topology Generators --- */

/* Complete graph K_n */
DOMatrix* topology_complete(int n);

/* Cycle graph C_n */
DOMatrix* topology_cycle(int n);

/* Path graph P_n */
DOMatrix* topology_path(int n);

/* Star graph with center at node 0 */
DOMatrix* topology_star(int n);

/* 2D grid with dimensions rows x cols */
DOMatrix* topology_grid_2d(int rows, int cols);

/* 2D torus (grid with periodic boundaries) */
DOMatrix* topology_torus_2d(int rows, int cols);

/* Erdos-Renyi G(n, p) random graph */
DOMatrix* topology_erdos_renyi(int n, double p, int seed);

/* Random geometric graph: connect if distance < radius */
DOMatrix* topology_random_geometric(int n, double radius, int seed);

/* Watts-Strogatz small-world (rewire with probability p) */
DOMatrix* topology_small_world(int n, int k_neighbors, double p_rewire,
                                int seed);
/* Barabasi-Albert scale-free (m edges per new node) */
DOMatrix* topology_scale_free(int n, int m_edges_per_node, int seed);

/* Complete bipartite K_{m,n} */
DOMatrix* topology_bipartite(int m, int n);

/* Random spanning tree */
DOMatrix* topology_random_tree(int n, int seed);

/* --- Laplacian Operations --- */

/* Compute graph Laplacian from adjacency: L = D - A */
DOMatrix* topology_laplacian_from_adjacency(const DOMatrix* adj);

/* Compute normalized Laplacian: L_norm = D^{-1/2} L D^{-1/2} */
DOMatrix* topology_normalized_laplacian(const DOMatrix* adj);

/* Compute signless Laplacian: Q = D + A */
DOMatrix* topology_signless_laplacian(const DOMatrix* adj);

/* --- Graph Metrics Computation --- */

GraphMetrics* topology_compute_metrics(const DOMatrix* adj);
void          topology_free_metrics(GraphMetrics* m);
void          topology_print_metrics(const GraphMetrics* m);

/* --- Connectivity Analysis --- */

bool topology_is_connected(const DOMatrix* adj);
int  topology_connected_components(const DOMatrix* adj, int** component_map);
int* topology_bfs_distances(const DOMatrix* adj, int source);
void topology_shortest_paths(const DOMatrix* adj, DOMatrix* distances);

/* --- Spectral Analysis --- */

/* Compute k eigenvalues via power iteration / Lanczos */
void topology_eigenvalues(const DOMatrix* L, int k, double* eigenvalues);

/* Compute algebraic connectivity lambda_2 via inverse power method */
double topology_algebraic_connectivity(const DOMatrix* L);

/* Compute Fiedler vector (eigenvector of lambda_2) */
void topology_fiedler_vector(const DOMatrix* L, DOVector* fiedler);

/* Compute spectral radius via power iteration */
double topology_spectral_radius(const DOMatrix* A);

/* --- Communication Weight Design --- */

/* Metropolis-Hastings weights for fast consensus */
DOMatrix* topology_metropolis_weights(const DOMatrix* adj);

/* Optimal symmetric weights (Xiao & Boyd 2004) via SDP relaxation */
DOMatrix* topology_optimal_symmetric_weights(const DOMatrix* adj);

/* Maximum degree weights */
DOMatrix* topology_max_degree_weights(const DOMatrix* adj);

/* Local degree weights: w_ij = 1/max(d_i, d_j) */
DOMatrix* topology_local_degree_weights(const DOMatrix* adj);

/* --- Resilience Analysis --- */

/* Compute edge-connectivity (min cut) */
int topology_edge_connectivity(const DOMatrix* adj);

/* Compute vertex-connectivity */
int topology_vertex_connectivity(const DOMatrix* adj);

/* Find articulation points */
int* topology_articulation_points(const DOMatrix* adj, int* n_points);

/* Simulate random node failures: fraction of nodes removed */
void topology_random_node_failure(DOMatrix* adj, double fraction, int seed);

/* Simulate targeted attack: remove highest-degree nodes */
void topology_targeted_attack(DOMatrix* adj, int n_remove);

/* Largest connected component after failures */
int topology_largest_component_size(const DOMatrix* adj);

#endif /* DIST_OPT_TOPOLOGY_H */
