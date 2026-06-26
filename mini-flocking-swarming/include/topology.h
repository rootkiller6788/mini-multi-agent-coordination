#ifndef TOPOLOGY_H
#define TOPOLOGY_H

/**
 * mini-flocking-swarming: Interaction Topology (L3 Math Structures)
 *
 * Graph-theoretic structures underlying multi-agent coordination:
 *   - Proximity graphs (disk graph, k-NN, Delaunay)
 *   - Algebraic graph theory (adjacency, Laplacian, connectivity)
 *   - Rigidity theory (Laman graphs, Henneberg construction)
 *
 * The interaction topology determines which agents influence each other,
 * which directly affects consensus convergence, flocking stability,
 * and formation feasibility.
 *
 * Core Theorem (Fiedler 1973):
 *   A graph is connected iff its algebraic connectivity (lambda_2(L)) > 0.
 *
 * References:
 *   Godsil & Royle (2001) "Algebraic Graph Theory"
 *   Mesbahi & Egerstedt (2010) "Graph Theoretic Methods in MAS"
 *   Laman (1970) "On graphs and rigidity of plane skeletal structures"
 *
 * Course Mapping:
 *   MIT 6.832 - Graph-based multi-agent control
 *   Cambridge Part III - Algebraic methods in network theory
 *   Oxford - Spectral graph theory and consensus
 */

#include "agent.h"
#include <stddef.h>

/* Maximum graph size */
#define MAX_GRAPH_SIZE 1024

/**
 * struct graph - Undirected graph representation
 * @num_vertices: Number of vertices
 * @num_edges: Number of edges
 * @adjacency: Adjacency matrix (N x N, row-major)
 * @laplacian: Laplacian matrix L = D - A (N x N, row-major)
 * @degree: Degree of each vertex
 * @algebraic_connectivity: lambda_2(L), cached after computation
 * @is_connected: Connectivity flag, cached
 * @edge_list: Edge list (2 x num_edges, pairs of vertex indices)
 */
typedef struct {
    int num_vertices;
    int num_edges;
    double *adjacency;
    double *laplacian;
    int *degree;
    double algebraic_connectivity;
    int is_connected;
    int *edge_list;
} graph_t;

/* ===== Graph Construction from Agent States (L3 Math Structures) ===== */

/**
 * topology_proximity_graph - Build proximity (disk) graph from agent positions
 * @swarm: Swarm state
 * @radius: Communication radius R
 * @graph: Output graph
 *
 * Edge (i,j) exists iff ||x_i - x_j|| <= R.
 * This is the standard interaction model for Vicsek and many flocking models.
 *
 * Complexity: O(N^2) for N agents
 */
void topology_proximity_graph(const swarm_state_t *swarm,
                              double radius,
                              graph_t *graph);

/**
 * topology_knn_graph - Build k-nearest neighbor graph
 * @swarm: Swarm state
 * @k: Number of nearest neighbors
 * @directed: 1 for directed, 0 for undirected (symmetric closure)
 * @graph: Output graph
 *
 * Complexity: O(N^2 log k) using partial sort per agent
 */
void topology_knn_graph(const swarm_state_t *swarm,
                        int k,
                        int directed,
                        graph_t *graph);

/**
 * topology_delaunay_graph - Build Delaunay triangulation based neighborhood
 * @swarm: Swarm state
 * @graph: Output graph
 *
 * In 2D, the Delaunay graph connects agents whose Voronoi cells share edges.
 * This provides a planar, connected graph that maximizes minimum angle.
 *
 * Complexity: O(N log N) using Lawson flip algorithm
 */
void topology_delaunay_graph(const swarm_state_t *swarm,
                             graph_t *graph);

/**
 * topology_gabriel_graph - Build Gabriel graph (subgraph of Delaunay)
 * @swarm: Swarm state
 * @graph: Output graph
 *
 * Edge (i,j) exists iff the circle with diameter ij contains no other agents.
 * This is sparser than Delaunay but preserves connectivity for connected sets.
 */
void topology_gabriel_graph(const swarm_state_t *swarm,
                            graph_t *graph);

/* ===== Graph Operations (L3 Math Structures) ===== */

/**
 * topology_graph_init - Allocate and initialize graph
 * @num_vertices: Number of vertices
 * @returns: Initialized graph (no edges, all matrices zero)
 */
graph_t *topology_graph_init(int num_vertices);

/**
 * topology_graph_free - Free graph memory
 */
void topology_graph_free(graph_t *graph);

/**
 * topology_compute_laplacian - Compute Laplacian L = D - A from adjacency
 * @graph: Graph with valid adjacency matrix
 *
 * Laplacian properties:
 *   - L * 1 = 0 (row sums = 0)
 *   - L is positive semi-definite
 *   - rank(L) = N - 1 iff graph is connected
 *   - lambda_2(L) > 0 iff graph is connected (Fiedler 1973)
 */
void topology_compute_laplacian(graph_t *graph);

/**
 * topology_algebraic_connectivity - Compute algebraic connectivity
 * @graph: Graph with valid Laplacian
 * @returns: lambda_2(L), the second smallest eigenvalue
 *
 * Uses inverse power iteration with deflation.
 * Algebraic connectivity is a measure of how well-connected the graph is.
 * Higher values = faster consensus convergence.
 */
double topology_algebraic_connectivity(graph_t *graph);

/**
 * topology_is_connected - Check graph connectivity via BFS
 * @graph: Graph
 * @returns: 1 if connected, 0 otherwise
 *
 * Uses breadth-first search from vertex 0.
 * Complexity: O(N + E)
 */
int topology_is_connected(const graph_t *graph);

/**
 * topology_connected_components - Find connected components
 * @graph: Graph
 * @components: Output array (size N) with component ID for each vertex
 * @returns: Number of connected components
 *
 * Uses union-find (disjoint-set) data structure.
 * Complexity: O(N + E * alpha(N)) where alpha is inverse Ackermann.
 */
int topology_connected_components(const graph_t *graph, int *components);

/**
 * topology_graph_diameter - Compute graph diameter
 * @graph: Connected graph
 * @returns: Maximum shortest-path distance between any pair of vertices
 *
 * Uses Floyd-Warshall for dense graphs (O(N^3)) or BFS from each vertex.
 *
 * Theorem: Max consensus converges in at most graph_diameter steps.
 */
int topology_graph_diameter(const graph_t *graph);

/**
 * topology_average_degree - Compute average vertex degree
 * @graph: Graph
 * @returns: 2*|E| / |V|
 */
double topology_average_degree(const graph_t *graph);

/* ===== Time-Varying Topology (L8 Advanced Topics) ===== */

/**
 * topology_switching_graph - Simulate topology switching
 * @swarm: Swarm state (use for re-evaluating edges)
 * @previous_graph: Previous topology (for checking edge persistence)
 * @radius: Current sensing radius
 * @switch_probability: Probability of each edge independently failing
 * @graph: Output graph with random edge failures
 *
 * L8 Advanced Topic: Consensus under switching topologies.
 * 
 * Theorem (Jadbabaie et al. 2003):
 *   Consensus is achieved under switching topologies if the
 *   union graph over bounded time intervals is connected.
 *
 * Application: Communication link failures in UAV swarms.
 */
void topology_switching_graph(const swarm_state_t *swarm,
                              const graph_t *previous_graph,
                              double radius,
                              double switch_probability,
                              graph_t *graph);

/**
 * topology_union_graph - Compute union of two graphs over a time window
 * @graphs: Array of graphs
 * @num_graphs: Number of graphs in window
 * @union_graph: Output union graph
 *
 * Union graph has edge (i,j) if it exists in ANY of the input graphs.
 * Used to verify the "joint connectivity" condition for switching consensus.
 */
void topology_union_graph(const graph_t **graphs,
                          int num_graphs,
                          graph_t *union_graph);

/* ===== Rigidity Theory (L3 Math Structures) ===== */

/**
 * topology_rigidity_matrix - Compute rigidity matrix for a framework
 * @swarm: Swarm state (provides vertex positions)
 * @graph: Graph defining edges (distance constraints)
 * @matrix: Output matrix of size |E| x 2*|V| (row-major)
 * @returns: Rank of rigidity matrix
 *
 * Laman's Theorem (1970):
 *   A graph with N vertices and 2N-3 edges is generically rigid in
 *   2D iff every subset of k >= 2 vertices spans at most 2k-3 edges.
 *
 * The rigidity matrix R has one row per edge (i,j):
 *   [0...0, x_i-x_j, y_i-y_j, 0...0, x_j-x_i, y_j-y_i, 0...0]
 * where nonzeros are at columns 2i,2i+1 and 2j,2j+1.
 */
int topology_rigidity_matrix(const swarm_state_t *swarm,
                             const graph_t *graph,
                             double *matrix);

/**
 * topology_is_laman - Check if graph satisfies Laman's condition
 * @graph: Graph
 * @returns: 1 if Laman graph, 0 otherwise
 *
 * Checks the Laman condition: |E| = 2|V| - 3 and every subgraph
 * with k >= 2 vertices has at most 2k - 3 edges.
 */
int topology_is_laman(const graph_t *graph);

/**
 * topology_is_globally_rigid - Check global rigidity
 * @graph: Graph
 * @returns: 1 if globally rigid, 0 otherwise
 *
 * A framework is globally rigid if it is the unique realization
 * (up to congruence) of its distance constraints.
 * 
 * Sufficient condition (2D): 3-connected + redundantly rigid.
 */
int topology_is_globally_rigid(const graph_t *graph);

#endif /* TOPOLOGY_H */
