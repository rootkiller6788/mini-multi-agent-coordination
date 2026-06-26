#ifndef SPECTRAL_AGENT_H
#define SPECTRAL_AGENT_H

#include "agent_graph.h"

/* ============================================================================
 * Spectral Graph Theory for Multi-Agent Systems
 *
 * The spectral properties of the graph Laplacian govern fundamental
 * properties of multi-agent coordination: convergence rate, synchronization,
 * controllability, and robustness.
 *
 * References:
 *   Chung, "Spectral Graph Theory" (1997) — canonical text
 *   Mohar, "The Laplacian Spectrum of Graphs" (1991) — survey
 *   Merris, "Laplacian Matrices of Graphs: A Survey" (1994)
 *   Fiedler, "Algebraic Connectivity of Graphs" (1973) — lambda2
 *   Spielman & Teng, "Spectral Sparsification of Graphs" (2011)
 *   von Luxburg, "A Tutorial on Spectral Clustering" (2007)
 * ============================================================================ */

/* --- Spectral Decomposition Result --- */

typedef struct {
    int n;                      /* Matrix dimension */
    double* eigenvalues;        /* Eigenvalues (sorted ascending) */
    double** eigenvectors;      /* Right eigenvectors [n][n] (column vectors) */
    int iterations;             /* QR iterations performed */
    double residual;            /* Residual error ||A V - V Lambda|| */
} SpectralDecomp;

/* --- Cheeger Inequality Result --- */

typedef struct {
    double cheeger_constant;    /* h(G) = min_{S} |E(S,V\S)| / min(vol(S), vol(V\S)) */
    double lower_bound;         /* h(G) >= lambda2 / 2 */
    double upper_bound;         /* h(G) <= sqrt(2 * lambda2 * d_max) */
    int best_cut_size;          /* Number of edges in best found cut */
    int* best_cut_set;          /* Best found set S [n] */
    int best_cut_n;             /* Size of best cut set */
} CheegerResult;

/* --- Spectral Clustering Result --- */

typedef struct {
    int k;                      /* Number of clusters */
    int* cluster_assignments;   /* Cluster ID per agent [n_agents] */
    double** cluster_centroids; /* Mean position per cluster [k][dim] */
    double silhouette_score;    /* Clustering quality metric */
    double normalized_cut;      /* Normalized cut value */
    int iterations;             /* K-means iterations */
} SpectralClustering;

/* --- Effective Resistance / Commute Time --- */

typedef struct {
    double* resistances;        /* Pairwise effective resistances [n*(n-1)/2] */
    double avg_resistance;      /* Average effective resistance */
    double max_resistance;      /* Maximum effective resistance */
    double kirchhoff_index;     /* Sum of all effective resistances (Kirchhoff index) */
    double* commute_times;      /* Pairwise commute times */
} EffectiveResistance;

/* --- Network Sensitivity --- */

typedef struct {
    double* node_sensitivity;   /* Impact of node removal on lambda2 [n] */
    double* edge_sensitivity;   /* Impact of edge removal on lambda2 [m] */
    double* node_centrality;    /* Laplacian centrality per node */
    int most_critical_node;     /* Agent whose removal most hurts lambda2 */
    int most_critical_edge_from;
    int most_critical_edge_to;
} NetworkSensitivity;

/* ============================================================================
 * API: Spectral Analysis Functions
 * ============================================================================ */

/* Core spectral decomposition (QR algorithm for symmetric matrices) */
SpectralDecomp* spectral_decompose(const double** A, int n, int max_iter, double tol);
void spectral_free(SpectralDecomp* spec);
SpectralDecomp* spectral_decompose_laplacian(const AgentGraph* graph);

/* Laplacian variants */
void spectral_laplacian_unnormalized(const AgentGraph* graph, double** L);
void spectral_laplacian_symmetric_normalized(const AgentGraph* graph, double** Lsym);
void spectral_laplacian_random_walk(const AgentGraph* graph, double** Lrw);
void spectral_signless_laplacian(const AgentGraph* graph, double** Q);

/* Algebraic connectivity (Fiedler value) */
double spectral_algebraic_connectivity(const AgentGraph* graph);
void spectral_fiedler_vector(const AgentGraph* graph, double* fiedler);
double spectral_fiedler_partition(AgentGraph* graph, int* partition);
double spectral_spectral_gap(const AgentGraph* graph);

/* Cheeger inequality */
CheegerResult* spectral_cheeger_constant(const AgentGraph* graph);
void spectral_cheeger_free(CheegerResult* ch);

/* Spectral clustering of agents */
SpectralClustering* spectral_cluster_agents(const AgentGraph* graph, int k,
                                              bool use_normalized);
void spectral_clustering_free(SpectralClustering* sc);
int spectral_optimal_clusters(const AgentGraph* graph, int max_k);

/* Effective resistance */
EffectiveResistance* spectral_effective_resistance(const AgentGraph* graph);
void spectral_er_free(EffectiveResistance* er);
double spectral_resistance_distance(const AgentGraph* graph, int i, int j);
double spectral_commute_time(const AgentGraph* graph, int i, int j);

/* Synchronization analysis */
double spectral_synchronizability(const AgentGraph* graph);
double spectral_convergence_rate(const AgentGraph* graph, double step_size);
double spectral_optimal_step_size(const AgentGraph* graph);
double spectral_settling_time(const AgentGraph* graph, double epsilon);

/* Network sensitivity and robustness */
NetworkSensitivity* spectral_sensitivity(const AgentGraph* graph);
void spectral_sensitivity_free(NetworkSensitivity* ns);
double spectral_natural_connectivity(const AgentGraph* graph);
double spectral_algebraic_connectivity_after_removal(const AgentGraph* graph,
                                                       int removed_agent);
double spectral_add_edge_benefit(const AgentGraph* graph, int i, int j);

/* Network design */
void spectral_maximize_lambda2_add_edges(AgentGraph* graph, int k_edges);
int* spectral_best_leader_selection(const AgentGraph* graph, int n_leaders);
void spectral_rewire_for_synchronization(AgentGraph* graph, int iterations);

/* Bounds and inequalities */
double spectral_degree_lower_bound(const AgentGraph* graph);
double spectral_diameter_upper_bound(const AgentGraph* graph);
double spectral_isoperimetric_number(const AgentGraph* graph);
double spectral_expander_mixing_lemma_bound(const AgentGraph* graph);

/* Graph enumeration (Kirchhoff's Matrix-Tree Theorem) */
double spectral_number_spanning_trees(const AgentGraph* graph);

/* Utilities */
void spectral_print_decomposition(const SpectralDecomp* spec);
void spectral_print_cheeger(const CheegerResult* ch);
void spectral_plot_eigenvalues(const double* evals, int n, int width, int height);

#endif /* SPECTRAL_AGENT_H */