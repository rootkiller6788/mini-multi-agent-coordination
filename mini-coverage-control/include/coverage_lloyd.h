#ifndef COVERAGE_LLOYD_H
#define COVERAGE_LLOYD_H

#include "coverage_core.h"

/* ============================================================================
 * Lloyd's Algorithm and Centroidal Voronoi Tessellations (CVT)
 *
 * Lloyd's algorithm (Lloyd, 1982) iteratively computes a Centroidal Voronoi
 * Tessellation — a Voronoi partition where each generator coincides with the
 * centroid of its own Voronoi cell.
 *
 * Algorithm (per iteration):
 *   1. Construct Voronoi regions {V_i} for current generators {p_i}
 *   2. Compute centroid C_{V_i} = ∫_{V_i} q φ(q) dq / ∫_{V_i} φ(q) dq
 *   3. Move each generator: p_i ← C_{V_i}
 *   4. Repeat until convergence
 *
 * Theoretical properties:
 *   - Monotonically decreases locational cost H(P,V(P))
 *   - Converges to local minimum of H (not necessarily global)
 *   - CVT minimizes H for fixed partition topology
 *   - Energy decrease: H(P_{k+1}) ≤ H(P_k) (Du et al., 1999)
 *
 * Variants implemented:
 *   - Standard Lloyd: exact Voronoi + exact centroid
 *   - Discrete Lloyd: discrete approximation (MacQueen's method)
 *   - Probabilistic Lloyd: random sampling for centroid estimation
 *   - Distributed Lloyd: parallel agent updates
 * ============================================================================ */

/* --- L1: Algorithm Variant Types --- */

typedef enum {
    LLOYD_STANDARD = 0,        /* Full Voronoi + exact centroid */
    LLOYD_DISCRETE = 1,        /* Discrete approximation */
    LLOYD_PROBABILISTIC = 2,   /* Random sample-based centroid */
    LLOYD_DISTRIBUTED = 3,     /* Asynchronous distributed updates */
    LLOYD_WEIGHTED = 4         /* Multiplicatively weighted Lloyd */
} LloydVariant;

/** Lloyd algorithm configuration */
typedef struct {
    LloydVariant variant;
    int max_iterations;         /* Maximum iterations (default 1000) */
    double tolerance;           /* Convergence tolerance (default 1e-6) */
    double step_size;           /* Gradient step (1.0 = full centroid move) */
    int sample_points;          /* For probabilistic: random samples per cell */
    double relaxation;          /* Under-relaxation factor in (0,1] */
    bool verbose;               /* Print per-iteration diagnostics */
    bool check_energy;          /* Verify energy decrease each step */
    int discrete_grid_res;      /* For discrete Lloyd: grid resolution */
} LloydConfig;

/* --- L4: Locational Optimization Cost and Gradient --- */

/** Sensing performance function f(d) = d² (default)
 *  H(P) = Σ_i ∫_{V_i} ||q - p_i||² φ(q) dq
 *
 *  ∂H/∂p_i = 2 · Mass(V_i) · (p_i - C_{V_i})
 *  where C_{V_i} is the centroid of V_i weighted by φ
 */
double sensing_cost_quadratic(double distance);

/** Sensing performance function f(d) = d⁴ (quartic)
 *  Sharper localization preference */
double sensing_cost_quartic(double distance);

/** Sensing performance function f(d) = exp(α·d²) - 1 (exponential)
 *  Strongly penalizes large sensing gaps */
double sensing_cost_exponential(double distance, double alpha);

/** Sensing performance function f(d) = log(1 + d²) (logarithmic)
 *  Slowly growing, tolerates larger distances */
double sensing_cost_logarithmic(double distance);

/** Sensing performance function f(d) = 1 - exp(-α·d²) (saturation)
 *  Bounded sensing degradation */
double sensing_cost_saturation(double distance, double alpha);

/** Compute gradient of locational cost for agent i:
 *  ∂H/∂p_i = 2 · Mass(V_i) · (p_i - Centroid(V_i))
 *  (for f(d)=d²)
 *
 *  @return norm of gradient ||∂H/∂p_i|| */
double locational_cost_gradient(int agent_idx,
                                  VoronoiCell* cells, int n_cells,
                                  CoverageAgent* agents,
                                  double* grad_x, double* grad_y);

/** Full gradient vector for all agents */
void locational_cost_gradient_all(VoronoiCell* cells, int n_cells,
                                    CoverageAgent* agents,
                                    double* grad_x, double* grad_y);

/* --- L5: Lloyd Algorithm Execution --- */

/** Initialize Lloyd configuration with defaults */
LloydConfig lloyd_config_default(void);

/** Single Lloyd iteration:
 *   1. Compute Voronoi cells
 *   2. Compute centroids
 *   3. Move agents toward centroids
 *  @return maximum agent displacement this iteration */
double lloyd_iteration(LocationalProblem* prob, LloydConfig* config);

/** Full Lloyd algorithm:
 *  Runs until convergence or max iterations.
 *  @return ConvergenceDiagnostics with termination info */
ConvergenceDiagnostics lloyd_run(LocationalProblem* prob, LloydConfig* config);

/** Check Lloyd convergence criterion:
 *  max ||p_i - C_{V_i}|| < tolerance */
bool lloyd_check_convergence(LocationalProblem* prob, double tolerance);

/* --- L5: Discrete Lloyd (MacQueen's Method) --- */

/** One iteration of discrete Lloyd:
 *  1. Sample points according to density φ
 *  2. Assign each sample to nearest generator
 *  3. Move generators to sample mean of their assigned points
 *
 *  This avoids Voronoi computation — useful for high dimensions. */
double discrete_lloyd_iteration(CoverageDomain* domain,
                                  CoverageAgent* agents, int n_agents,
                                  int n_samples, double* xs, double* ys);

/** Full discrete Lloyd algorithm */
ConvergenceDiagnostics discrete_lloyd_run(CoverageDomain* domain,
                                            CoverageAgent* agents, int n_agents,
                                            int n_samples, int max_iters,
                                            double tolerance);

/* --- L5: Probabilistic Lloyd (Stochastic Gradient Descent) --- */

/** Probabilistic centroid estimate via random sampling within domain.
 *  For each cell: sample M points, accept those in cell, average. */
void probabilistic_centroid_estimate(VoronoiCell* cell,
                                       double* sx, double* sy, int M,
                                       double (*density)(double, double, void*),
                                       void* density_data,
                                       double xmin, double xmax,
                                       double ymin, double ymax);

/** One iteration of probabilistic Lloyd */
double probabilistic_lloyd_iteration(LocationalProblem* prob,
                                       LloydConfig* config);

/** Full probabilistic Lloyd */
ConvergenceDiagnostics probabilistic_lloyd_run(LocationalProblem* prob,
                                                 LloydConfig* config);

/* --- L5: Distributed/Parallel Lloyd --- */

/** Distributed Lloyd update for a single agent using only neighbor info.
 *  Agent i computes its Voronoi cell using only positions of neighbors.
 *  Returns displacement vector magnitude. */
double distributed_lloyd_update(int my_idx, CoverageAgent* agents,
                                  int n_agents,
                                  CoverageDomain* domain,
                                  double* new_x, double* new_y);

/** Full distributed Lloyd: each agent updates asynchronously.
 *  Uses random activation order at each iteration. */
ConvergenceDiagnostics distributed_lloyd_run(LocationalProblem* prob,
                                               LloydConfig* config);

/* --- L5: Weighted Lloyd (Power Diagram) --- */

/** Compute a weighted Voronoi cell (power diagram cell) for agent i:
 *  V_i^w = {q : ||q-p_i||² - w_i ≤ ||q-p_j||² - w_j, ∀j≠i} */
int weighted_voronoi_cell_compute(double my_x, double my_y, double my_w,
                                    double* all_x, double* all_y, double* all_w,
                                    int n, int my_idx,
                                    double* domain_x, double* domain_y,
                                    int domain_n,
                                    double* out_x, double* out_y, int out_cap);

/** One iteration of weighted Lloyd */
double weighted_lloyd_iteration(LocationalProblem* prob, LloydConfig* config);

/* --- L4: Theoretical Guarantees Verification --- */

/** Verify energy monotonicity: returns true if H_{k+1} ≤ H_k */
bool verify_energy_decrease(double cost_prev, double cost_curr, double tol);

/** Compute theoretical convergence rate bound:
 *  ||p^{(k)} - p*|| ≤ (1 - λ)^k ||p^{(0)} - p*||
 *  Estimate λ from observed convergence. */
double estimate_convergence_rate(double* cost_history, int n,
                                   double* lambda_out);

/** Verify CVT optimality condition: all generators at cell centroids */
bool verify_cvt_optimality(VoronoiCell* cells, CoverageAgent* agents,
                             int n, double tolerance);

#endif
