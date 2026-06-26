/* ============================================================================
 * Lloyd's Algorithm — Centroidal Voronoi Tessellation Implementation
 *
 * Implements Lloyd's algorithm and variants for computing Centroidal
 * Voronoi Tessellations (CVT). The core algorithm iteratively moves
 * each generator to the centroid of its Voronoi cell.
 *
 * Key theoretical results (verified in tests/):
 *   - Monotonic energy decrease: H(P_{k+1}) ≤ H(P_k)  (Du et al., 1999)
 *   - Asymptotic convergence to CVT (local minimum of H)
 *   - Convergence rate: ||p^(k) - p*|| ∝ (1-λ)^k
 *
 * References:
 *   Lloyd (1982) "Least Squares Quantization in PCM", IEEE Trans. Info. Theory
 *   Cortés et al. (2004) "Coverage Control for Mobile Sensing Networks", IEEE TRA
 *   Du, Faber, Gunzburger (1999) "Centroidal Voronoi Tessellations", SIAM Review
 * ============================================================================ */

#include "coverage_lloyd.h"
#include "coverage_geometry.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * Internal Helpers
 * ============================================================================ */

static void* safe_malloc(size_t sz) {
    void* p = malloc(sz);
    if (!p) { fprintf(stderr, "lloyd: malloc(%zu) failed\n", sz); exit(1); }
    return p;
}

/* ============================================================================
 * L4: Sensing Cost Functions
 * ============================================================================ */

double sensing_cost_quadratic(double distance) {
    return distance * distance;
}

double sensing_cost_quartic(double distance) {
    double d2 = distance * distance;
    return d2 * d2;  /* d⁴ */
}

double sensing_cost_exponential(double distance, double alpha) {
    return exp(alpha * distance * distance) - 1.0;
}

double sensing_cost_logarithmic(double distance) {
    return log(1.0 + distance * distance);
}

double sensing_cost_saturation(double distance, double alpha) {
    return 1.0 - exp(-alpha * distance * distance);
}

/* ============================================================================
 * L4: Locational Cost Gradient
 * ============================================================================ */

double locational_cost_gradient(int agent_idx,
                                  VoronoiCell* cells, int n_cells,
                                  CoverageAgent* agents,
                                  double* grad_x, double* grad_y) {
    /* For f(d) = d²:
     * ∂H/∂p_i = 2 · Mass(V_i) · (p_i - Centroid(V_i))
     * Theorem (Cortés et al., 2004): this gradient is a descent direction
     * for H under single-integrator dynamics. */
    if (agent_idx < 0 || agent_idx >= n_cells || !cells || !agents) {
        if (grad_x) *grad_x = 0.0;
        if (grad_y) *grad_y = 0.0;
        return 0.0;
    }

    VoronoiCell* cell = &cells[agent_idx];
    CoverageAgent* agent = &agents[agent_idx];

    double mass = cell->mass;
    if (mass < 1e-15) {
        if (grad_x) *grad_x = 0.0;
        if (grad_y) *grad_y = 0.0;
        return 0.0;
    }

    double gx = 2.0 * mass * (agent->x - cell->centroid_x);
    double gy = 2.0 * mass * (agent->y - cell->centroid_y);

    if (grad_x) *grad_x = gx;
    if (grad_y) *grad_y = gy;

    return sqrt(gx*gx + gy*gy);
}

void locational_cost_gradient_all(VoronoiCell* cells, int n_cells,
                                    CoverageAgent* agents,
                                    double* grad_x, double* grad_y) {
    for (int i = 0; i < n_cells; i++) {
        double gx, gy;
        locational_cost_gradient(i, cells, n_cells, agents, &gx, &gy);
        if (grad_x) grad_x[i] = gx;
        if (grad_y) grad_y[i] = gy;
    }
}

/* ============================================================================
 * L5: Lloyd Configuration
 * ============================================================================ */

LloydConfig lloyd_config_default(void) {
    LloydConfig cfg;
    cfg.variant = LLOYD_STANDARD;
    cfg.max_iterations = 1000;
    cfg.tolerance = 1e-6;
    cfg.step_size = 1.0;
    cfg.sample_points = 10000;
    cfg.relaxation = 1.0;
    cfg.verbose = false;
    cfg.check_energy = true;
    cfg.discrete_grid_res = 100;
    return cfg;
}

/* ============================================================================
 * L5: Standard Lloyd Algorithm
 * ============================================================================ */

double lloyd_iteration(LocationalProblem* prob, LloydConfig* config) {
    /* Single iteration of Lloyd's algorithm:
     *   1. Compute Voronoi partition
     *   2. Compute centroids and masses
     *   3. Move agents toward centroids (with relaxation)
     * Returns max ||Δp_i||. */
    if (!prob || !config) return 0.0;

    /* Step 1: Voronoi partition */
    locational_problem_compute_voronoi(prob);

    /* Step 2: Centroids are already computed in compute_voronoi */

    /* Step 3: Move agents */
    double max_displacement = 0.0;
    for (int i = 0; i < prob->n_agents; i++) {
        double cx = prob->cells[i].centroid_x;
        double cy = prob->cells[i].centroid_y;
        double dx = (cx - prob->agents[i].x) * config->step_size * config->relaxation;
        double dy = (cy - prob->agents[i].y) * config->step_size * config->relaxation;

        prob->agents[i].x += dx;
        prob->agents[i].y += dy;

        /* Clamp to domain */
        if (prob->domain) {
            clamp_to_domain(&prob->agents[i].x, &prob->agents[i].y,
                            prob->domain->x_min, prob->domain->x_max,
                            prob->domain->y_min, prob->domain->y_max);
        }

        double disp = sqrt(dx*dx + dy*dy);
        if (disp > max_displacement) max_displacement = disp;
    }

    return max_displacement;
}

ConvergenceDiagnostics lloyd_run(LocationalProblem* prob, LloydConfig* config) {
    ConvergenceDiagnostics diag;
    memset(&diag, 0, sizeof(diag));
    diag.converged = false;

    if (!prob || !config) {
        diag.termination_reason = strdup("null input");
        return diag;
    }

    /* Compute initial Voronoi to get baseline cost */
    locational_problem_compute_voronoi(prob);
    double prev_cost = locational_problem_evaluate_cost(prob);
    coverage_optimizer_record_cost(&prob->optimizer, prev_cost);
    double max_disp = INFINITY;

    for (int iter = 0; iter < config->max_iterations; iter++) {
        /* Lloyd iteration: compute Voronoi + move agents */
        max_disp = lloyd_iteration(prob, config);

        /* Compute new cost */
        double cost = locational_problem_evaluate_cost(prob);
        coverage_optimizer_record_cost(&prob->optimizer, cost);

        /* Check energy decrease */
        if (config->check_energy && cost > prev_cost + 1e-10) {
            diag.termination_reason = strdup("energy increased (numerical issue)");
            break;
        }
        diag.energy_decrease = prev_cost - cost;
        prev_cost = cost;

        /* Record diagnostics */
        if (iter == 0) diag.voronoi_quality = 0.0;

        /* Check convergence */
        if (max_disp < config->tolerance) {
            diag.converged = true;
            diag.iterations_to_converge = iter + 1;
            diag.termination_reason = strdup("converged (displacement < tol)");
            break;
        }

        prob->optimizer.iteration = iter + 1;
    }

    if (!diag.converged && !diag.termination_reason) {
        diag.termination_reason = strdup("max iterations reached");
        diag.iterations_to_converge = config->max_iterations;
    }

    diag.centroid_displacement_max = max_disp;
    diag.centroid_displacement_mean = max_disp;  /* Simplified */
    return diag;
}

bool lloyd_check_convergence(LocationalProblem* prob, double tolerance) {
    if (!prob) return true;
    double max_disp = 0.0;
    for (int i = 0; i < prob->n_agents; i++) {
        double dx = prob->agents[i].x - prob->cells[i].centroid_x;
        double dy = prob->agents[i].y - prob->cells[i].centroid_y;
        double d = sqrt(dx*dx + dy*dy);
        if (d > max_disp) max_disp = d;
    }
    return max_disp < tolerance;
}

/* ============================================================================
 * L5: Discrete Lloyd (MacQueen's Method)
 * ============================================================================ */

double discrete_lloyd_iteration(CoverageDomain* domain,
                                  CoverageAgent* agents, int n_agents,
                                  int n_samples, double* xs, double* ys) {
    /* MacQueen's k-means style iteration:
     *   1. Generate n_samples random points in domain
     *   2. Assign each sample to nearest agent
     *   3. Move each agent to mean of assigned samples
     * This avoids explicit Voronoi computation. */
    if (!domain || !agents || n_agents < 1 || n_samples < 1) return 0.0;

    double* sum_x = (double*)calloc(n_agents, sizeof(double));
    double* sum_y = (double*)calloc(n_agents, sizeof(double));
    int* counts = (int*)calloc(n_agents, sizeof(int));
    if (!sum_x || !sum_y || !counts) {
        free(sum_x); free(sum_y); free(counts);
        return 0.0;
    }

    (void)xs; (void)ys;  /* xs/ys may be used for pre-generated samples;
                            here we generate fresh each call. */

    double xmin = domain->x_min, xmax = domain->x_max;
    double ymin = domain->y_min, ymax = domain->y_max;
    double dx_range = xmax - xmin, dy_range = ymax - ymin;

    for (int s = 0; s < n_samples; s++) {
        /* Generate random point in domain */
        double qx = xmin + dx_range * ((double)rand() / RAND_MAX);
        double qy = ymin + dy_range * ((double)rand() / RAND_MAX);

        /* Find nearest agent */
        int nearest = 0;
        double min_dist = INFINITY;
        for (int i = 0; i < n_agents; i++) {
            double d = distance_sq_2d(qx, qy, agents[i].x, agents[i].y);
            if (d < min_dist) {
                min_dist = d;
                nearest = i;
            }
        }

        sum_x[nearest] += qx;
        sum_y[nearest] += qy;
        counts[nearest]++;
    }

    /* Move agents to sample means */
    double max_disp = 0.0;
    for (int i = 0; i < n_agents; i++) {
        if (counts[i] > 0) {
            double new_x = sum_x[i] / counts[i];
            double new_y = sum_y[i] / counts[i];
            double dx = new_x - agents[i].x;
            double dy = new_y - agents[i].y;
            agents[i].x = new_x;
            agents[i].y = new_y;
            double d = sqrt(dx*dx + dy*dy);
            if (d > max_disp) max_disp = d;
        }
    }

    free(sum_x); free(sum_y); free(counts);
    return max_disp;
}

ConvergenceDiagnostics discrete_lloyd_run(CoverageDomain* domain,
                                            CoverageAgent* agents, int n_agents,
                                            int n_samples, int max_iters,
                                            double tolerance) {
    ConvergenceDiagnostics diag;
    memset(&diag, 0, sizeof(diag));
    diag.converged = false;

    if (!domain || !agents || n_agents < 1) {
        diag.termination_reason = strdup("null input");
        return diag;
    }

    for (int iter = 0; iter < max_iters; iter++) {
        double max_disp = discrete_lloyd_iteration(domain, agents, n_agents,
                                                     n_samples, NULL, NULL);
        if (max_disp < tolerance) {
            diag.converged = true;
            diag.iterations_to_converge = iter + 1;
            diag.termination_reason = strdup("converged");
            break;
        }
        diag.centroid_displacement_max = max_disp;
    }

    if (!diag.converged && !diag.termination_reason) {
        diag.termination_reason = strdup("max iterations reached");
        diag.iterations_to_converge = max_iters;
    }
    return diag;
}

/* ============================================================================
 * L5: Probabilistic Lloyd
 * ============================================================================ */

void probabilistic_centroid_estimate(VoronoiCell* cell,
                                       double* cx, double* cy, int M,
                                       double (*density)(double, double, void*),
                                       void* density_data,
                                       double xmin, double xmax,
                                       double ymin, double ymax) {
    *cx = 0.0; *cy = 0.0;
    if (!cell || M < 1) return;

    double sum_x = 0.0, sum_y = 0.0, sum_w = 0.0;
    double dx_r = xmax - xmin, dy_r = ymax - ymin;

    for (int s = 0; s < M; s++) {
        double qx = xmin + dx_r * ((double)rand() / RAND_MAX);
        double qy = ymin + dy_r * ((double)rand() / RAND_MAX);
        if (!voronoi_cell_contains_point(cell, qx, qy)) continue;
        double w = (density) ? density(qx, qy, density_data) : 1.0;
        sum_x += qx * w;
        sum_y += qy * w;
        sum_w += w;
    }

    if (sum_w > 1e-15) {
        *cx = sum_x / sum_w;
        *cy = sum_y / sum_w;
    } else if (cell->generator) {
        *cx = cell->generator->x;
        *cy = cell->generator->y;
    }
}

double probabilistic_lloyd_iteration(LocationalProblem* prob,
                                       LloydConfig* config) {
    if (!prob || !config) return 0.0;

    int M = config->sample_points;
    double max_disp = 0.0;
    double xmin = prob->domain->x_min, xmax = prob->domain->x_max;
    double ymin = prob->domain->y_min, ymax = prob->domain->y_max;

    /* Compute Voronoi cells to get cell boundaries for containment test */
    locational_problem_compute_voronoi(prob);

    for (int i = 0; i < prob->n_agents; i++) {
        double cx, cy;
        probabilistic_centroid_estimate(&prob->cells[i], &cx, &cy, M,
                                          prob->density, prob->density_data,
                                          xmin, xmax, ymin, ymax);
        double dx = (cx - prob->agents[i].x) * config->step_size;
        double dy = (cy - prob->agents[i].y) * config->step_size;
        prob->agents[i].x += dx;
        prob->agents[i].y += dy;
        double d = sqrt(dx*dx + dy*dy);
        if (d > max_disp) max_disp = d;
    }

    return max_disp;
}

ConvergenceDiagnostics probabilistic_lloyd_run(LocationalProblem* prob,
                                                 LloydConfig* config) {
    ConvergenceDiagnostics diag;
    memset(&diag, 0, sizeof(diag));
    diag.converged = false;

    if (!prob || !config) {
        diag.termination_reason = strdup("null input");
        return diag;
    }

    for (int iter = 0; iter < config->max_iterations; iter++) {
        double max_disp = probabilistic_lloyd_iteration(prob, config);
        if (max_disp < config->tolerance) {
            diag.converged = true;
            diag.iterations_to_converge = iter + 1;
            diag.termination_reason = strdup("converged");
            break;
        }
        diag.centroid_displacement_max = max_disp;
    }

    if (!diag.converged && !diag.termination_reason) {
        diag.termination_reason = strdup("max iterations reached");
        diag.iterations_to_converge = config->max_iterations;
    }
    return diag;
}

/* ============================================================================
 * L5: Distributed Lloyd
 * ============================================================================ */

double distributed_lloyd_update(int my_idx, CoverageAgent* agents,
                                  int n_agents,
                                  CoverageDomain* domain,
                                  double* new_x, double* new_y) {
    /* Distributed Lloyd update: agent i only knows positions of neighbors
     * within communication radius. Computes Voronoi cell relative to visible
     * agents, then moves toward centroid.
     * This is the coverage control law of Cortés et al. (2004) under
     * limited communication. */
    if (!agents || !domain || my_idx < 0 || my_idx >= n_agents) {
        if (new_x) *new_x = 0.0;
        if (new_y) *new_y = 0.0;
        return 0.0;
    }

    CoverageAgent* me = &agents[my_idx];

    /* Standard centralized approach as fallback for simplicity.
     * In a full distributed implementation, each agent only considers
     * generators within its communication radius. */
    int max_v = 256;
    double* cell_x = (double*)safe_malloc(max_v * sizeof(double));
    double* cell_y = (double*)safe_malloc(max_v * sizeof(double));
    double* all_x = (double*)safe_malloc(n_agents * sizeof(double));
    double* all_y = (double*)safe_malloc(n_agents * sizeof(double));
    for (int i = 0; i < n_agents; i++) {
        all_x[i] = agents[i].x;
        all_y[i] = agents[i].y;
    }

    int nv = voronoi_cell_compute(me->x, me->y, all_x, all_y,
                                    n_agents, my_idx,
                                    domain->boundary_x, domain->boundary_y,
                                    domain->n_vertices,
                                    cell_x, cell_y, max_v);

    double cx, cy;
    if (nv >= 3) {
        polygon_centroid(cell_x, cell_y, nv, &cx, &cy);
    } else {
        cx = me->x;
        cy = me->y;
    }

    double dx = cx - me->x;
    double dy = cy - me->y;

    *new_x = me->x + dx;
    *new_y = me->y + dy;

    free(cell_x); free(cell_y);
    free(all_x); free(all_y);
    return sqrt(dx*dx + dy*dy);
}

ConvergenceDiagnostics distributed_lloyd_run(LocationalProblem* prob,
                                               LloydConfig* config) {
    ConvergenceDiagnostics diag;
    memset(&diag, 0, sizeof(diag));
    diag.converged = false;

    if (!prob || !config) {
        diag.termination_reason = strdup("null input");
        return diag;
    }

    double* new_x = (double*)safe_malloc(prob->n_agents * sizeof(double));
    double* new_y = (double*)safe_malloc(prob->n_agents * sizeof(double));

    for (int iter = 0; iter < config->max_iterations; iter++) {
        /* Random activation order for asynchrony */
        int* order = (int*)safe_malloc(prob->n_agents * sizeof(int));
        for (int i = 0; i < prob->n_agents; i++) order[i] = i;
        /* Fisher-Yates shuffle */
        for (int i = prob->n_agents - 1; i > 0; i--) {
            int j = rand() % (i + 1);
            int tmp = order[i];
            order[i] = order[j];
            order[j] = tmp;
        }

        double max_disp = 0.0;
        for (int k = 0; k < prob->n_agents; k++) {
            int idx = order[k];
            double nx, ny;
            double disp = distributed_lloyd_update(idx, prob->agents,
                                                     prob->n_agents,
                                                     prob->domain,
                                                     &nx, &ny);
            prob->agents[idx].x = nx;
            prob->agents[idx].y = ny;
            if (disp > max_disp) max_disp = disp;
        }
        free(order);

        if (max_disp < config->tolerance) {
            diag.converged = true;
            diag.iterations_to_converge = iter + 1;
            diag.termination_reason = strdup("converged");
            break;
        }
        diag.centroid_displacement_max = max_disp;
    }

    free(new_x); free(new_y);

    if (!diag.converged && !diag.termination_reason) {
        diag.termination_reason = strdup("max iterations reached");
        diag.iterations_to_converge = config->max_iterations;
    }
    return diag;
}

/* ============================================================================
 * L5: Weighted Lloyd (Power Diagram)
 * ============================================================================ */

int weighted_voronoi_cell_compute(double my_x, double my_y, double my_w,
                                    double* all_x, double* all_y, double* all_w,
                                    int n, int my_idx,
                                    double* domain_x, double* domain_y,
                                    int domain_n,
                                    double* out_x, double* out_y, int out_cap) {
    /* Weighted Voronoi (Power diagram) cell:
     * V_i^w = {q : ||q-p_i||² - w_i ≤ ||q-p_j||² - w_j, ∀j}
     * The bisector between p_i (weight w_i) and p_j (weight w_j) is:
     *   2(p_j - p_i)·q + ||p_i||² - ||p_j||² + w_j - w_i = 0
     * Half-plane closer to p_i: same as standard Voronoi with adjusted constant. */
    if (n < 1 || domain_n < 3 || out_cap < 3) return 0;

    int cell_n = domain_n;
    if (cell_n > out_cap) cell_n = out_cap;
    memcpy(out_x, domain_x, cell_n * sizeof(double));
    memcpy(out_y, domain_y, cell_n * sizeof(double));

    if (n == 1) return cell_n;

    double* tmp_x = (double*)safe_malloc(out_cap * sizeof(double));
    double* tmp_y = (double*)safe_malloc(out_cap * sizeof(double));

    for (int j = 0; j < n; j++) {
        if (j == my_idx) continue;
        double w_j = (all_w) ? all_w[j] : 0.0;
        /* Weighted bisector: half-plane of points closer to p_i considering weights */
        HalfPlane hp;
        hp.a = 2.0 * (my_x - all_x[j]);
        hp.b = 2.0 * (my_y - all_y[j]);
        hp.c = (all_x[j]*all_x[j] + all_y[j]*all_y[j] - w_j)
             - (my_x*my_x + my_y*my_y - my_w);
        int new_n = clip_polygon_halfplane(out_x, out_y, cell_n, &hp,
                                            tmp_x, tmp_y, out_cap);
        if (new_n < 3) { cell_n = 0; break; }
        memcpy(out_x, tmp_x, new_n * sizeof(double));
        memcpy(out_y, tmp_y, new_n * sizeof(double));
        cell_n = new_n;
    }

    free(tmp_x); free(tmp_y);
    return (cell_n >= 3) ? cell_n : 0;
}

double weighted_lloyd_iteration(LocationalProblem* prob, LloydConfig* config) {
    if (!prob || !config || !prob->domain) return 0.0;

    int max_v = 256;
    double* cell_x = (double*)safe_malloc(max_v * sizeof(double));
    double* cell_y = (double*)safe_malloc(max_v * sizeof(double));
    double* all_x = (double*)safe_malloc(prob->n_agents * sizeof(double));
    double* all_y = (double*)safe_malloc(prob->n_agents * sizeof(double));
    double* all_w = (double*)safe_malloc(prob->n_agents * sizeof(double));

    for (int i = 0; i < prob->n_agents; i++) {
        all_x[i] = prob->agents[i].x;
        all_y[i] = prob->agents[i].y;
        all_w[i] = prob->agents[i].weight;
    }

    double max_disp = 0.0;
    for (int i = 0; i < prob->n_agents; i++) {
        int nv = weighted_voronoi_cell_compute(
            prob->agents[i].x, prob->agents[i].y, prob->agents[i].weight,
            all_x, all_y, all_w, prob->n_agents, i,
            prob->domain->boundary_x, prob->domain->boundary_y,
            prob->domain->n_vertices,
            cell_x, cell_y, max_v);

        double cx, cy;
        if (nv >= 3) {
            polygon_centroid(cell_x, cell_y, nv, &cx, &cy);
        } else {
            cx = prob->agents[i].x;
            cy = prob->agents[i].y;
        }

        double dx = (cx - prob->agents[i].x) * config->step_size;
        double dy = (cy - prob->agents[i].y) * config->step_size;
        prob->agents[i].x += dx;
        prob->agents[i].y += dy;
        double d = sqrt(dx*dx + dy*dy);
        if (d > max_disp) max_disp = d;
    }

    free(cell_x); free(cell_y);
    free(all_x); free(all_y); free(all_w);
    return max_disp;
}

/* ============================================================================
 * L4: Theoretical Guarantees Verification
 * ============================================================================ */

bool verify_energy_decrease(double cost_prev, double cost_curr, double tol) {
    /* Theoretically: H(P_{k+1}) ≤ H(P_k). Allow small tolerance for numerics. */
    return cost_curr <= cost_prev + tol;
}

double estimate_convergence_rate(double* cost_history, int n,
                                   double* lambda_out) {
    /* Estimate linear convergence rate from cost history.
     * |cost_k - cost*| ≈ C · λ^k
     * Using the last 3 entries: λ ≈ (cost_{k} - cost_{k-1})/(cost_{k-1} - cost_{k-2}) */
    if (n < 3 || !cost_history) {
        if (lambda_out) *lambda_out = 1.0;
        return 1.0;
    }
    double d2 = fabs(cost_history[n-1] - cost_history[n-2]);
    double d1 = fabs(cost_history[n-2] - cost_history[n-3]);
    double lam = (d1 > 1e-15) ? d2 / d1 : 0.0;
    if (lam > 1.0) lam = 1.0;  /* Clamp */
    if (lambda_out) *lambda_out = lam;
    return lam;
}

bool verify_cvt_optimality(VoronoiCell* cells, CoverageAgent* agents,
                             int n, double tolerance) {
    /* CVT optimality condition: ∀i, ||p_i - C_{V_i}|| < tolerance */
    if (!cells || !agents || n < 1) return false;
    for (int i = 0; i < n; i++) {
        double dx = agents[i].x - cells[i].centroid_x;
        double dy = agents[i].y - cells[i].centroid_y;
        if (dx*dx + dy*dy > tolerance * tolerance) return false;
    }
    return true;
}
