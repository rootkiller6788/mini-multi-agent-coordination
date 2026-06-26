/* ============================================================================
 * Coverage Control — Core Implementation
 *
 * Implements agent management, Voronoi cells, domain specification,
 * locational optimization problem, and coverage optimizer.
 *
 * All functions follow the SKILL.md knowledge-first principle:
 * each function implements one independent mathematical concept.
 * ============================================================================ */

#include "coverage_core.h"
#include "coverage_geometry.h"
#include "coverage_density.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Internal Helpers (≤3 short functions — rule §IV.2 Anti-Filler)
 * ============================================================================ */

/** Safe malloc with null check */
static void* safe_malloc(size_t sz) {
    void* p = malloc(sz);
    if (!p) { fprintf(stderr, "coverage_core: malloc(%zu) failed\n", sz); exit(1); }
    return p;
}

static double clamp_double(double x, double lo, double hi) {
    if (x < lo) return lo;
    if (x > hi) return hi;
    return x;
}

/* ============================================================================
 * L1 Definitions: CoverageAgent
 * ============================================================================ */

CoverageAgent* coverage_agent_create(int id, double x, double y) {
    CoverageAgent* a = (CoverageAgent*)safe_malloc(sizeof(CoverageAgent));
    a->id = id;
    a->x = x;
    a->y = y;
    a->vx = 0.0;
    a->vy = 0.0;
    a->sensing_radius = 1.0;
    a->weight = 1.0;
    a->energy = 100.0;
    a->active = true;
    return a;
}

void coverage_agent_free(CoverageAgent* agent) {
    if (!agent) return;
    free(agent);
}

void coverage_agent_set_sensing_radius(CoverageAgent* agent, double r) {
    if (!agent) return;
    agent->sensing_radius = (r > 0.0) ? r : 1.0;
}

void coverage_agent_move(CoverageAgent* agent, double dx, double dy) {
    if (!agent) return;
    agent->x += dx;
    agent->y += dy;
}

double coverage_agent_distance_to(CoverageAgent* a, CoverageAgent* b) {
    if (!a || !b) return INFINITY;
    return distance_2d(a->x, a->y, b->x, b->y);
}

void coverage_agent_print(CoverageAgent* agent) {
    if (!agent) { printf("Agent: (null)\n"); return; }
    printf("Agent %d: pos=(%.4f, %.4f) vel=(%.4f, %.4f) "
           "sensing_r=%.3f weight=%.3f energy=%.2f active=%s\n",
           agent->id, agent->x, agent->y, agent->vx, agent->vy,
           agent->sensing_radius, agent->weight, agent->energy,
           agent->active ? "yes" : "no");
}

/* ============================================================================
 * L1 Definitions: VoronoiCell
 * ============================================================================ */

VoronoiCell* voronoi_cell_create(int generator_id, CoverageAgent* generator) {
    VoronoiCell* cell = (VoronoiCell*)safe_malloc(sizeof(VoronoiCell));
    cell->generator_id = generator_id;
    cell->generator = generator;
    cell->n_vertices = 0;
    cell->vertices_x = NULL;
    cell->vertices_y = NULL;
    cell->centroid_x = (generator ? generator->x : 0.0);
    cell->centroid_y = (generator ? generator->y : 0.0);
    cell->mass = 0.0;
    cell->area = 0.0;
    cell->perimeter = 0.0;
    cell->neighbor_ids = NULL;
    cell->n_neighbors = 0;
    return cell;
}

void voronoi_cell_free(VoronoiCell* cell) {
    /* Only free member pointers — the cell struct itself may be
     * stack-allocated or part of an array. */
    if (!cell) return;
    free(cell->vertices_x);
    cell->vertices_x = NULL;
    free(cell->vertices_y);
    cell->vertices_y = NULL;
    free(cell->neighbor_ids);
    cell->neighbor_ids = NULL;
}

void voronoi_cell_compute_centroid(VoronoiCell* cell,
                                     double (*density)(double x, double y, void*),
                                     void* density_data) {
    if (!cell || cell->n_vertices < 3) {
        if (cell) {
            if (cell->generator) {
                cell->centroid_x = cell->generator->x;
                cell->centroid_y = cell->generator->y;
            }
        }
        return;
    }

    /* Use geometric centroid if no density function provided */
    if (!density) {
        polygon_centroid(cell->vertices_x, cell->vertices_y,
                          cell->n_vertices, &cell->centroid_x, &cell->centroid_y);
        return;
    }

    /* Density-weighted centroid: C = ∫_V q φ(q) dq / ∫_V φ(q) dq */
    double m, mx, my;
    integrate_moment_over_polygon(cell->vertices_x, cell->vertices_y,
                                    cell->n_vertices,
                                    density, density_data, &mx, &my);
    m = integrate_over_polygon(cell->vertices_x, cell->vertices_y,
                                 cell->n_vertices, density, density_data);
    if (m > 1e-15) {
        cell->centroid_x = mx / m;
        cell->centroid_y = my / m;
    } else {
        /* Fall back to geometric centroid */
        polygon_centroid(cell->vertices_x, cell->vertices_y,
                          cell->n_vertices, &cell->centroid_x, &cell->centroid_y);
    }
}

void voronoi_cell_compute_mass(VoronoiCell* cell,
                                 double (*density)(double x, double y, void*),
                                 void* density_data) {
    if (!cell || cell->n_vertices < 3) {
        if (cell) cell->mass = 0.0;
        return;
    }
    if (!density) {
        cell->mass = polygon_area(cell->vertices_x, cell->vertices_y,
                                    cell->n_vertices);
        return;
    }
    cell->mass = integrate_over_polygon(cell->vertices_x, cell->vertices_y,
                                          cell->n_vertices, density,
                                          density_data);
}

bool voronoi_cell_contains_point(VoronoiCell* cell, double x, double y) {
    if (!cell || cell->n_vertices < 3) return false;
    return point_in_convex_polygon(x, y, cell->vertices_x,
                                     cell->vertices_y, cell->n_vertices);
}

int voronoi_cell_find_neighbors(int cell_idx, VoronoiCell* cells, int n_cells,
                                 int* neighbor_buf, int buf_capacity) {
    if (!cells || !neighbor_buf || buf_capacity <= 0 || n_cells < 2)
        return 0;
    /* Neighbors are cells sharing a Voronoi edge — approximate via Delaunay:
     * cells whose generators are within 2× the max distance are potential neighbors.
     * Runtime: O(n²) — acceptable for n ≤ 100 (graduate-level demo) */
    int count = 0;
    double* dx_arr = (double*)safe_malloc(n_cells * sizeof(double));
    double* dy_arr = (double*)safe_malloc(n_cells * sizeof(double));
    for (int i = 0; i < n_cells; i++) {
        if (cells[i].generator) {
            dx_arr[i] = cells[i].generator->x;
            dy_arr[i] = cells[i].generator->y;
        } else {
            dx_arr[i] = 0.0;
            dy_arr[i] = 0.0;
        }
    }
    double mx = dx_arr[cell_idx];
    double my = dy_arr[cell_idx];

    for (int j = 0; j < n_cells && count < buf_capacity; j++) {
        if (j == cell_idx) continue;
        if (!cells[j].generator) continue;
        double d = distance_2d(mx, my, dx_arr[j], dy_arr[j]);
        /* A simple heuristic: potential neighbors within 3× median distance */
        if (d < 10.0 && cells[j].n_vertices > 0) {
            neighbor_buf[count++] = cells[j].generator_id;
        }
    }
    free(dx_arr);
    free(dy_arr);
    return count;
}

void voronoi_cell_print(VoronoiCell* cell) {
    if (!cell) { printf("VoronoiCell: (null)\n"); return; }
    printf("VoronoiCell gen=%d n_vertices=%d centroid=(%.4f,%.4f) "
           "mass=%.4f area=%.4f n_neighbors=%d\n",
           cell->generator_id, cell->n_vertices,
           cell->centroid_x, cell->centroid_y,
           cell->mass, cell->area, cell->n_neighbors);
}

/* ============================================================================
 * L2 Concepts: CoverageDomain
 * ============================================================================ */

CoverageDomain* coverage_domain_create_rectangle(double xmin, double xmax,
                                                   double ymin, double ymax) {
    CoverageDomain* d = (CoverageDomain*)safe_malloc(sizeof(CoverageDomain));
    d->type = REGION_RECTANGLE;
    d->x_min = xmin; d->x_max = xmax;
    d->y_min = ymin; d->y_max = ymax;
    d->n_vertices = 4;
    d->boundary_x = (double*)safe_malloc(4 * sizeof(double));
    d->boundary_y = (double*)safe_malloc(4 * sizeof(double));
    d->boundary_x[0] = xmin; d->boundary_y[0] = ymin;
    d->boundary_x[1] = xmax; d->boundary_y[1] = ymin;
    d->boundary_x[2] = xmax; d->boundary_y[2] = ymax;
    d->boundary_x[3] = xmin; d->boundary_y[3] = ymax;
    d->area = (xmax - xmin) * (ymax - ymin);
    d->density_field = NULL;
    d->density_grid_nx = 0;
    d->density_grid_ny = 0;
    d->dx = 0.0; d->dy = 0.0;
    d->density_uniform = true;
    return d;
}

CoverageDomain* coverage_domain_create_convex(int n, double* xs, double* ys) {
    CoverageDomain* d = (CoverageDomain*)safe_malloc(sizeof(CoverageDomain));
    d->type = REGION_CONVEX_POLYGON;
    d->n_vertices = n;
    d->boundary_x = (double*)safe_malloc(n * sizeof(double));
    d->boundary_y = (double*)safe_malloc(n * sizeof(double));
    double xmin = xs[0], xmax = xs[0], ymin = ys[0], ymax = ys[0];
    for (int i = 0; i < n; i++) {
        d->boundary_x[i] = xs[i];
        d->boundary_y[i] = ys[i];
        if (xs[i] < xmin) xmin = xs[i];
        if (xs[i] > xmax) xmax = xs[i];
        if (ys[i] < ymin) ymin = ys[i];
        if (ys[i] > ymax) ymax = ys[i];
    }
    d->x_min = xmin; d->x_max = xmax;
    d->y_min = ymin; d->y_max = ymax;
    d->area = polygon_area(xs, ys, n);
    d->density_field = NULL;
    d->density_grid_nx = 0; d->density_grid_ny = 0;
    d->dx = 0.0; d->dy = 0.0;
    d->density_uniform = true;
    return d;
}

CoverageDomain* coverage_domain_create_circle(double cx, double cy, double r,
                                                int n_segments) {
    if (n_segments < 3) n_segments = 36;
    double* xs = (double*)safe_malloc(n_segments * sizeof(double));
    double* ys = (double*)safe_malloc(n_segments * sizeof(double));
    for (int i = 0; i < n_segments; i++) {
        double theta = 2.0 * M_PI * (double)i / (double)n_segments;
        xs[i] = cx + r * cos(theta);
        ys[i] = cy + r * sin(theta);
    }
    CoverageDomain* d = coverage_domain_create_convex(n_segments, xs, ys);
    d->type = REGION_CIRCLE;
    free(xs); free(ys);
    return d;
}

void coverage_domain_free(CoverageDomain* domain) {
    if (!domain) return;
    free(domain->boundary_x);
    free(domain->boundary_y);
    free(domain->density_field);
    free(domain);
}

bool coverage_domain_contains(CoverageDomain* domain, double x, double y) {
    if (!domain) return false;
    /* Quick bounding box check */
    if (x < domain->x_min || x > domain->x_max ||
        y < domain->y_min || y > domain->y_max)
        return false;
    /* Full polygon containment test */
    return point_in_convex_polygon(x, y, domain->boundary_x,
                                     domain->boundary_y,
                                     domain->n_vertices);
}

void coverage_domain_set_uniform_density(CoverageDomain* domain) {
    if (!domain) return;
    domain->density_uniform = true;
    free(domain->density_field);
    domain->density_field = NULL;
    domain->density_grid_nx = 0;
    domain->density_grid_ny = 0;
}

void coverage_domain_set_gaussian_density(CoverageDomain* domain,
                                            double cx, double cy,
                                            double sigma_x, double sigma_y) {
    if (!domain) return;
    domain->density_uniform = false;
    int nx = 50, ny = 50;
    coverage_domain_set_density_grid(domain, nx, ny);
    for (int iy = 0; iy < ny; iy++) {
        for (int ix = 0; ix < nx; ix++) {
            double x = domain->x_min + (ix + 0.5) * domain->dx;
            double y = domain->y_min + (iy + 0.5) * domain->dy;
            double dx_n = (x - cx) / sigma_x;
            double dy_n = (y - cy) / sigma_y;
            double val = exp(-0.5 * (dx_n*dx_n + dy_n*dy_n));
            domain->density_field[iy * nx + ix] = val;
        }
    }
}

void coverage_domain_set_density_grid(CoverageDomain* domain, int nx, int ny) {
    if (!domain || nx <= 0 || ny <= 0) return;
    domain->density_grid_nx = nx;
    domain->density_grid_ny = ny;
    domain->dx = (domain->x_max - domain->x_min) / nx;
    domain->dy = (domain->y_max - domain->y_min) / ny;
    free(domain->density_field);
    domain->density_field = (double*)calloc(nx * ny, sizeof(double));
    if (!domain->density_field) {
        fprintf(stderr, "coverage_domain_set_density_grid: calloc failed\n");
        exit(1);
    }
}

double coverage_domain_sample_density(CoverageDomain* domain, double x, double y) {
    if (!domain) return 0.0;
    if (domain->density_uniform || !domain->density_field) return 1.0;

    int ix = (int)((x - domain->x_min) / domain->dx);
    int iy = (int)((y - domain->y_min) / domain->dy);
    if (ix < 0) ix = 0;
    if (iy < 0) iy = 0;
    if (ix >= domain->density_grid_nx) ix = domain->density_grid_nx - 1;
    if (iy >= domain->density_grid_ny) iy = domain->density_grid_ny - 1;
    return domain->density_field[iy * domain->density_grid_nx + ix];
}

void coverage_domain_print(CoverageDomain* domain) {
    if (!domain) { printf("CoverageDomain: (null)\n"); return; }
    const char* type_names[] = {"CONVEX_POLYGON","RECTANGLE","CIRCLE",
                                  "UNION","CUSTOM"};
    printf("CoverageDomain: type=%s n_vertices=%d "
           "bbox=[%.3f,%.3f]×[%.3f,%.3f] area=%.3f uniform=%s\n",
           type_names[domain->type], domain->n_vertices,
           domain->x_min, domain->x_max, domain->y_min, domain->y_max,
           domain->area, domain->density_uniform ? "yes" : "no");
}

/* ============================================================================
 * L2 Concepts: LocationalProblem
 * ============================================================================ */

/** Default sensing cost: f(d) = d² */
static double default_sensing_cost(double d) { return d * d; }

/** Default density: φ(x,y) = 1 (uniform) */
static double default_density(double x, double y, void* data) {
    (void)x; (void)y; (void)data;
    return 1.0;
}

LocationalProblem* locational_problem_create(CoverageDomain* domain,
                                               int n_agents) {
    LocationalProblem* lp = (LocationalProblem*)calloc(1, sizeof(LocationalProblem));
    if (!lp) { fprintf(stderr, "locational: calloc failed\n"); exit(1); }
    lp->domain = domain;
    lp->n_agents = n_agents;
    lp->agents = (CoverageAgent*)calloc(n_agents, sizeof(CoverageAgent));
    lp->cells = (VoronoiCell*)calloc(n_agents, sizeof(VoronoiCell));
    lp->sensing_cost = default_sensing_cost;
    lp->density = default_density;
    lp->density_data = NULL;
    /* Initialize optimizer inline (avoid leak from create+copy) */
    lp->optimizer.cost_type = COST_CENTROIDAL;
    lp->optimizer.total_cost = INFINITY;
    lp->optimizer.cost_gradient_norm = INFINITY;
    lp->optimizer.iteration = 0;
    lp->optimizer.step_size = 0.05;
    lp->optimizer.converged = false;
    lp->optimizer.tolerance = 1e-6;
    lp->optimizer.cost_history = (double*)safe_malloc(10000 * sizeof(double));
    lp->optimizer.history_length = 0;
    lp->optimizer.history_capacity = 10000;
    /* Initialize agents */
    for (int i = 0; i < n_agents; i++) {
        lp->agents[i].id = i;
        lp->agents[i].x = 0.0;
        lp->agents[i].y = 0.0;
        lp->agents[i].vx = 0.0;
        lp->agents[i].vy = 0.0;
        lp->agents[i].sensing_radius = 1.0;
        lp->agents[i].weight = 1.0;
        lp->agents[i].energy = 100.0;
        lp->agents[i].active = true;
    }
    /* Initialize cells */
    for (int i = 0; i < n_agents; i++) {
        lp->cells[i].generator_id = i;
        lp->cells[i].generator = &lp->agents[i];
        lp->cells[i].n_vertices = 0;
        lp->cells[i].vertices_x = NULL;
        lp->cells[i].vertices_y = NULL;
        lp->cells[i].centroid_x = lp->agents[i].x;
        lp->cells[i].centroid_y = lp->agents[i].y;
        lp->cells[i].mass = 0.0;
        lp->cells[i].area = 0.0;
        lp->cells[i].perimeter = 0.0;
        lp->cells[i].neighbor_ids = NULL;
        lp->cells[i].n_neighbors = 0;
    }
    return lp;
}

void locational_problem_free(LocationalProblem* prob) {
    if (!prob) return;
    for (int i = 0; i < prob->n_agents; i++) {
        voronoi_cell_free(&prob->cells[i]);
    }
    free(prob->agents);
    free(prob->cells);
    free(prob->optimizer.cost_history);
    free(prob);
}

void locational_problem_set_sensing_cost(LocationalProblem* prob,
                                           double (*f)(double)) {
    if (prob && f) prob->sensing_cost = f;
}

void locational_problem_set_density(LocationalProblem* prob,
                                      double (*phi)(double, double, void*),
                                      void* data) {
    if (!prob) return;
    if (phi) {
        prob->density = phi;
        prob->density_data = data;
    }
}

void locational_problem_init_random(LocationalProblem* prob) {
    if (!prob || !prob->domain) return;
    double xmin = prob->domain->x_min, xmax = prob->domain->x_max;
    double ymin = prob->domain->y_min, ymax = prob->domain->y_max;
    for (int i = 0; i < prob->n_agents; i++) {
        prob->agents[i].x = xmin + (xmax - xmin) * ((double)rand() / RAND_MAX);
        prob->agents[i].y = ymin + (ymax - ymin) * ((double)rand() / RAND_MAX);
    }
}

void locational_problem_init_grid(LocationalProblem* prob, int nx, int ny) {
    if (!prob || !prob->domain || nx < 1 || ny < 1) return;
    double xmin = prob->domain->x_min, xmax = prob->domain->x_max;
    double ymin = prob->domain->y_min, ymax = prob->domain->y_max;
    double dx = (nx > 1) ? (xmax - xmin) / (nx - 1) : 0.0;
    double dy = (ny > 1) ? (ymax - ymin) / (ny - 1) : 0.0;
    for (int i = 0; i < prob->n_agents; i++) {
        int row = i / nx;
        int col = i % nx;
        if (row >= ny) {
            /* Extra agents get random positions */
            prob->agents[i].x = xmin + (xmax - xmin) * ((double)rand() / RAND_MAX);
            prob->agents[i].y = ymin + (ymax - ymin) * ((double)rand() / RAND_MAX);
        } else {
            prob->agents[i].x = xmin + col * dx;
            prob->agents[i].y = ymin + row * dy;
        }
    }
}

double locational_problem_evaluate_cost(LocationalProblem* prob) {
    /* H(P,V) = Σ_i ∫_{V_i} f(||q - p_i||) φ(q) dq */
    if (!prob || !prob->domain) return INFINITY;

    double total = 0.0;
    for (int i = 0; i < prob->n_agents; i++) {
        VoronoiCell* cell = &prob->cells[i];
        if (cell->n_vertices < 3) continue;

        /* Integrate f(||q-p_i||)·φ(q) over V_i using triangle decomposition */
        int n_tri = cell->n_vertices - 2;
        if (n_tri < 1) continue;
        int* tris = (int*)safe_malloc(n_tri * 3 * sizeof(int));
        int tri_count = triangulate_convex_polygon(cell->vertices_x,
                                                     cell->vertices_y,
                                                     cell->n_vertices, tris);
        for (int t = 0; t < tri_count; t++) {
            int i0 = tris[t*3], i1 = tris[t*3+1], i2 = tris[t*3+2];
            /* 7-point Gauss-Legendre over triangle */
            double xi1[7], xi2[7], w[7];
            gauss_legendre_triangle_nodes(7, xi1, xi2, w);
            double tri_area = triangle_area(cell->vertices_x[i0],
                                              cell->vertices_y[i0],
                                              cell->vertices_x[i1],
                                              cell->vertices_y[i1],
                                              cell->vertices_x[i2],
                                              cell->vertices_y[i2]);
            double integ = 0.0;
            for (int gp = 0; gp < 7; gp++) {
                /* Map barycentric (ξ1, ξ2) to Cartesian */
                double qx = cell->vertices_x[i0] * (1 - xi1[gp] - xi2[gp])
                          + cell->vertices_x[i1] * xi1[gp]
                          + cell->vertices_x[i2] * xi2[gp];
                double qy = cell->vertices_y[i0] * (1 - xi1[gp] - xi2[gp])
                          + cell->vertices_y[i1] * xi1[gp]
                          + cell->vertices_y[i2] * xi2[gp];
                double d = distance_2d(prob->agents[i].x, prob->agents[i].y,
                                         qx, qy);
                double fval = prob->sensing_cost(d);
                double phival = (prob->density) ? prob->density(qx, qy, prob->density_data) : 1.0;
                integ += w[gp] * fval * phival;
            }
            total += tri_area * integ;
        }
        free(tris);
    }
    return total;
}

void locational_problem_compute_voronoi(LocationalProblem* prob) {
    if (!prob || !prob->domain || prob->n_agents < 1) return;

    double* xs = (double*)safe_malloc(prob->n_agents * sizeof(double));
    double* ys = (double*)safe_malloc(prob->n_agents * sizeof(double));
    for (int i = 0; i < prob->n_agents; i++) {
        xs[i] = prob->agents[i].x;
        ys[i] = prob->agents[i].y;
    }

    for (int i = 0; i < prob->n_agents; i++) {
        voronoi_cell_free(&prob->cells[i]);
        prob->cells[i].generator_id = i;
        prob->cells[i].generator = &prob->agents[i];
        /* Allocate buffers for cell vertices */
        int max_v = 256;
        prob->cells[i].vertices_x = (double*)safe_malloc(max_v * sizeof(double));
        prob->cells[i].vertices_y = (double*)safe_malloc(max_v * sizeof(double));
        int nv = voronoi_cell_compute(xs[i], ys[i], xs, ys,
                                        prob->n_agents, i,
                                        prob->domain->boundary_x,
                                        prob->domain->boundary_y,
                                        prob->domain->n_vertices,
                                        prob->cells[i].vertices_x,
                                        prob->cells[i].vertices_y, max_v);
        prob->cells[i].n_vertices = nv;
        if (nv > 0) {
            prob->cells[i].area = polygon_area(prob->cells[i].vertices_x,
                                                 prob->cells[i].vertices_y, nv);
            prob->cells[i].perimeter = polygon_perimeter(prob->cells[i].vertices_x,
                                                           prob->cells[i].vertices_y,
                                                           nv);
        }
    }

    /* Compute centroids and masses */
    for (int i = 0; i < prob->n_agents; i++) {
        voronoi_cell_compute_centroid(&prob->cells[i], prob->density,
                                        prob->density_data);
        voronoi_cell_compute_mass(&prob->cells[i], prob->density,
                                    prob->density_data);
    }

    free(xs); free(ys);
}

void locational_problem_print(LocationalProblem* prob) {
    if (!prob) { printf("LocationalProblem: (null)\n"); return; }
    printf("LocationalProblem: n_agents=%d cost=%.6f iter=%d\n",
           prob->n_agents,
           prob->optimizer.total_cost,
           prob->optimizer.iteration);
    for (int i = 0; i < prob->n_agents; i++) {
        printf("  Agent %d: pos=(%.4f,%.4f) cell_vertices=%d "
               "centroid=(%.4f,%.4f) mass=%.4f\n",
               i, prob->agents[i].x, prob->agents[i].y,
               prob->cells[i].n_vertices,
               prob->cells[i].centroid_x, prob->cells[i].centroid_y,
               prob->cells[i].mass);
    }
}

/* ============================================================================
 * L2 Concepts: CoverageOptimizer
 * ============================================================================ */

CoverageOptimizer* coverage_optimizer_create(CostFunctionalType type) {
    CoverageOptimizer* opt = (CoverageOptimizer*)safe_malloc(sizeof(CoverageOptimizer));
    opt->cost_type = type;
    opt->total_cost = INFINITY;
    opt->cost_gradient_norm = INFINITY;
    opt->iteration = 0;
    opt->step_size = 0.05;
    opt->converged = false;
    opt->tolerance = 1e-6;
    opt->cost_history = (double*)safe_malloc(10000 * sizeof(double));
    opt->history_length = 0;
    opt->history_capacity = 10000;
    return opt;
}

void coverage_optimizer_free(CoverageOptimizer* opt) {
    if (!opt) return;
    free(opt->cost_history);
    free(opt);
}

void coverage_optimizer_record_cost(CoverageOptimizer* opt, double cost) {
    if (!opt) return;
    if (opt->cost_history && opt->history_length < opt->history_capacity) {
        opt->cost_history[opt->history_length++] = cost;
    }
    opt->total_cost = cost;
}

bool coverage_optimizer_check_convergence(CoverageOptimizer* opt) {
    if (!opt) return false;
    if (opt->history_length < 2) return false;
    double prev = opt->cost_history[opt->history_length - 2];
    double curr = opt->cost_history[opt->history_length - 1];
    double rel_change = fabs(curr - prev) / (fabs(prev) + 1e-15);
    opt->converged = (rel_change < opt->tolerance);
    return opt->converged;
}

void coverage_optimizer_print(CoverageOptimizer* opt) {
    if (!opt) { printf("CoverageOptimizer: (null)\n"); return; }
    const char* type_names[] = {"CENTROIDAL","WEIGHTED","DISCRETE","POWER"};
    printf("CoverageOptimizer: type=%s cost=%.8f grad_norm=%.8f "
           "iter=%d converged=%s\n",
           type_names[opt->cost_type], opt->total_cost,
           opt->cost_gradient_norm, opt->iteration,
           opt->converged ? "yes" : "no");
}
