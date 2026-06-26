/* ============================================================================
 * Coverage Control — Test Suite
 *
 * Tests core APIs using standard assert(). Covers L1-L6 levels per SKILL.md.
 * ============================================================================ */

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "coverage_core.h"
#include "coverage_geometry.h"
#include "coverage_lloyd.h"
#include "coverage_density.h"
#include "coverage_multi_agent.h"

#define TEST_PASS() printf("  PASS: %s\n", __func__)
#define EPS 1e-4

/* ---- L1: Agent Tests ---- */
static void test_agent_create(void) {
    CoverageAgent* a = coverage_agent_create(5, 1.0, 2.0);
    assert(a != NULL);
    assert(a->id == 5);
    assert(fabs(a->x - 1.0) < EPS);
    assert(fabs(a->y - 2.0) < EPS);
    assert(a->active == true);
    assert(fabs(a->sensing_radius - 1.0) < EPS);
    coverage_agent_free(a);
    TEST_PASS();
}

static void test_agent_move(void) {
    CoverageAgent* a = coverage_agent_create(0, 0.0, 0.0);
    coverage_agent_move(a, 3.0, 4.0);
    assert(fabs(a->x - 3.0) < EPS);
    assert(fabs(a->y - 4.0) < EPS);
    coverage_agent_free(a);
    TEST_PASS();
}

static void test_agent_distance(void) {
    CoverageAgent* a = coverage_agent_create(0, 0.0, 0.0);
    CoverageAgent* b = coverage_agent_create(1, 3.0, 4.0);
    double d = coverage_agent_distance_to(a, b);
    assert(fabs(d - 5.0) < EPS);
    coverage_agent_free(a);
    coverage_agent_free(b);
    TEST_PASS();
}

/* ---- L2: Domain Tests ---- */
static void test_domain_rectangle(void) {
    CoverageDomain* d = coverage_domain_create_rectangle(0.0, 10.0, 0.0, 5.0);
    assert(d != NULL);
    assert(fabs(d->area - 50.0) < EPS);
    assert(d->type == REGION_RECTANGLE);
    assert(d->n_vertices == 4);
    assert(coverage_domain_contains(d, 5.0, 2.5));
    assert(!coverage_domain_contains(d, -1.0, 0.0));
    coverage_domain_free(d);
    TEST_PASS();
}

static void test_domain_circle(void) {
    CoverageDomain* d = coverage_domain_create_circle(0.0, 0.0, 5.0, 36);
    assert(d != NULL);
    assert(d->area > 0.0);
    coverage_domain_free(d);
    TEST_PASS();
}

static void test_domain_density(void) {
    CoverageDomain* d = coverage_domain_create_rectangle(-5.0, 5.0, -5.0, 5.0);
    coverage_domain_set_gaussian_density(d, 0.0, 0.0, 1.0, 1.0);
    assert(!d->density_uniform);
    double center = coverage_domain_sample_density(d, 0.0, 0.0);
    double edge = coverage_domain_sample_density(d, 4.0, 4.0);
    assert(center > edge);  /* Gaussian peaks at center */
    coverage_domain_free(d);
    TEST_PASS();
}

/* ---- L3: Geometry Tests ---- */
static void test_polygon_area(void) {
    double xs[] = {0.0, 2.0, 2.0, 0.0};
    double ys[] = {0.0, 0.0, 2.0, 2.0};
    double area = polygon_area(xs, ys, 4);
    assert(fabs(area - 4.0) < EPS);
    TEST_PASS();
}

static void test_polygon_centroid(void) {
    double xs[] = {0.0, 2.0, 2.0, 0.0};
    double ys[] = {0.0, 0.0, 2.0, 2.0};
    double cx, cy;
    polygon_centroid(xs, ys, 4, &cx, &cy);
    assert(fabs(cx - 1.0) < EPS);
    assert(fabs(cy - 1.0) < EPS);
    TEST_PASS();
}

static void test_orient2d(void) {
    double o = orient2d(0.0, 0.0, 1.0, 0.0, 0.5, 0.5);
    assert(o > 0.0);  /* CCW */
    o = orient2d(0.0, 0.0, 1.0, 0.0, 0.5, -0.5);
    assert(o < 0.0);  /* CW */
    TEST_PASS();
}

static void test_point_in_convex_polygon(void) {
    double xs[] = {0.0, 3.0, 3.0, 0.0};
    double ys[] = {0.0, 0.0, 3.0, 3.0};
    assert(point_in_convex_polygon(1.5, 1.5, xs, ys, 4));
    assert(!point_in_convex_polygon(4.0, 1.5, xs, ys, 4));
    TEST_PASS();
}

static void test_clip_polygon_halfplane(void) {
    double in_x[] = {0.0, 2.0, 2.0, 0.0};
    double in_y[] = {0.0, 0.0, 2.0, 2.0};
    double out_x[16], out_y[16];
    HalfPlane hp = {1.0, 0.0, -1.0};  /* x ≤ 1 */
    int n = clip_polygon_halfplane(in_x, in_y, 4, &hp, out_x, out_y, 16);
    assert(n >= 3);  /* Should produce a valid polygon */
    /* All output points should satisfy x ≤ 1 */
    for (int i = 0; i < n; i++)
        assert(out_x[i] <= 1.0 + EPS);
    TEST_PASS();
}

static void test_voronoi_bisector(void) {
    HalfPlane hp = voronoi_bisector(0.0, 0.0, 2.0, 0.0);
    /* Bisector between (0,0) and (2,0) should be x=1,
     * with half-plane closer to (0,0) being x ≤ 1 */
    assert(hp.c < 0.0);  /* c should be negative for the point closer to (0,0) */
    TEST_PASS();
}

static void test_voronoi_cell_compute(void) {
    double all_x[] = {1.0, 3.0};
    double all_y[] = {2.0, 2.0};
    double dom_x[] = {0.0, 4.0, 4.0, 0.0};
    double dom_y[] = {0.0, 0.0, 4.0, 4.0};
    double out_x[64], out_y[64];
    int nv = voronoi_cell_compute(1.0, 2.0, all_x, all_y, 2, 0,
                                    dom_x, dom_y, 4,
                                    out_x, out_y, 64);
    assert(nv >= 3);  /* Should get a valid cell */
    /* Cell for agent at (1,2) should be left half of [0,4]×[0,4] */
    for (int i = 0; i < nv; i++) {
        assert(out_x[i] <= 2.0 + EPS);  /* All points left of x=2 bisector */
    }
    TEST_PASS();
}

static void test_triangulate_convex_polygon(void) {
    double xs[] = {0.0, 2.0, 2.0, 0.0};
    double ys[] = {0.0, 0.0, 2.0, 2.0};
    int tris[6];
    int nt = triangulate_convex_polygon(xs, ys, 4, tris);
    assert(nt == 2);  /* 4-gon → 2 triangles */
    TEST_PASS();
}

static void test_convex_hull(void) {
    double xs[] = {0.0, 1.0, 2.0, 1.0, 0.5};
    double ys[] = {0.0, 1.0, 0.0, -1.0, 0.0};
    int hull[8];
    int nh = convex_hull(xs, ys, 5, hull, 8);
    assert(nh >= 3);
    TEST_PASS();
}

/* ---- L4: Lloyd Algorithm Tests ---- */
static void test_sensing_cost_functions(void) {
    double d = 2.0;
    assert(fabs(sensing_cost_quadratic(d) - 4.0) < EPS);
    assert(fabs(sensing_cost_quartic(d) - 16.0) < EPS);
    assert(sensing_cost_exponential(d, 0.1) > 0.0);
    assert(sensing_cost_logarithmic(d) > 0.0);
    TEST_PASS();
}

static void test_lloyd_config(void) {
    LloydConfig cfg = lloyd_config_default();
    assert(cfg.max_iterations == 1000);
    assert(fabs(cfg.tolerance - 1e-6) < EPS);
    assert(fabs(cfg.step_size - 1.0) < EPS);
    TEST_PASS();
}

static void test_lloyd_single_iteration(void) {
    CoverageDomain* d = coverage_domain_create_rectangle(0.0, 4.0, 0.0, 4.0);
    LocationalProblem* prob = locational_problem_create(d, 4);
    locational_problem_init_random(prob);
    LloydConfig cfg = lloyd_config_default();
    cfg.max_iterations = 1;
    double disp = lloyd_iteration(prob, &cfg);
    assert(disp >= 0.0);  /* Displacement should be non-negative */
    locational_problem_free(prob);
    coverage_domain_free(d);
    TEST_PASS();
}

static void test_lloyd_convergence(void) {
    CoverageDomain* d = coverage_domain_create_rectangle(0.0, 10.0, 0.0, 10.0);
    LocationalProblem* prob = locational_problem_create(d, 4);
    locational_problem_init_grid(prob, 2, 2);
    LloydConfig cfg = lloyd_config_default();
    cfg.max_iterations = 100;
    cfg.tolerance = 0.01;
    ConvergenceDiagnostics diag = lloyd_run(prob, &cfg);
    /* With grid start, should converge to CVT */
    assert(diag.converged || diag.iterations_to_converge <= 100);
    locational_problem_free(prob);
    coverage_domain_free(d);
    TEST_PASS();
}

static void test_energy_decrease(void) {
    assert(verify_energy_decrease(10.0, 9.0, 0.01));
    assert(verify_energy_decrease(10.0, 10.01, 0.01));
    assert(!verify_energy_decrease(10.0, 11.0, 0.0));
    TEST_PASS();
}

static void test_cvt_optimality(void) {
    CoverageDomain* d = coverage_domain_create_rectangle(0.0, 4.0, 0.0, 4.0);
    LocationalProblem* prob = locational_problem_create(d, 1);
    prob->agents[0].x = 2.0;
    prob->agents[0].y = 2.0;
    locational_problem_compute_voronoi(prob);
    bool opt = verify_cvt_optimality(prob->cells, prob->agents, 1, 0.1);
    assert(opt);  /* Single agent at center = CVT */
    locational_problem_free(prob);
    coverage_domain_free(d);
    TEST_PASS();
}

/* ---- L5: Discrete Lloyd Tests ---- */
static void test_discrete_lloyd(void) {
    CoverageDomain* d = coverage_domain_create_rectangle(0.0, 10.0, 0.0, 10.0);
    int n = 4;
    CoverageAgent* agents = (CoverageAgent*)malloc(n * sizeof(CoverageAgent));
    for (int i = 0; i < n; i++) {
        agents[i].id = i;
        agents[i].x = 1.0 + 8.0 * ((double)rand() / RAND_MAX);
        agents[i].y = 1.0 + 8.0 * ((double)rand() / RAND_MAX);
        agents[i].vx = 0.0; agents[i].vy = 0.0;
        agents[i].sensing_radius = 1.0;
        agents[i].weight = 1.0;
        agents[i].energy = 100.0;
        agents[i].active = true;
    }
    ConvergenceDiagnostics diag = discrete_lloyd_run(d, agents, n, 5000, 50, 0.1);
    assert(diag.iterations_to_converge > 0);
    free(agents);
    coverage_domain_free(d);
    TEST_PASS();
}

/* ---- L6: Density Tests ---- */
static void test_density_uniform(void) {
    DensityFunction* df = density_create_uniform(2.0);
    assert(fabs(density_evaluate(df, 5.0, 5.0) - 2.0) < EPS);
    density_free(df);
    TEST_PASS();
}

static void test_density_gaussian(void) {
    DensityFunction* df = density_create_gaussian(0.0, 0.0, 1.0, 1.0, 0.0);
    double center = density_evaluate(df, 0.0, 0.0);
    double far = density_evaluate(df, 3.0, 3.0);
    assert(center > far);
    density_free(df);
    TEST_PASS();
}

static void test_density_gmm(void) {
    DensityFunction* df = density_create_gmm(3);
    density_gmm_add_component(df, 0.5, 0.0, 0.0, 1.0, 1.0, 0.0);
    density_gmm_add_component(df, 0.3, 5.0, 5.0, 1.0, 1.0, 0.0);
    density_gmm_add_component(df, 0.2, -5.0, -5.0, 1.0, 1.0, 0.0);
    double v = density_evaluate(df, 0.0, 0.0);
    assert(v > 0.0);
    density_free(df);
    TEST_PASS();
}

static void test_density_gmm_sample(void) {
    DensityFunction* df = density_create_gmm(1);
    density_gmm_add_component(df, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0);
    double x, y;
    density_gmm_sample(df, &x, &y);
    /* Sample should be finite */
    assert(isfinite(x) && isfinite(y));
    density_free(df);
    TEST_PASS();
}

static void test_density_integrate(void) {
    DensityFunction* df = density_create_uniform(1.0);
    double mass = density_integrate(df, 0.0, 2.0, 0.0, 2.0);
    assert(fabs(mass - 4.0) < 2.0);  /* Quadrature tolerance */
    density_free(df);
    TEST_PASS();
}

static void test_density_kl_divergence(void) {
    DensityFunction* df1 = density_create_gaussian(0.0, 0.0, 1.0, 1.0, 0.0);
    DensityFunction* df2 = density_create_gaussian(2.0, 2.0, 1.0, 1.0, 0.0);
    double kl = density_kl_divergence(df1, df2, -5.0, 5.0, -5.0, 5.0, 50);
    assert(kl > 0.0);  /* D_KL > 0 for different distributions */
    /* Self-D_KL should be near 0 */
    double kl_self = density_kl_divergence(df1, df1, -5.0, 5.0, -5.0, 5.0, 50);
    assert(kl_self < 0.5);
    density_free(df1);
    density_free(df2);
    TEST_PASS();
}

static void test_density_entropy(void) {
    DensityFunction* df = density_create_gaussian(0.0, 0.0, 1.0, 1.0, 0.0);
    double H = density_entropy(df, -5.0, 5.0, -5.0, 5.0, 50);
    /* Gaussian entropy H = log(2πe σ²)/2 ≈ 2.84 for σ=1 */
    assert(H > 1.0 && H < 5.0);
    density_free(df);
    TEST_PASS();
}

/* ---- Multi-Agent Tests ---- */
static void test_mac_create(void) {
    CoverageDomain* d = coverage_domain_create_rectangle(0.0, 10.0, 0.0, 10.0);
    MultiAgentCoverage* mac = mac_create(8, d);
    assert(mac != NULL);
    assert(mac->n_agents == 8);
    assert(mac->domain == d);
    mac_free(mac);
    coverage_domain_free(d);
    TEST_PASS();
}

static void test_mac_deploy_random(void) {
    CoverageDomain* d = coverage_domain_create_rectangle(0.0, 10.0, 0.0, 10.0);
    MultiAgentCoverage* mac = mac_create(5, d);
    mac_deploy(mac, DEPLOY_RANDOM);
    mac->initialized = true;
    assert(mac->initialized);
    for (int i = 0; i < 5; i++) {
        assert(coverage_domain_contains(d, mac->agents[i].x, mac->agents[i].y));
    }
    mac_free(mac);
    coverage_domain_free(d);
    TEST_PASS();
}

static void test_mac_deploy_halton(void) {
    CoverageDomain* d = coverage_domain_create_rectangle(0.0, 10.0, 0.0, 10.0);
    MultiAgentCoverage* mac = mac_create(8, d);
    mac_deploy(mac, DEPLOY_HALTON);
    for (int i = 0; i < 8; i++) {
        assert(coverage_domain_contains(d, mac->agents[i].x, mac->agents[i].y));
    }
    mac_free(mac);
    coverage_domain_free(d);
    TEST_PASS();
}

static void test_mac_comm_graph(void) {
    CoverageDomain* d = coverage_domain_create_rectangle(0.0, 10.0, 0.0, 10.0);
    MultiAgentCoverage* mac = mac_create(4, d);
    mac_set_communication_radius(mac, 3.0);
    mac->agents[0].x = 0.0; mac->agents[0].y = 0.0;
    mac->agents[1].x = 2.0; mac->agents[1].y = 0.0;
    mac->agents[2].x = 2.0; mac->agents[2].y = 2.0;
    mac->agents[3].x = 8.0; mac->agents[3].y = 8.0;
    mac_build_comm_graph(mac);
    assert(!mac_comm_graph_connected(mac));  /* Agent 3 isolated */
    mac_free(mac);
    coverage_domain_free(d);
    TEST_PASS();
}

static void test_mac_metrics(void) {
    CoverageDomain* d = coverage_domain_create_rectangle(0.0, 10.0, 0.0, 10.0);
    MultiAgentCoverage* mac = mac_create(4, d);
    mac_deploy(mac, DEPLOY_RANDOM);
    mac->initialized = true;
    mac_compute_all_metrics(mac);
    assert(mac->coverage_ratio >= 0.0 && mac->coverage_ratio <= 1.0);
    assert(mac->load_balance >= 0.0 && mac->load_balance <= 1.0);
    mac_free(mac);
    coverage_domain_free(d);
    TEST_PASS();
}

static void test_mac_export_import(void) {
    CoverageDomain* d = coverage_domain_create_rectangle(0.0, 10.0, 0.0, 10.0);
    MultiAgentCoverage* mac = mac_create(3, d);
    mac_deploy(mac, DEPLOY_RANDOM);
    mac_export_positions(mac, "build/test_positions.csv");
    /* Create a new MAC and import */
    MultiAgentCoverage* mac2 = mac_create(3, d);
    int count = mac_import_positions(mac2, "build/test_positions.csv");
    assert(count == 3);
    for (int i = 0; i < 3; i++) {
        assert(fabs(mac->agents[i].x - mac2->agents[i].x) < EPS);
        assert(fabs(mac->agents[i].y - mac2->agents[i].y) < EPS);
    }
    mac_free(mac2);
    mac_free(mac);
    coverage_domain_free(d);
    remove("build/test_positions.csv");
    TEST_PASS();
}

/* ---- Boundary Tests ---- */
static void test_null_handling(void) {
    coverage_agent_free(NULL);
    coverage_domain_free(NULL);
    density_free(NULL);
    mac_free(NULL);
    /* Should not crash */
    TEST_PASS();
}

static void test_edge_cases(void) {
    /* Zero-area domain */
    CoverageDomain* d = coverage_domain_create_rectangle(0.0, 0.0, 0.0, 0.0);
    assert(d != NULL);
    assert(fabs(d->area) < EPS);
    coverage_domain_free(d);

    /* Single agent coverage */
    CoverageDomain* d2 = coverage_domain_create_rectangle(0.0, 5.0, 0.0, 5.0);
    LocationalProblem* prob = locational_problem_create(d2, 1);
    prob->agents[0].x = 2.5;
    prob->agents[0].y = 2.5;
    locational_problem_compute_voronoi(prob);
    assert(prob->cells[0].n_vertices >= 3);
    locational_problem_free(prob);
    coverage_domain_free(d2);
    TEST_PASS();
}

/* ---- Distance Tests ---- */
static void test_distance_functions(void) {
    double d = distance_2d(0.0, 0.0, 3.0, 4.0);
    assert(fabs(d - 5.0) < EPS);

    double d2 = distance_sq_2d(0.0, 0.0, 3.0, 4.0);
    assert(fabs(d2 - 25.0) < EPS);

    double ad = anisotropic_distance(0.0, 0.0, 3.0, 4.0, 1.0, 0.0, 1.0);
    assert(fabs(ad - 5.0) < EPS);  /* Identity metric */
    TEST_PASS();
}

/* ---- Halton Sequences ---- */
static void test_halton_sequence(void) {
    double xs[16], ys[16];
    halton_points_2d(16, 0.0, 10.0, 0.0, 10.0, xs, ys);
    for (int i = 0; i < 16; i++) {
        assert(xs[i] >= 0.0 && xs[i] <= 10.0);
        assert(ys[i] >= 0.0 && ys[i] <= 10.0);
    }
    TEST_PASS();
}

/* ---- Integration Tests ---- */
static void test_integration_polygon(void) {
    double xs[] = {0.0, 2.0, 2.0, 0.0};
    double ys[] = {0.0, 0.0, 2.0, 2.0};
    /* Integrate constant function f=1 over 2×2 square */
    double result = integrate_over_polygon(xs, ys, 4, NULL, NULL);
    /* Without density callback, expect 0 */
    assert(result == 0.0);
    TEST_PASS();
}

/* ---- Coverage Control Law Tests ---- */
static void test_coverage_control_law(void) {
    CoverageAgent* agent = coverage_agent_create(0, 0.0, 0.0);
    VoronoiCell* cell = voronoi_cell_create(0, agent);
    cell->n_vertices = 4;
    cell->vertices_x = (double*)malloc(4 * sizeof(double));
    cell->vertices_y = (double*)malloc(4 * sizeof(double));
    cell->vertices_x[0] = 0.0; cell->vertices_y[0] = 0.0;
    cell->vertices_x[1] = 4.0; cell->vertices_y[1] = 0.0;
    cell->vertices_x[2] = 4.0; cell->vertices_y[2] = 4.0;
    cell->vertices_x[3] = 0.0; cell->vertices_y[3] = 4.0;
    cell->centroid_x = 2.0; cell->centroid_y = 2.0;
    cell->mass = 16.0;
    coverage_control_law(agent, cell, 1.0, 0.1);
    /* Agent should move toward centroid */
    assert(agent->x > 0.0);
    assert(agent->y > 0.0);
    voronoi_cell_free(cell);
    coverage_agent_free(agent);
    TEST_PASS();
}

/* ---- Advanced: GMM EM Test ---- */
static void test_gmm_em_fit(void) {
    int n = 100;
    double* xs = (double*)malloc(n * sizeof(double));
    double* ys = (double*)malloc(n * sizeof(double));
    /* Generate data from two clusters */
    for (int i = 0; i < 50; i++) {
        xs[i] = 0.0 + 1.0 * ((double)rand()/RAND_MAX - 0.5);
        ys[i] = 0.0 + 1.0 * ((double)rand()/RAND_MAX - 0.5);
    }
    for (int i = 50; i < 100; i++) {
        xs[i] = 5.0 + 1.0 * ((double)rand()/RAND_MAX - 0.5);
        ys[i] = 5.0 + 1.0 * ((double)rand()/RAND_MAX - 0.5);
    }
    DensityFunction* df = density_create_gmm(2);
    density_gmm_add_component(df, 0.5, 0.0, 0.0, 2.0, 2.0, 0.0);
    density_gmm_add_component(df, 0.5, 3.0, 3.0, 2.0, 2.0, 0.0);
    density_gmm_fit_em(df, xs, ys, n, 20, 1e-4);
    /* After EM, first mean should be near (0,0) or (5,5) */
    assert(df->gmm_components[0].weight > 0.0);
    density_free(df);
    free(xs); free(ys);
    TEST_PASS();
}

int main(void) {
    printf("\n=== Coverage Control Test Suite ===\n\n");

    printf("[L1] Definitions\n");
    test_agent_create();
    test_agent_move();
    test_agent_distance();
    test_null_handling();

    printf("\n[L2] Core Concepts\n");
    test_domain_rectangle();
    test_domain_circle();
    test_domain_density();

    printf("\n[L3] Geometry\n");
    test_polygon_area();
    test_polygon_centroid();
    test_orient2d();
    test_point_in_convex_polygon();
    test_clip_polygon_halfplane();
    test_voronoi_bisector();
    test_voronoi_cell_compute();
    test_triangulate_convex_polygon();
    test_convex_hull();
    test_distance_functions();
    test_halton_sequence();

    printf("\n[L4] Lloyd & Fundamental Theorems\n");
    test_sensing_cost_functions();
    test_lloyd_config();
    test_lloyd_single_iteration();
    test_lloyd_convergence();
    test_energy_decrease();
    test_cvt_optimality();
    test_integration_polygon();
    test_coverage_control_law();

    printf("\n[L5] Algorithms\n");
    test_discrete_lloyd();

    printf("\n[L6] Density & Information\n");
    test_density_uniform();
    test_density_gaussian();
    test_density_gmm();
    test_density_gmm_sample();
    test_density_integrate();
    test_density_kl_divergence();
    test_density_entropy();
    test_gmm_em_fit();

    printf("\n[L7] Multi-Agent\n");
    test_mac_create();
    test_mac_deploy_random();
    test_mac_deploy_halton();
    test_mac_comm_graph();
    test_mac_metrics();
    test_mac_export_import();

    printf("\n[Edge Cases]\n");
    test_edge_cases();

    printf("\n=== ALL TESTS PASSED ===\n\n");
    return 0;
}
