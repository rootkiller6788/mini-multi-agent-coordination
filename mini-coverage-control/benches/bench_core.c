/* Micro-benchmarks for coverage control core operations.
 * Measures throughput of Voronoi computation, Lloyd iteration, and
 * density evaluation as a function of agent count and domain resolution.
 */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include "coverage_core.h"
#include "coverage_geometry.h"
#include "coverage_lloyd.h"
#include "coverage_density.h"

static double wall_time(void) {
    return (double)clock() / CLOCKS_PER_SEC;
}

int main(void) {
    printf("Coverage Control Benchmarks\n");
    printf("==========================\n\n");

    CoverageDomain* d = coverage_domain_create_rectangle(0, 10, 0, 10);

    /* Benchmark: Voronoi computation vs agent count */
    printf("%-12s %10s %10s %10s\n", "N agents", "Voronoi(ms)", "Lloyd/iter", "Cost(us)");
    printf("----------------------------------------------\n");

    int agent_counts[] = {2, 5, 10, 20, 50};
    for (int idx = 0; idx < 5; idx++) {
        int n = agent_counts[idx];
        LocationalProblem* lp = locational_problem_create(d, n);
        locational_problem_init_random(lp);

        /* Voronoi benchmark */
        double t0 = wall_time();
        for (int rep = 0; rep < 100; rep++) {
            locational_problem_compute_voronoi(lp);
        }
        double t_voronoi = (wall_time() - t0) / 100.0 * 1000.0;

        /* Lloyd iteration benchmark */
        LloydConfig cfg = lloyd_config_default();
        cfg.max_iterations = 1;
        double t1 = wall_time();
        for (int rep = 0; rep < 100; rep++) {
            lloyd_iteration(lp, &cfg);
        }
        double t_lloyd = (wall_time() - t1) / 100.0 * 1000.0;

        /* Cost evaluation benchmark */
        double t2 = wall_time();
        for (int rep = 0; rep < 100; rep++) {
            locational_problem_evaluate_cost(lp);
        }
        double t_cost = (wall_time() - t2) / 100.0 * 1000.0;

        printf("%-12d %10.3f %10.3f %10.3f\n",
               n, t_voronoi, t_lloyd, t_cost * 1000.0);

        locational_problem_free(lp);
    }

    coverage_domain_free(d);

    /* Geometry benchmark */
    printf("\nGeometry Primitives:\n");
    int reps = 100000;
    double t3 = wall_time();
    double acc = 0.0;
    for (int i = 0; i < reps; i++) {
        acc += distance_2d(i*0.01, i*0.02, i*0.03, i*0.04);
    }
    double t_dist = (wall_time() - t3) / reps * 1e9;
    printf("  distance_2d:        %.1f ns/call  (acc=%.1f)\n", t_dist, acc);

    double xs[] = {0,2,2,0}, ys[] = {0,0,2,2};
    double t4 = wall_time();
    for (int i = 0; i < reps; i++) {
        acc += polygon_area(xs, ys, 4);
    }
    double t_area = (wall_time() - t4) / reps * 1e9;
    printf("  polygon_area (4-gon): %.1f ns/call\n", t_area);

    /* Density benchmark */
    printf("\nDensity Evaluation:\n");
    DensityFunction* df = density_create_gmm(5);
    for (int k = 0; k < 5; k++) {
        density_gmm_add_component(df, 0.2, k*2.0, k*2.0, 1.0, 1.0, 0.0);
    }
    double t5 = wall_time();
    for (int i = 0; i < reps; i++) {
        acc += density_evaluate(df, i*0.001, i*0.002);
    }
    double t_dens = (wall_time() - t5) / reps * 1e9;
    printf("  GMM(5) evaluate:    %.1f ns/call\n", t_dens);
    density_free(df);
    (void)acc;

    printf("\nDone.\n");
    return 0;
}
