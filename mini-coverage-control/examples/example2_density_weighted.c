/* Example 2: Density-Weighted Coverage Control
 *
 * Demonstrates coverage with non-uniform density φ(q). Agents concentrate
 * in high-density regions (modeling e.g., pollution hotspots, high-crime
 * areas, wildfire risk zones).
 *
 * The density is a Gaussian mixture with two peaks, simulating two
 * high-priority regions in the domain. Agents automatically allocate
 * more sensing resources to these regions.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "coverage_core.h"
#include "coverage_geometry.h"
#include "coverage_lloyd.h"
#include "coverage_density.h"

static DensityFunction* g_density = NULL;

/* Density callback: two Gaussian peaks */
static double bimodal_density(double x, double y, void* data) {
    (void)data;
    /* Peak 1 at (2.5, 2.5) with σ=1.5 */
    double d1 = (x-2.5)*(x-2.5) + (y-2.5)*(y-2.5);
    double p1 = exp(-d1 / (2.0 * 1.5 * 1.5));
    /* Peak 2 at (7.5, 7.5) with σ=2.0 */
    double d2 = (x-7.5)*(x-7.5) + (y-7.5)*(y-7.5);
    double p2 = 0.7 * exp(-d2 / (2.0 * 2.0 * 2.0));
    return p1 + p2;
}

static double bimodal_density_phi(double x, double y, void* data) {
    return bimodal_density(x, y, data);
}

int main(void) {
    printf("==========================================================\n");
    printf("Example 2: Density-Weighted Coverage Control\n");
    printf("==========================================================\n\n");

    CoverageDomain* domain = coverage_domain_create_rectangle(0.0, 10.0, 0.0, 10.0);
    int n_agents = 8;
    LocationalProblem* prob = locational_problem_create(domain, n_agents);
    locational_problem_init_random(prob);

    /* Set custom density function */
    locational_problem_set_density(prob, bimodal_density_phi, NULL);

    printf("Density: bimodal Gaussian mixture\n");
    printf("  Peak 1: center=(2.5,2.5) sigma=1.5 weight=1.0\n");
    printf("  Peak 2: center=(7.5,7.5) sigma=2.0 weight=0.7\n\n");
    printf("Initial agent positions (random):\n");
    for (int i = 0; i < n_agents; i++) {
        printf("  Agent %d: (%.3f, %.3f)\n", i,
               prob->agents[i].x, prob->agents[i].y);
    }

    /* Compute Voronoi with density */
    locational_problem_compute_voronoi(prob);
    printf("\nInitial cell masses (density-weighted):\n");
    double total_mass = 0.0;
    for (int i = 0; i < n_agents; i++) {
        printf("  Cell %d: mass=%.4f\n", i, prob->cells[i].mass);
        total_mass += prob->cells[i].mass;
    }
    printf("  Total mass: %.4f\n", total_mass);

    double initial_cost = locational_problem_evaluate_cost(prob);
    printf("Initial cost H(P,V) = %.4f\n", initial_cost);

    /* Run Lloyd */
    LloydConfig cfg = lloyd_config_default();
    cfg.max_iterations = 300;
    cfg.tolerance = 0.0005;
    printf("\nRunning Lloyd (density-weighted)...\n");
    ConvergenceDiagnostics diag = lloyd_run(prob, &cfg);

    /* Results */
    printf("Converged in %d iterations\n", diag.iterations_to_converge);
    double final_cost = locational_problem_evaluate_cost(prob);
    printf("Final cost: %.4f (decrease: %.2f%%)\n\n",
           final_cost, 100.0*(initial_cost - final_cost)/initial_cost);

    printf("Final configuration (agents cluster near density peaks):\n");
    for (int i = 0; i < n_agents; i++) {
        printf("  Agent %d: pos=(%.3f,%.3f) cell_mass=%.3f\n",
               i, prob->agents[i].x, prob->agents[i].y,
               prob->cells[i].mass);
    }

    /* Count agents near each peak */
    int near_peak1 = 0, near_peak2 = 0;
    for (int i = 0; i < n_agents; i++) {
        double d1 = distance_2d(prob->agents[i].x, prob->agents[i].y, 2.5, 2.5);
        double d2 = distance_2d(prob->agents[i].x, prob->agents[i].y, 7.5, 7.5);
        if (d1 < 3.0) near_peak1++;
        if (d2 < 3.0) near_peak2++;
    }
    printf("\nAgent distribution: %d near peak1, %d near peak2, %d elsewhere\n",
           near_peak1, near_peak2, n_agents - near_peak1 - near_peak2);

    locational_problem_free(prob);
    coverage_domain_free(domain);
    printf("\n==========================================================\n");
    return 0;
}
