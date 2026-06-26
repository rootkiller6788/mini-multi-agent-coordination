/* Example 1: Voronoi Tessellation and CVT on a Square Domain
 *
 * Demonstrates Voronoi cell computation and centroidal Voronoi tessellation
 * (Lloyd's algorithm) for 5 agents on a 10×10 square domain with uniform
 * density. This is the canonical coverage control problem (Cortés et al., 2004).
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "coverage_core.h"
#include "coverage_geometry.h"
#include "coverage_lloyd.h"

int main(void) {
    printf("==========================================================\n");
    printf("Example 1: Voronoi Tessellation & Centroidal Voronoi\n");
    printf("==========================================================\n\n");

    /* --- Setup: 10×10 domain, 5 agents --- */
    CoverageDomain* domain = coverage_domain_create_rectangle(0.0, 10.0, 0.0, 10.0);
    printf("Domain: %.1f × %.1f, area = %.2f\n\n",
           domain->x_max - domain->x_min,
           domain->y_max - domain->y_min, domain->area);

    LocationalProblem* prob = locational_problem_create(domain, 5);
    locational_problem_init_random(prob);
    printf("Initial agent positions (random):\n");
    for (int i = 0; i < prob->n_agents; i++) {
        printf("  Agent %d: (%.4f, %.4f)\n", i,
               prob->agents[i].x, prob->agents[i].y);
    }

    /* --- Compute initial Voronoi cells --- */
    locational_problem_compute_voronoi(prob);
    printf("\nInitial Voronoi partition:\n");
    for (int i = 0; i < prob->n_agents; i++) {
        printf("  Cell %d: %d vertices, centroid=(%.4f,%.4f), mass=%.4f\n",
               i, prob->cells[i].n_vertices,
               prob->cells[i].centroid_x, prob->cells[i].centroid_y,
               prob->cells[i].mass);
    }

    double initial_cost = locational_problem_evaluate_cost(prob);
    printf("\nInitial locational cost H(P,V) = %.6f\n", initial_cost);

    /* --- Run Lloyd's algorithm --- */
    printf("\nRunning Lloyd's algorithm...\n");
    LloydConfig cfg = lloyd_config_default();
    cfg.max_iterations = 200;
    cfg.tolerance = 0.001;
    cfg.verbose = false;

    ConvergenceDiagnostics diag = lloyd_run(prob, &cfg);

    /* --- Results --- */
    printf("\nConvergence results:\n");
    printf("  Converged: %s\n", diag.converged ? "yes" : "no");
    printf("  Iterations: %d\n", diag.iterations_to_converge);
    printf("  Final displacement: %.6f\n", diag.centroid_displacement_max);
    if (diag.termination_reason)
        printf("  Reason: %s\n", diag.termination_reason);

    double final_cost = locational_problem_evaluate_cost(prob);
    printf("\nFinal locational cost H(P,V) = %.6f\n", final_cost);
    printf("Cost decrease: %.4f%%\n",
           100.0 * (initial_cost - final_cost) / initial_cost);

    printf("\nFinal agent positions (CVT):\n");
    for (int i = 0; i < prob->n_agents; i++) {
        printf("  Agent %d: (%.4f, %.4f)  cell_vertices=%d  area=%.3f\n",
               i, prob->agents[i].x, prob->agents[i].y,
               prob->cells[i].n_vertices, prob->cells[i].area);
    }

    /* --- Verify CVT property --- */
    bool is_cvt = verify_cvt_optimality(prob->cells, prob->agents,
                                          prob->n_agents, 0.01);
    printf("\nCVT optimality verified: %s\n", is_cvt ? "YES ✓" : "NO (need more iterations)");

    locational_problem_free(prob);
    coverage_domain_free(domain);
    printf("\n==========================================================\n");
    return 0;
}
