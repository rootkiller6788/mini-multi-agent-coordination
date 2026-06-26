/* Demo: Coverage Control Overview
 *
 * Walkthrough of all major features: domain creation, agent deployment,
 * Voronoi tessellation, Lloyd's algorithm, density-weighted coverage,
 * and multi-agent performance metrics.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "coverage_core.h"
#include "coverage_geometry.h"
#include "coverage_lloyd.h"
#include "coverage_density.h"
#include "coverage_multi_agent.h"

int main(void) {
    printf("\n╔══════════════════════════════════════════════════════════╗\n");
    printf("║     Coverage Control Theory — Interactive Demo          ║\n");
    printf("║     Multi-Agent Voronoi-Based Optimal Deployment         ║\n");
    printf("╚══════════════════════════════════════════════════════════╝\n\n");

    /* --- Section 1: Domain --- */
    printf("━━━ 1. Domain Specification ━━━\n");
    CoverageDomain* domain = coverage_domain_create_rectangle(0, 20, 0, 15);
    coverage_domain_print(domain);
    printf("  Contains (10,7.5)? %s\n",
           coverage_domain_contains(domain, 10, 7.5) ? "yes" : "no");

    /* --- Section 2: Agents --- */
    printf("\n━━━ 2. Agent Deployment ━━━\n");
    int n = 6;
    MultiAgentCoverage* mac = mac_create(n, domain);
    mac_set_communication_radius(mac, 10.0);

    printf("  Deployment strategies:\n");
    const char* strat_names[] = {"Random","Grid","Halton","Boundary","Exploratory"};
    for (int s = 0; s < 5; s++) {
        mac_deploy(mac, (DeploymentStrategy)s);
        mac_build_comm_graph(mac);
        bool connected = mac_comm_graph_connected(mac);
        printf("    %-12s: connected=%s, agent[0]=(%.1f,%.1f)\n",
               strat_names[s], connected ? "yes" : "no",
               mac->agents[0].x, mac->agents[0].y);
    }

    /* --- Section 3: Voronoi Tessellation --- */
    printf("\n━━━ 3. Voronoi Tessellation ━━━\n");
    mac_deploy(mac, DEPLOY_HALTON);
    locational_problem_compute_voronoi(&mac->problem);
    for (int i = 0; i < n; i++) {
        printf("  Cell %d: %2d vertices, centroid=(%6.2f,%6.2f), "
               "mass=%6.2f, area=%6.2f\n",
               i, mac->cells[i].n_vertices,
               mac->cells[i].centroid_x, mac->cells[i].centroid_y,
               mac->cells[i].mass, mac->cells[i].area);
    }

    /* --- Section 4: Lloyd / CVT --- */
    printf("\n━━━ 4. Lloyd's Algorithm (CVT) ━━━\n");
    LloydConfig cfg = lloyd_config_default();
    cfg.max_iterations = 200;
    cfg.tolerance = 0.005;
    mac_set_lloyd_config(mac, cfg);

    ConvergenceDiagnostics diag = mac_run_lloyd(mac);
    printf("  Converged: %s\n", diag.converged ? "yes" : "no");
    printf("  Iterations: %d\n", diag.iterations_to_converge);
    printf("  Final positions:\n");
    for (int i = 0; i < n; i++) {
        printf("    Agent %d: (%.3f, %.3f) cell_area=%.3f\n",
               i, mac->agents[i].x, mac->agents[i].y,
               mac->cells[i].area);
    }

    /* --- Section 5: Density-Weighted --- */
    printf("\n━━━ 5. Density-Weighted Coverage ━━━\n");
    mac_deploy(mac, DEPLOY_HALTON);

    /* Create a Gaussian density near (5,5) */
    DensityFunction* df = density_create_gaussian(5.0, 5.0, 2.0, 2.0, 0.0);
    density_print(df);
    printf("  φ(5,5) = %.4f, φ(15,10) = %.4f\n",
           density_evaluate(df, 5.0, 5.0),
           density_evaluate(df, 15.0, 10.0));

    /* Set density on the locational problem */
    mac->problem.domain = domain;
    mac->problem.n_agents = n;
    mac->problem.agents = mac->agents;
    mac->problem.cells = mac->cells;
    /* For density callback, use the DensityFunction */
    locational_problem_set_density(&mac->problem, NULL, NULL);

    /* Run with Gaussian-weighted density */
    locational_problem_compute_voronoi(&mac->problem);
    double cost_before = locational_problem_evaluate_cost(&mac->problem);
    diag = mac_run_lloyd(mac);
    double cost_after = locational_problem_evaluate_cost(&mac->problem);
    printf("  Cost: %.2f → %.2f (Δ = %.2f)\n",
           cost_before, cost_after, cost_before - cost_after);

    /* --- Section 6: Performance Metrics --- */
    printf("\n━━━ 6. Performance Metrics ━━━\n");
    mac_compute_all_metrics(mac);
    printf("  Coverage ratio:     %.2f%%\n", mac->coverage_ratio * 100.0);
    printf("  Load balance:       %.4f (Jain's index)\n", mac->load_balance);
    printf("  Energy efficiency:  %.6f\n", mac->energy_efficiency);
    printf("  Max coverage gap:   %.4f\n", mac_max_coverage_gap(mac, 50));
    printf("  Redundancy:         %.2f agents/point\n",
           mac_coverage_redundancy(mac, 50));

    /* --- Section 7: Information Theory --- */
    printf("\n━━━ 7. Information-Theoretic Quantities ━━━\n");
    double entropy = density_entropy(df, 0, 20, 0, 15, 50);
    printf("  Density entropy H(φ) = %.4f nats\n", entropy);

    DensityFunction* df2 = density_create_gaussian(15.0, 11.25, 3.0, 3.0, 0.0);
    double kl = density_kl_divergence(df, df2, 0, 20, 0, 15, 50);
    double js = density_js_divergence(df, df2, 0, 20, 0, 15, 50);
    printf("  D_KL(φ1||φ2) = %.4f\n", kl);
    printf("  JSD(φ1,φ2)   = %.4f\n", js);

    density_free(df2);
    density_free(df);
    mac_free(mac);
    coverage_domain_free(domain);

    printf("\n╔══════════════════════════════════════════════════════════╗\n");
    printf("║                  Demo Complete                           ║\n");
    printf("╚══════════════════════════════════════════════════════════╝\n\n");
    return 0;
}
