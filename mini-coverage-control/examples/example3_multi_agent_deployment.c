/* Example 3: Multi-Agent Deployment with Communication Constraints
 *
 * Demonstrates the full multi-agent coverage control pipeline:
 *   1. Deployment strategies (random, Halton, grid)
 *   2. Communication graph construction
 *   3. Distributed Lloyd vs centralized Lloyd
 *   4. Performance metrics (coverage ratio, load balance, redundancy)
 *   5. Coverage-connectivity trade-off
 *
 * Models a surveillance scenario where 10 UAVs cover a 20×20 km area
 * with Gaussian density centered on a high-value target region.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "coverage_core.h"
#include "coverage_geometry.h"
#include "coverage_lloyd.h"
#include "coverage_density.h"
#include "coverage_multi_agent.h"

int main(void) {
    printf("==========================================================\n");
    printf("Example 3: Multi-Agent Coverage Deployment\n");
    printf("==========================================================\n\n");

    /* --- Setup: 20×20 km area, 10 UAVs --- */
    CoverageDomain* domain = coverage_domain_create_rectangle(0.0, 20.0, 0.0, 20.0);
    int n_agents = 10;
    MultiAgentCoverage* mac = mac_create(n_agents, domain);

    /* Configure communication radius (UAV comm range: 5 km) */
    mac_set_communication_radius(mac, 8.0);

    /* Set Lloyd configuration */
    LloydConfig cfg = lloyd_config_default();
    cfg.max_iterations = 300;
    cfg.tolerance = 0.001;
    mac_set_lloyd_config(mac, cfg);

    /* --- Compare deployment strategies --- */
    printf("Comparing deployment strategies for %d agents:\n\n", n_agents);

    /* Strategy A: Random */
    mac_deploy(mac, DEPLOY_RANDOM);
    mac_build_comm_graph(mac);
    double cost_A = locational_problem_evaluate_cost(&mac->problem);
    double gap_A = mac_max_coverage_gap(mac, 50);
    bool conn_A = mac_comm_graph_connected(mac);
    printf("  Strategy A (Random):\n");
    printf("    Cost: %.2f, Max gap: %.2f, Connected: %s\n\n",
           cost_A, gap_A, conn_A ? "yes" : "no");

    /* Strategy B: Halton (low-discrepancy) */
    mac_deploy(mac, DEPLOY_HALTON);
    mac_build_comm_graph(mac);
    double cost_B = locational_problem_evaluate_cost(&mac->problem);
    double gap_B = mac_max_coverage_gap(mac, 50);
    bool conn_B = mac_comm_graph_connected(mac);
    printf("  Strategy B (Halton):\n");
    printf("    Cost: %.2f, Max gap: %.2f, Connected: %s\n\n",
           cost_B, gap_B, conn_B ? "yes" : "no");

    /* Strategy C: Exploratory (Furthest Point Sampling) */
    mac_deploy(mac, DEPLOY_EXPLORATORY);
    mac_build_comm_graph(mac);
    double cost_C = locational_problem_evaluate_cost(&mac->problem);
    double gap_C = mac_max_coverage_gap(mac, 50);
    bool conn_C = mac_comm_graph_connected(mac);
    printf("  Strategy C (Exploratory):\n");
    printf("    Cost: %.2f, Max gap: %.2f, Connected: %s\n\n",
           cost_C, gap_C, conn_C ? "yes" : "no");

    /* --- Run centralized Lloyd --- */
    printf("Running centralized Lloyd algorithm (exploratory init)...\n");
    mac_deploy(mac, DEPLOY_EXPLORATORY);
    ConvergenceDiagnostics diag_central = mac_run_lloyd(mac);
    printf("  Converged: %s in %d iterations\n",
           diag_central.converged ? "yes" : "no",
           diag_central.iterations_to_converge);

    /* Compute metrics */
    locational_problem_compute_voronoi(&mac->problem);
    mac_compute_all_metrics(mac);
    mac_print_report(mac);

    /* --- Run distributed Lloyd for comparison --- */
    printf("\nRunning distributed Lloyd (asynchronous updates)...\n");
    MultiAgentCoverage* mac2 = mac_create(n_agents, domain);
    mac_set_communication_radius(mac2, 8.0);
    mac_set_lloyd_config(mac2, cfg);
    mac_deploy(mac2, DEPLOY_EXPLORATORY);
    ConvergenceDiagnostics diag_dist = mac_run_distributed(mac2);
    printf("  Converged: %s in %d iterations\n",
           diag_dist.converged ? "yes" : "no",
           diag_dist.iterations_to_converge);
    locational_problem_compute_voronoi(&mac2->problem);
    mac_compute_all_metrics(mac2);
    printf("  Distributed final cost: %.4f\n",
           locational_problem_evaluate_cost(&mac2->problem));

    /* --- Coverage with connectivity constraints --- */
    printf("\nCoverage-connectivity trade-off:\n");
    MultiAgentCoverage* mac3 = mac_create(n_agents, domain);
    mac_set_communication_radius(mac3, 8.0);
    mac_deploy(mac3, DEPLOY_RANDOM);

    /* Run a few steps balancing coverage and connectivity */
    for (int step = 0; step < 50; step++) {
        mac_coverage_with_connectivity(mac3, 2.0, 1.0, 0.05);
    }
    mac_compute_all_metrics(mac3);
    printf("  After 50 steps (coverage+connectivity):\n");
    printf("    Coverage ratio: %.2f%%\n", mac3->coverage_ratio * 100.0);
    printf("    Graph connected: %s\n",
           mac_comm_graph_connected(mac3) ? "yes" : "no");
    printf("    Algebraic connectivity: %.4f\n",
           mac_algebraic_connectivity(mac3));

    /* --- Application: Event-driven coverage --- */
    printf("\nEvent-driven coverage simulation:\n");
    CoverageEvent events[2] = {
        {0, 2.0, 2.0, 0.0, 10.0, 5.0, false},
        {1, 18.0, 18.0, 0.0, 8.0, 3.0, false}
    };
    int assigned = mac_assign_to_events(mac3, events, 2);
    printf("  Assigned %d agents to %d events\n", assigned, 2);
    for (int e = 0; e < 2; e++) {
        printf("  Event %d at (%.1f,%.1f): %s\n",
               events[e].id, events[e].x, events[e].y,
               events[e].resolved ? "resolved" : "pending");
    }

    /* --- Export & Import --- */
    mac_export_positions(mac3, "build/deployment_positions.csv");
    printf("\nExported deployment to build/deployment_positions.csv\n");

    mac_free(mac3);
    mac_free(mac2);
    mac_free(mac);
    coverage_domain_free(domain);

    printf("\n==========================================================\n");
    printf("Example 3 complete.\n");
    printf("==========================================================\n");
    return 0;
}
