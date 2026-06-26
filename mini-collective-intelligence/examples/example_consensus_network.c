/*
 * example_consensus_network.c - Distributed Consensus Demo
 *
 * Demonstrates consensus protocols on different network topologies,
 * including sensor fusion application.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "collective_intelligence.h"
#include "consensus.h"

int main(void) {
    printf("=== Consensus Network Demo ===\n\n");
    ci_rand_init(99);

    /* Average consensus on a ring network */
    printf("--- Average Consensus (Ring, 12 agents) ---\n");
    CIGraph* ring = ci_graph_create(12, CI_TOPOLOGY_RING);
    double init[12];
    for (int i = 0; i < 12; i++) init[i] = (double)(i + 1);

    ConsensusConfig cfg = consensus_config_default();
    cfg.epsilon = 1e-6; cfg.max_iterations = 5000;
    ConsensusState* cs = consensus_metropolis(ring, init, &cfg);

    printf("Consensus value: %.6f (expected avg = 6.5)\n", cs->consensus_value);
    printf("Iterations: %d\n", cs->iteration);
    printf("Agreement error: %.2e\n", cs->agreement_error);
    printf("Convergence rate: %.6f\n", consensus_convergence_rate(cs));
    consensus_state_free(cs);
    ci_graph_free(ring);
    printf("\n");

    /* Compare full vs ring topology convergence speed */
    printf("--- Topology Comparison ---\n");
    CIGraph* full = ci_graph_create(10, CI_TOPOLOGY_FULL);
    CIGraph* ring2 = ci_graph_create(10, CI_TOPOLOGY_RING);

    double t_full = consensus_convergence_time(full, 1e-6);
    double t_ring = consensus_convergence_time(ring2, 1e-6);
    printf("Full graph convergence time: %.2f\n", t_full);
    printf("Ring graph convergence time:  %.2f\n", t_ring);

    double gap_full = consensus_spectral_gap(full);
    double gap_ring = consensus_spectral_gap(ring2);
    printf("Spectral gap (full): %.6f\n", gap_full);
    printf("Spectral gap (ring): %.6f\n", gap_ring);

    ci_graph_free(full);
    ci_graph_free(ring2);
    printf("\n");

    /* Sensor fusion application (L7) */
    printf("--- Sensor Fusion ---\n");
    SensorFusion* sf = sensor_fusion_create(8);
    double meas[8] = {10.1, 9.8, 10.3, 9.9, 10.0, 10.2, 9.7, 10.1};
    double vars[8] = {1.0, 0.5, 2.0, 0.8, 1.0, 1.5, 0.7, 1.2};
    sf->true_value = 10.0;
    sensor_fusion_set_measurements(sf, meas, vars);

    CIGraph* net = ci_graph_create(8, CI_TOPOLOGY_FULL);
    sensor_fusion_run_consensus(sf, net, &cfg);
    printf("Fused estimate: %.4f (true=10.0)\n", sensor_fusion_estimate(sf));
    printf("Estimation error: %.4f\n", sensor_fusion_error(sf));

    ci_graph_free(net);
    sensor_fusion_free(sf);

    printf("\n=== Consensus Demo Complete ===\n");
    return 0;
}
