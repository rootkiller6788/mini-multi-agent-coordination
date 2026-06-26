/**
 * example1_averaging.c — Distributed Average Consensus Example
 *
 * Demonstrates average consensus on a 10-agent graph. Agents start with
 * diverse initial values and converge to the average through local
 * communication only.
 *
 * Build: gcc -I../include -o example1 ../examples/example1_averaging.c
 *        ../src/consensus_core.c ../src/consensus_discrete.c -lm
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "consensus_core.h"
#include "consensus_discrete.h"

int main(void) {
    printf("=== Example 1: Distributed Average Consensus ===\n\n");

    size_t n = 10;
    consensus_system *sys = consensus_system_alloc(n, 0);
    if (!sys) { printf("Allocation failed\n"); return 1; }

    /* Create a cycle graph for sparse communication */
    consensus_graph_cycle(&sys->graph);

    /* Initialize agents with diverse values */
    double initial_values[] = {12.5, 3.7, 8.1, 15.2, 6.4,
                                9.8, 11.3, 4.6, 7.9, 10.0};
    for (size_t i = 0; i < n; i++) {
        sys->agents[i].state = initial_values[i];
        sys->agents[i].initial_state = initial_values[i];
    }

    double true_average = 0.0;
    for (size_t i = 0; i < n; i++) true_average += initial_values[i];
    true_average /= (double)n;

    printf("Initial states: ");
    for (size_t i = 0; i < n; i++) printf("%.1f ", sys->agents[i].state);
    printf("\nTrue average: %.4f\n\n", true_average);

    /* Run consensus */
    sys->protocol.convergence_threshold = 1e-6;
    double epsilon = 0.3;  /* Safe step for cycle graph */
    int iters = consensus_discrete_simulate(sys, epsilon, 5000);

    printf("After %d iterations:\n", iters);
    printf("Final states: ");
    for (size_t i = 0; i < n; i++) printf("%.4f ", sys->agents[i].state);
    printf("\n");

    /* Verify convergence */
    double max_error = 0.0;
    for (size_t i = 0; i < n; i++) {
        double err = fabs(sys->agents[i].state - true_average);
        if (err > max_error) max_error = err;
    }
    printf("Max deviation from average: %.2e\n", max_error);
    printf("Converged: %s\n", sys->metrics.converged ? "YES" : "NO");
    printf("Disagreement energy: %.2e\n", sys->metrics.disagreement_energy);

    /* Convergence rate analysis */
    double rate = consensus_estimate_convergence_rate(
        &sys->graph, &sys->protocol);
    printf("Estimated convergence rate: %.4f\n", rate);

    consensus_system_free(sys);
    return 0;
}