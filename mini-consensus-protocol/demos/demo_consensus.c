/**
 * demo_consensus.c — Interactive Consensus Protocol Demonstration
 *
 * Demonstrates all major consensus protocols with visual output.
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "consensus_core.h"
#include "consensus_continuous.h"
#include "consensus_discrete.h"
#include "consensus_maxmin.h"
#include "consensus_weighted.h"
#include "consensus_applications.h"

static void print_state(const char *label, const double *x, size_t n) {
    printf("%-20s [", label);
    for (size_t i = 0; i < n && i < 8; i++) printf("%6.2f", x[i]);
    if (n > 8) printf(" ...");
    printf(" ]\n");
}

static void demo_average_consensus(void) {
    printf("\n--- Demo 1: Average Consensus (Discrete-time, 6 agents) ---\n");
    consensus_system *sys = consensus_system_alloc(6, 0);
    consensus_graph_complete(&sys->graph);

    double init[] = {10.0, 0.0, 5.0, 15.0, 8.0, 2.0};
    for (size_t i = 0; i < 6; i++) {
        sys->agents[i].state = init[i];
        sys->agents[i].initial_state = init[i];
    }

    print_state("Initial:", init, 6);

    sys->protocol.convergence_threshold = 1e-4;
    int iters = consensus_discrete_simulate(sys, 0.2, 5000);
    printf("Converged in %d iterations\n", iters);

    double final[6];
    for (size_t i = 0; i < 6; i++) final[i] = sys->agents[i].state;
    print_state("Final:", final, 6);

    double avg = consensus_average(init, 6);
    printf("Theoretical average: %.2f, Achieved: %.4f\n", avg, final[0]);

    consensus_system_free(sys);
}

static void demo_max_consensus(void) {
    printf("\n--- Demo 2: Max-Consensus (Leader Election) ---\n");
    double ids[] = {42.0, 17.0, 99.0, 3.0, 55.0, 61.0};
    size_t n = 6;
    consensus_graph *g = consensus_graph_alloc(n, 0);
    consensus_graph_complete(g);

    print_state("Agent IDs:", ids, n);

    double leader;
    consensus_leader_election(ids, n, g, &leader);
    printf("Elected leader ID: %.0f\n", leader);

    consensus_graph_free(g);
    free(g);
}

static void demo_ratio_consensus(void) {
    printf("\n--- Demo 3: Ratio Consensus (Directed Graph) ---\n");
    size_t n = 4;
    double y[] = {1.0, 2.0, 3.0, 4.0};
    double z[] = {1.0, 1.0, 1.0, 1.0};

    consensus_graph *g = consensus_graph_alloc(n, 1);  /* Directed */
    consensus_graph_add_edge(g, 0, 1, 1.0);
    consensus_graph_add_edge(g, 1, 2, 1.0);
    consensus_graph_add_edge(g, 2, 3, 1.0);
    consensus_graph_add_edge(g, 3, 0, 1.0);
    /* Also add some reverse edges for stronger connectivity */
    consensus_graph_add_edge(g, 1, 0, 1.0);
    consensus_graph_add_edge(g, 2, 1, 1.0);
    consensus_graph_add_edge(g, 3, 2, 1.0);
    consensus_graph_add_edge(g, 0, 3, 1.0);
    consensus_graph_update_laplacian(g);

    double expected = consensus_ratio_final_value(y, z, n);
    printf("Initial y: "); for (size_t i=0;i<n;i++) printf("%.1f ", y[i]); printf("\n");
    printf("Initial z: all 1.0\n");
    printf("Expected ratio: %.4f\n", expected);

    consensus_ratio_simulate(y, z, n, g, 1e-6, 5000);

    printf("Final ratios: ");
    for (size_t i = 0; i < n; i++) {
        double r = (fabs(z[i]) > 1e-12) ? y[i] / z[i] : 0.0;
        printf("%.4f ", r);
    }
    printf("\n");

    consensus_graph_free(g);
    free(g);
}

static void demo_formation(void) {
    printf("\n--- Demo 4: UAV Formation Control (3 agents, 2D) ---\n");
    size_t n = 3, ndim = 2;
    double x[] = {0.0, 0.0,  3.0, 0.0,  1.5, 1.0};
    double delta[] = {0.0, 0.0,  10.0, 0.0,  5.0, 8.66};  /* Equilateral triangle */

    consensus_graph *g = consensus_graph_alloc(n, 0);
    consensus_graph_complete(g);

    printf("Desired formation: equilateral triangle (side=10)\n");
    printf("Initial positions: (0,0) (3,0) (1.5,1.0)\n");

    for (int iter = 0; iter < 300; iter++) {
        consensus_formation_control(x, delta, ndim, n, g, 0.01);
    }

    printf("Final positions:\n");
    for (size_t i = 0; i < n; i++) {
        printf("  Agent %zu: (%.2f, %.2f)\n", i, x[i*ndim], x[i*ndim+1]);
    }

    /* Check distances */
    for (size_t i = 0; i < n; i++) {
        for (size_t j = i+1; j < n; j++) {
            double dx = x[i*ndim] - x[j*ndim];
            double dy = x[i*ndim+1] - x[j*ndim+1];
            double dist = sqrt(dx*dx + dy*dy);
            double target_dx = delta[i*ndim] - delta[j*ndim];
            double target_dy = delta[i*ndim+1] - delta[j*ndim+1];
            double target_dist = sqrt(target_dx*target_dx + target_dy*target_dy);
            printf("  d(%zu,%zu) = %.2f (target: %.2f)\n", i, j, dist, target_dist);
        }
    }

    consensus_graph_free(g);
    free(g);
}

int main(void) {
    printf("============================================\n");
    printf("  Consensus Protocol Interactive Demo\n");
    printf("============================================\n");

    demo_average_consensus();
    demo_max_consensus();
    demo_ratio_consensus();
    demo_formation();

    printf("\n=== All demos complete ===\n");
    return 0;
}