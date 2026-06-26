/**
 * example2_leader_follower.c — Leader-Follower Consensus Example
 *
 * Demonstrates a leader-follower consensus protocol where one agent
 * (the leader) maintains its own trajectory while followers converge
 * to the leader's state through distributed communication.
 *
 * This pattern is used in: UAV formation flight, vehicle platooning,
 * distributed reference tracking.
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

int main(void) {
    printf("=== Example 2: Leader-Follower Consensus ===\n\n");

    size_t n = 8;
    consensus_system *sys = consensus_system_alloc(n, 0);
    if (!sys) { printf("Allocation failed\n"); return 1; }

    /* Create a star graph: leader at center (0), followers are leaves */
    consensus_graph_star(&sys->graph);

    /* Leader has state 100, followers start at various values */
    for (size_t i = 0; i < n; i++) {
        sys->agents[i].state = (i == 0) ? 100.0 : (double)(i * 10);
        sys->agents[i].initial_state = sys->agents[i].state;
    }

    printf("Topology: Star graph (leader at node 0)\n");
    printf("Leader target: 100.0\n");
    printf("Initial follower states: ");
    for (size_t i = 1; i < n; i++) printf("%.1f ", sys->agents[i].state);
    printf("\n\n");

    /* Run continuous-time consensus with leader tracking
     * Leader's state is pinned (not updated by consensus) */
    double dt = 0.01;
    double *x = calloc(n, sizeof(double));
    for (size_t i = 0; i < n; i++) x[i] = sys->agents[i].state;

    printf("%8s %12s\n", "Time", "Max Error");
    printf("-------------------------\n");

    for (size_t step = 0; step <= 1000; step++) {
        /* Update followers but NOT the leader */
        double *x_copy = calloc(n, sizeof(double));
        memcpy(x_copy, x, n * sizeof(double));

        /* Consensus update for all agents */
        consensus_continuous_step(x_copy, n, sys->graph.L, dt);

        /* Restore leader state (pinned) */
        x_copy[0] = 100.0;

        memcpy(x, x_copy, n * sizeof(double));
        free(x_copy);

        if (step % 100 == 0) {
            double max_err = 0.0;
            for (size_t i = 1; i < n; i++) {
                double err = fabs(x[i] - 100.0);
                if (err > max_err) max_err = err;
            }
            printf("%8.1f %12.6f\n", step * dt, max_err);
        }
    }

    printf("\nFinal states:\n");
    for (size_t i = 0; i < n; i++) {
        printf("  Agent %zu: %.4f (error: %.4f)\n",
               i, x[i], fabs(x[i] - 100.0));
    }

    free(x);
    consensus_system_free(sys);
    return 0;
}