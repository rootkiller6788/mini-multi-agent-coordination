/**
 * bench_consensus.c — Performance benchmarks for consensus protocols
 *
 * Measures scaling with number of agents, graph density, and protocol type.
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include "consensus_core.h"
#include "consensus_continuous.h"
#include "consensus_discrete.h"

static double get_time_sec(void) {
    return (double)clock() / CLOCKS_PER_SEC;
}

static void bench_discrete_consensus(size_t n, int graph_type) {
    consensus_system *sys = consensus_system_alloc(n, 0);
    if (!sys) return;

    switch (graph_type) {
        case 0: consensus_graph_complete(&sys->graph); break;
        case 1: consensus_graph_cycle(&sys->graph); break;
        case 2: consensus_graph_path(&sys->graph); break;
        case 3: consensus_graph_star(&sys->graph); break;
    }

    for (size_t i = 0; i < n; i++) {
        sys->agents[i].state = (double)(rand() % 1000) / 10.0;
    }
    sys->protocol.convergence_threshold = 1e-4;

    double start = get_time_sec();
    int iters = consensus_discrete_simulate(sys, 0.2, 20000);
    double elapsed = get_time_sec() - start;

    const char *gname[] = {"complete", "cycle", "path", "star"};
    printf("  n=%-4zu %-10s: %5d iters, %8.4f sec",
           n, gname[graph_type], iters, elapsed);
    if (iters < 20000) printf(" (converged)");
    printf("\n");

    consensus_system_free(sys);
}

int main(void) {
    printf("=== Consensus Protocol Benchmarks ===\n\n");

    srand(12345);

    size_t sizes[] = {10, 50, 100, 200, 500};
    for (size_t si = 0; si < 5; si++) {
        printf("-- N=%zu agents --\n", sizes[si]);
        for (int gt = 0; gt < 4; gt++) {
            bench_discrete_consensus(sizes[si], gt);
        }
        printf("\n");
    }

    return 0;
}