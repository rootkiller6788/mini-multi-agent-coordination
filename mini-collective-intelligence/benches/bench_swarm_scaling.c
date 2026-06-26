/*
 * bench_swarm_scaling.c - Benchmark swarm algorithm scaling
 *
 * Measures how PSO performance scales with population size and dimension.
 */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "collective_intelligence.h"
#include "swarm_optimization.h"

static double run_bench(int pop, int dim, int iters) {
    CISwarm* s = ci_swarm_create(pop, dim, "bench");
    PSOConfig cfg = pso_config_default();
    cfg.max_iterations = iters;
    cfg.population_size = pop;
    clock_t start = clock();
    double r = pso_optimize(s, ci_benchmark_sphere, &cfg, -10.0, 10.0);
    clock_t end = clock();
    double ms = 1000.0 * (end - start) / CLOCKS_PER_SEC;
    printf("  pop=%3d dim=%2d iters=%4d: fitness=%.4e time=%.1fms\n",
           pop, dim, iters, r, ms);
    ci_swarm_free(s);
    return ms;
}

int main(void) {
    printf("=== Swarm Scaling Benchmark ===\n\n");
    ci_rand_init(12345);

    printf("-- Population scaling (dim=5, iter=200) --\n");
    run_bench(10, 5, 200);
    run_bench(20, 5, 200);
    run_bench(50, 5, 200);
    run_bench(100, 5, 200);

    printf("\n-- Dimension scaling (pop=30, iter=200) --\n");
    run_bench(30, 2, 200);
    run_bench(30, 5, 200);
    run_bench(30, 10, 200);
    run_bench(30, 20, 200);

    printf("\n=== Bench Complete ===\n");
    return 0;
}
