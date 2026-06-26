/*
 * example_pso_optimization.c - PSO demonstration on benchmark functions
 *
 * Demonstrates Particle Swarm Optimization minimizing the Sphere,
 * Rastrigin, and Rosenbrock benchmark functions.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "collective_intelligence.h"
#include "swarm_optimization.h"

int main(void) {
    printf("=== PSO Optimization Demo ===\n\n");
    ci_rand_init(42);

    /* Test on Sphere function (easy, convex) */
    printf("--- Sphere (2D) ---\n");
    CISwarm* s1 = ci_swarm_create(30, 2, "pso_sphere");
    PSOConfig cfg = pso_config_default();
    cfg.max_iterations = 300;
    double r1 = pso_optimize(s1, ci_benchmark_sphere, &cfg, -10.0, 10.0);
    printf("Best fitness: %.8e (expected ~0)\n", r1);
    printf("Global best position: [%.4f, %.4f]\n",
           s1->global_best[0], s1->global_best[1]);
    printf("Iterations: %d\n\n", s1->iteration);
    ci_swarm_free(s1);

    /* Test on Rastrigin function (highly multimodal) */
    printf("--- Rastrigin (3D) ---\n");
    CISwarm* s2 = ci_swarm_create(50, 3, "pso_rastrigin");
    cfg.max_iterations = 500;
    cfg.population_size = 50;
    double r2 = pso_optimize(s2, ci_benchmark_rastrigin, &cfg, -5.12, 5.12);
    printf("Best fitness: %.8e (expected ~0)\n", r2);
    printf("Iterations: %d\n\n", s2->iteration);
    ci_swarm_free(s2);

    /* Test on Rosenbrock (banana valley) */
    printf("--- Rosenbrock (2D) ---\n");
    CISwarm* s3 = ci_swarm_create(40, 2, "pso_rosenbrock");
    cfg.max_iterations = 800;
    double r3 = pso_optimize(s3, ci_benchmark_rosenbrock, &cfg, -5.0, 10.0);
    printf("Best fitness: %.8e (expected ~0)\n", r3);
    printf("Global best position: [%.4f, %.4f]\n",
           s3->global_best[0], s3->global_best[1]);
    printf("Iterations: %d\n\n", s3->iteration);
    ci_swarm_free(s3);

    printf("=== PSO Demo Complete ===\n");
    return 0;
}
