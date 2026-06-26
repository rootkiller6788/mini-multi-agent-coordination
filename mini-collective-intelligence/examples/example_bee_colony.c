/*
 * example_bee_colony.c - Bees Algorithm + Firefly Algorithm Demo
 *
 * Compares nature-inspired optimization algorithms on benchmark functions.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "collective_intelligence.h"
#include "swarm_optimization.h"

int main(void) {
    printf("=== Bees & Firefly Algorithm Demo ===\n\n");
    ci_rand_init(42);

    /* Bees Algorithm on Sphere */
    printf("--- Bees Algorithm (Sphere, 3D) ---\n");
    CISwarm* bees = ci_swarm_create(40, 3, "bees");
    BeeConfig bcfg = bee_config_default();
    bcfg.max_iterations = 200;
    double br = bee_optimize(bees, ci_benchmark_sphere, &bcfg, -10.0, 10.0);
    printf("Best fitness: %.8e\n", br);
    printf("Position: [%.4f, %.4f, %.4f]\n",
           bees->global_best[0], bees->global_best[1], bees->global_best[2]);
    ci_swarm_print_summary(bees);
    ci_swarm_free(bees);
    printf("\n");

    /* Firefly Algorithm on Ackley */
    printf("--- Firefly Algorithm (Ackley, 2D) ---\n");
    CISwarm* ff = ci_swarm_create(25, 2, "fireflies");
    FireflyConfig fcfg = firefly_config_default();
    fcfg.max_iterations = 300;
    fcfg.beta0 = 1.0;
    fcfg.gamma = 0.5;
    double fr = firefly_optimize(ff, ci_benchmark_ackley, &fcfg, -32.0, 32.0);
    printf("Best fitness: %.8e (expected ~0)\n", fr);
    ci_swarm_print_summary(ff);
    ci_swarm_free(ff);
    printf("\n");

    /* Firefly Algorithm with Levy flight on Griewank */
    printf("--- Firefly + Levy Flight (Griewank, 3D) ---\n");
    CISwarm* ff2 = ci_swarm_create(30, 3, "fireflies_levy");
    FireflyConfig fcfg2 = firefly_config_default();
    fcfg2.max_iterations = 400;
    fcfg2.use_levy_flight = 1;
    fcfg2.alpha = 0.1;
    double fr2 = firefly_optimize(ff2, ci_benchmark_griewank, &fcfg2, -600.0, 600.0);
    printf("Best fitness: %.8e\n", fr2);
    ci_swarm_print_summary(ff2);
    ci_swarm_free(ff2);

    printf("\n=== Bees & Firefly Demo Complete ===\n");
    return 0;
}
