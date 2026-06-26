/*
 * example_aco_tsp.c - Ant Colony Optimization for Traveling Salesman
 *
 * Demonstrates ACO solving TSP instances of increasing size.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "collective_intelligence.h"
#include "ant_colony.h"

int main(void) {
    printf("=== ACO for TSP Demo ===\n\n");
    ci_rand_init(12345);

    /* Small 10-city random instance */
    printf("--- 10-city random TSP ---\n");
    TSPInstance* tsp10 = tsp_create_random(10, 100.0, "random10");
    ACOConfig cfg = aco_config_default(ACO_ANT_SYSTEM);
    cfg.n_ants = 20;
    cfg.max_iterations = 100;
    cfg.use_local_search = 1;

    ACOAnt* best10 = aco_optimize(tsp10, &cfg);
    if (best10 && best10->is_valid) {
        printf("Best tour length: %.4f\n", best10->tour_length);
        printf("Tour: ");
        for (int i = 0; i < tsp10->n_cities; i++)
            printf("%d ", best10->tour[i]);
        printf("\n");
        aco_ant_free(best10);
    }
    tsp_free(tsp10);
    printf("\n");

    /* Medium 25-city instance with ACS variant */
    printf("--- 25-city TSP (ACS variant) ---\n");
    TSPInstance* tsp25 = tsp_create_random(25, 100.0, "random25");
    ACOConfig cfg_acs = aco_config_default(ACO_ANT_COLONY_SYSTEM);
    cfg_acs.n_ants = 25;
    cfg_acs.max_iterations = 200;
    cfg_acs.use_local_search = 1;

    ACOAnt* best25 = aco_optimize(tsp25, &cfg_acs);
    if (best25 && best25->is_valid) {
        printf("Best tour length: %.4f\n", best25->tour_length);
        aco_ant_free(best25);
    }
    tsp_free(tsp25);
    printf("\n");

    /* Check convergence conditions */
    printf("--- Convergence Analysis ---\n");
    printf("Gutjahr conditions met: %s\n",
           aco_check_convergence_conditions(&cfg_acs) ? "YES" : "NO");

    printf("\n=== ACO Demo Complete ===\n");
    return 0;
}
