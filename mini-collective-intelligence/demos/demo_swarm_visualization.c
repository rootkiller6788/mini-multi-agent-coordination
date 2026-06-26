/*
 * demo_swarm_visualization.c - Swarm behavior visualization (ASCII)
 *
 * Demonstrates boids flocking, cellular automaton evolution,
 * and swarm convergence with ASCII art visualizations.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "collective_intelligence.h"
#include "emergence.h"
#include "swarm_optimization.h"

static void print_grid(const CellularAutomaton* ca) {
    for (int y = 0; y < ca->height; y++) {
        for (int x = 0; x < ca->width; x++)
            putchar(ca_get_cell(ca, x, y) ? '#' : '.');
        putchar('\n');
    }
}

int main(void) {
    printf("=== Swarm Visualization Demo ===\n\n");
    ci_rand_init(1234);

    /* Game of Life glider */
    printf("-- Conway's Game of Life: Glider --\n");
    CellularAutomaton* ca = ca_game_of_life(15, 10);
    ca_place_glider(ca, 2, 2);
    printf("Gen 0:\n"); print_grid(ca);
    for (int g = 1; g <= 4; g++) {
        ca_step(ca);
        printf("Gen %d:\n", g); print_grid(ca);
    }
    printf("Population: %d, Entropy: %.4f\n\n", ca_population(ca), ca_entropy(ca));
    ca_free(ca);

    /* Boids flocking summary */
    printf("-- Boids Flocking (50 boids, 10 steps) --\n");
    BoidsFlock* flock = boids_flock_create(50, 400.0, 400.0);
    double order_prev = boids_order_parameter(flock);
    printf("Step  0: order=%.4f centroid=(%.1f,%.1f)\n",
           order_prev, flock->centroid_x, flock->centroid_y);
    for (int s = 1; s <= 10; s++) {
        boids_flock_step(flock);
        double order = boids_order_parameter(flock);
        printf("Step %2d: order=%.4f centroid=(%.1f,%.1f)\n",
               s, order, flock->centroid_x, flock->centroid_y);
    }
    boids_flock_free(flock);

    /* PSO convergence visualization */
    printf("\n-- PSO Convergence on Rastrigin (2D) --\n");
    CISwarm* swarm = ci_swarm_create(30, 2, "demo");
    PSOConfig cfg = pso_config_default();
    cfg.max_iterations = 100;
    pso_optimize(swarm, ci_benchmark_rastrigin, &cfg, -5.12, 5.12);

    /* Print fitness history in 10-point intervals */
    printf("Fitness history (every 10th iter):\n");
    for (int i = 0; i < swarm->history_len; i += 10)
        printf("  iter %3d: %.4e\n", i*cfg.max_iterations/swarm->history_len,
               swarm->fitness_history[i]);
    printf("Final: %.4e\n", swarm->global_best_fitness);
    ci_swarm_free(swarm);

    printf("\n=== Demo Complete ===\n");
    return 0;
}
