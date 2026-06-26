/**
 * L6 Canonical Problem: Reynolds Flocking Simulation
 *
 * Demonstrates emergent flocking behavior from three simple local rules:
 * separation, alignment, and cohesion. Agents start with random positions
 * and velocities and self-organize into a coherent flock.
 */
#include "flocking.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static void print_stats(const swarm_state_t *swarm, int step, void *data) {
    (void)data;
    if (step % 50 == 0 || step < 5) {
        printf("Step %4d: order=%.4f, centroid=(%.1f, %.1f)\n",
               step, swarm->order_parameter,
               swarm->centroid.x, swarm->centroid.y);
    }
}

int main(void) {
    printf("=== Reynolds Flocking Simulation (L6 Canonical Problem) ===\n");
    printf("N=50 agents, 500 steps, emergent flocking behavior\n\n");

    swarm_config_t cfg;
    cfg.num_agents = 50;
    cfg.dimension = 2;
    cfg.time_step = 0.1;
    cfg.max_speed = 3.0;
    cfg.max_acceleration = 5.0;
    cfg.boundary_width = 100.0;
    cfg.boundary_height = 100.0;
    cfg.boundary_condition = 1;

    swarm_state_t *swarm = swarm_init(&cfg);
    if (swarm == NULL) {
        printf("Error: failed to initialize swarm\n");
        return 1;
    }

    reynolds_params_t params;
    params.separation_weight = 1.5;
    params.alignment_weight = 1.0;
    params.cohesion_weight = 1.0;
    params.separation_range = 15.0;
    params.alignment_range = 30.0;
    params.cohesion_range = 40.0;
    params.max_force = 0.5;

    printf("Initial order parameter: %.4f\n", swarm->order_parameter);
    printf("Running simulation...\n\n");

    reynolds_flocking_simulate(swarm, &params, 500, print_stats, NULL);

    printf("\nFinal order parameter: %.4f\n", swarm->order_parameter);
    printf("Final centroid: (%.1f, %.1f)\n",
           swarm->centroid.x, swarm->centroid.y);

    /* Verify flocking: order parameter should increase */
    if (swarm->order_parameter > 0.3) {
        printf("\nFlocking achieved! (order parameter > 0.3)\n");
    } else {
        printf("\nPartial alignment achieved.\n");
    }

    swarm_free(swarm);
    printf("\n=== Complete ===\n");
    return 0;
}
