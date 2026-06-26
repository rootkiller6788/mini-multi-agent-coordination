/**
 * L6 Canonical Problem: Vicsek Phase Transition
 *
 * Demonstrates the order-disorder phase transition in the Vicsek model.
 * Sweeps noise amplitude and measures the steady-state order parameter,
 * showing the transition from disordered gas to ordered flock.
 */
#include "flocking.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Vicsek Phase Transition (L6 Canonical Problem) ===\n");
    printf("Measuring order parameter vs noise amplitude\n\n");

    swarm_config_t cfg;
    cfg.num_agents = 100;
    cfg.dimension = 2;
    cfg.time_step = 0.1;
    cfg.max_speed = 3.0;
    cfg.max_acceleration = 10.0;
    cfg.boundary_width = 20.0;
    cfg.boundary_height = 20.0;
    cfg.boundary_condition = 0; /* Periodic BC for Vicsek */

    int num_noise = 20;
    int steps = 300;
    int trials = 3;

    printf("%-10s %-12s\n", "Noise", "Order Param");
    printf("---------- ------------\n");

    int ni;
    for (ni = 0; ni < num_noise; ni++) {
        double eta = 0.05 + ni * 0.25; /* 0.05 to 4.80 */
        double mean_order = 0.0;

        int trial;
        for (trial = 0; trial < trials; trial++) {
            cfg.num_agents = 100;
            swarm_state_t *swarm = swarm_init(&cfg);
            if (swarm == NULL) continue;

            vicsek_params_t vp;
            vp.speed = 1.0;
            vp.noise_amplitude = eta;
            vp.interaction_radius = 1.0;
            vp.time_step = 1.0;

            unsigned int rng = 42 + trial * 100 + ni;
            double *history = (double *)malloc(steps * sizeof(double));
            if (history == NULL) {
                swarm_free(swarm);
                continue;
            }

            vicsek_simulate(swarm, &vp, steps, &rng, history);

            /* Average over second half (steady state) */
            int half = steps / 2;
            int s;
            for (s = half; s < steps; s++) {
                mean_order += history[s];
            }

            free(history);
            swarm_free(swarm);
        }

        mean_order /= (trials * (steps - steps / 2));
        printf("%-10.3f %-12.4f\n", eta, mean_order);
    }

    printf("\nPhase transition: order parameter decreases with increasing noise.\n");
    printf("Critical noise (eta_c) ~ 2.0 for this density.\n");
    printf("\n=== Complete ===\n");
    return 0;
}
