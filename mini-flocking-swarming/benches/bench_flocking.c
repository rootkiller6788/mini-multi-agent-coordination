/**
 * mini-flocking-swarming: Performance Benchmarks
 *
 * Benchmarks for flocking algorithms at varying scales.
 */
#include "flocking.h"
#include "topology.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static double get_time_ms(void) {
    return (double)clock() / CLOCKS_PER_SEC * 1000.0;
}

int main(void) {
    printf("=== Flocking Performance Benchmarks ===\n\n");

    int sizes[] = {10, 50, 100, 200};
    int num_sizes = 4;
    int num_steps = 50;

    printf("%-8s %-14s %-14s %-14s\n",
           "N", "Reynolds(ms)", "Vicsek(ms)", "CSmale(ms)");
    printf("-------- -------------- -------------- --------------\n");

    int si;
    for (si = 0; si < num_sizes; si++) {
        int N = sizes[si];

        swarm_config_t cfg;
        cfg.num_agents = N;
        cfg.dimension = 2;
        cfg.time_step = 0.1;
        cfg.max_speed = 3.0;
        cfg.max_acceleration = 5.0;
        cfg.boundary_width = 100.0;
        cfg.boundary_height = 100.0;
        cfg.boundary_condition = 0;

        /* Reynolds benchmark */
        swarm_state_t *swarm = swarm_init(&cfg);
        if (swarm) {
            reynolds_params_t rp = {1.5, 1.0, 1.0, 15.0, 30.0, 40.0, 0.5};
            double t0 = get_time_ms();
            int step;
            for (step = 0; step < num_steps; step++)
                reynolds_flocking_step(swarm, &rp);
            double t_reynolds = get_time_ms() - t0;
            swarm_free(swarm);

            /* Vicsek benchmark */
            swarm = swarm_init(&cfg);
            if (swarm) {
                vicsek_params_t vp = {1.0, 0.5, 10.0, 1.0};
                unsigned int rng = 42;
                t0 = get_time_ms();
                for (step = 0; step < num_steps; step++)
                    vicsek_update_step(swarm, &vp, &rng);
                double t_vicsek = get_time_ms() - t0;
                swarm_free(swarm);

                /* Cucker-Smale benchmark */
                swarm = swarm_init(&cfg);
                if (swarm) {
                    cucker_smale_params_t csp = {0.25, 1.0, 2.0, 0.1};
                    t0 = get_time_ms();
                    for (step = 0; step < num_steps; step++)
                        cucker_smale_update_step(swarm, &csp);
                    double t_cs = get_time_ms() - t0;
                    swarm_free(swarm);

                    printf("%-8d %-14.2f %-14.2f %-14.2f\n",
                           N, t_reynolds, t_vicsek, t_cs);
                }
            }
        }
    }

    printf("\n=== Benchmark Complete ===\n");
    return 0;
}
