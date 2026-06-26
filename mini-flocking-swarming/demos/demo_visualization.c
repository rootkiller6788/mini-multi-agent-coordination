/**
 * mini-flocking-swarming: CSV Visualization Demo
 *
 * Outputs agent trajectories as CSV for external visualization.
 * Compatible with Python matplotlib, ParaView, or GNUplot.
 */
#include "flocking.h"
#include <stdio.h>
#include <stdlib.h>

int main(void) {
    printf("# Flocking Visualization Data (CSV format)\n");
    printf("# Columns: step, agent_id, pos_x, pos_y, vel_x, vel_y\n");
    printf("# Use with: python plot_trajectories.py < this_output.csv\n\n");

    swarm_config_t cfg;
    cfg.num_agents = 30;
    cfg.dimension = 2;
    cfg.time_step = 0.1;
    cfg.max_speed = 3.0;
    cfg.max_acceleration = 5.0;
    cfg.boundary_width = 100.0;
    cfg.boundary_height = 100.0;
    cfg.boundary_condition = 1;

    swarm_state_t *swarm = swarm_init(&cfg);
    if (swarm == NULL) return 1;

    reynolds_params_t rp = {1.5, 1.0, 1.0, 15.0, 30.0, 40.0, 0.5};

    printf("step,agent_id,pos_x,pos_y,vel_x,vel_y\n");
    int step, i;
    for (step = 0; step < 200; step++) {
        for (i = 0; i < cfg.num_agents; i++) {
            printf("%d,%d,%.3f,%.3f,%.3f,%.3f\n",
                   step, i,
                   swarm->agents[i].pos.x, swarm->agents[i].pos.y,
                   swarm->agents[i].vel.x, swarm->agents[i].vel.y);
        }
        reynolds_flocking_step(swarm, &rp);
    }

    swarm_free(swarm);
    fprintf(stderr, "CSV visualization data written to stdout.\n");
    return 0;
}
