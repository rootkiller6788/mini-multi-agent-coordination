/**
 * L7 Application: UAV Formation Flight
 *
 * Demonstrates virtual structure formation control for UAV swarm.
 * Agents maintain V-formation while the virtual structure moves
 * along a circular trajectory, mimicking migrating bird formations
 * for energy efficiency.
 */
#include "formation.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("=== UAV Formation Flight (L7 Application) ===\n");
    printf("5 UAVs in V-formation, circular trajectory\n\n");

    int num_agents = 5;
    double spacing = 5.0;
    double v_angle = 30.0 * M_PI / 180.0; /* 30 degrees */

    /* Create V-formation specification */
    formation_spec_t spec;
    formation_spec_create_v(num_agents, spacing, v_angle, &spec);
    printf("V-formation created with %d agents, %.0f deg angle\n",
           num_agents, v_angle * 180.0 / M_PI);

    /* Initialize swarm */
    swarm_config_t cfg;
    cfg.num_agents = num_agents;
    cfg.dimension = 2;
    cfg.time_step = 0.05;
    cfg.max_speed = 10.0;
    cfg.max_acceleration = 5.0;
    cfg.boundary_width = 200.0;
    cfg.boundary_height = 200.0;
    cfg.boundary_condition = 0;

    swarm_state_t *swarm = swarm_init(&cfg);
    if (swarm == NULL) {
        formation_spec_free(&spec);
        printf("Error: failed to initialize swarm\n");
        return 1;
    }

    /* Initialize agents near desired formation positions */
    int i;
    for (i = 0; i < num_agents; i++) {
        swarm->agents[i].pos.x = spec.offsets[2 * i] + 100.0;
        swarm->agents[i].pos.y = spec.offsets[2 * i + 1] + 100.0;
        swarm->agents[i].vel = vec2d_init(0.0, 0.0);
    }

    printf("Initial formation error: %.2f\n",
           formation_error(swarm, &spec));
    printf("Running virtual structure formation...\n\n");

    /* Simulate circular trajectory */
    double radius = 50.0;
    double omega = 0.2; /* Angular velocity */
    int steps = 200;

    for (i = 0; i < steps; i++) {
        double theta = omega * i * cfg.time_step;
        vec2d_t center;
        center.x = 100.0 + radius * cos(theta);
        center.y = 100.0 + radius * sin(theta);

        vec2d_t velocity;
        velocity.x = -radius * omega * sin(theta);
        velocity.y =  radius * omega * cos(theta);

        formation_virtual_structure_step(swarm, &spec, center, velocity, omega,
                                         cfg.time_step);
    }

    double final_error = formation_error(swarm, &spec);
    printf("Final formation error: %.2f\n", final_error);

    if (final_error < 2.0) {
        printf("\nFormation maintained! (error < 2.0)\n");
    }

    formation_spec_free(&spec);
    swarm_free(swarm);
    printf("\n=== Complete ===\n");
    return 0;
}
