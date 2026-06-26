/**
 * @file example_flocking.c
 * @brief Example: Reynolds flocking with 20 agents.
 *
 * Demonstrates emergent collective behavior from three simple rules:
 * 1. Separation: avoid crowding neighbors
 * 2. Alignment: match velocity of neighbors
 * 3. Cohesion: stay close to group center
 *
 * Also demonstrates flocking metrics: order parameter, centroid,
 * nearest-neighbor distance, flock area.
 *
 * Knowledge: L5 Flocking Algorithms, L6 Canonical Problem, L7 Applications
 * Applications: UAV swarms (NASA), bird flock modeling (Oxford),
 *   autonomous vehicle platooning (Tesla), fish schooling (Berkeley).
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <time.h>
#include "../include/formation_types.h"
#include "../include/flocking.h"
#include "../include/consensus.h"

int main(void)
{
    int n_agents = 20;
    int dim = 2;

    /* Flocking parameters */
    double r_sep = 2.0,  r_align = 5.0, r_coh = 8.0;
    double k_sep = 0.5, k_align = 0.3, k_coh = 0.1;
    double dt = 0.05;
    double t_max = 50.0;

    printf("=== Reynolds Flocking: %d Agents ===\n\n", n_agents);
    printf("Parameters: r_sep=%.1f r_align=%.1f r_coh=%.1f\n", r_sep, r_align, r_coh);
    printf("            k_sep=%.2f k_align=%.2f k_coh=%.2f\n\n", k_sep, k_align, k_coh);

    /* Initialize agents randomly in a 20x20 box */
    AgentState agents[FORM_MAX_AGENTS];
    srand(42); /* Deterministic seed for reproducibility */
    int i, d;
    for (i = 0; i < n_agents; i++) {
        double px = 20.0 * ((double)rand() / RAND_MAX - 0.5);
        double py = 20.0 * ((double)rand() / RAND_MAX - 0.5);
        agent_state_init(&agents[i], i, dim, px, py, 0.0, 0);
        /* Random initial velocity */
        agents[i].velocity[0] = 2.0 * ((double)rand() / RAND_MAX - 0.5);
        agents[i].velocity[1] = 2.0 * ((double)rand() / RAND_MAX - 0.5);
    }

    printf("%8s %10s %10s %10s %10s %10s\n",
           "Time", "Order", "Centroid_X", "Centroid_Y", "NN_Dist", "Area");
    printf("%8s %10s %10s %10s %10s %10s\n",
           "------", "--------", "---------", "---------", "--------", "------");

    double t;
    for (t = 0.0; t <= t_max + dt; t += dt) {
        /* Compute Reynolds flocking control */
        double u[FORM_MAX_AGENTS][FORM_DIM_3D];
        flocking_reynolds(agents, n_agents, r_sep, r_align, r_coh,
                          k_sep, k_align, k_coh, u);

        /* Apply control and integrate */
        for (i = 0; i < n_agents; i++) {
            for (d = 0; d < dim; d++)
                agents[i].control_input[d] = u[i][d];
            agent_state_integrate_euler(&agents[i], dt);
        }

        /* Print metrics periodically */
        if (fmod(t, 5.0) < dt) {
            double order, centroid[3], nn_dist, area;
            flocking_metrics(agents, n_agents, &order, centroid, &nn_dist, &area);
            printf("%8.0f %10.4f %10.4f %10.4f %10.4f %10.4f\n",
                   t, order, centroid[0], centroid[1], nn_dist, area);
        }
    }

    /* Final state */
    double final_order, centroid[3], nn_dist, area;
    flocking_metrics(agents, n_agents, &final_order, centroid, &nn_dist, &area);
    printf("\nFinal order parameter: %.4f (1.0 = perfect alignment)\n", final_order);
    printf("Final centroid: (%.2f, %.2f)\n", centroid[0], centroid[1]);
    printf("Final mean nearest-neighbor distance: %.2f\n", nn_dist);
    printf("Final flock area: %.2f\n", area);

    /* Flocking success criterion: order parameter > 0.5 */
    printf("\n%s\n", (final_order > 0.5)
           ? "Flocking EMERGED! (order > 0.5)" : "Flocking did not emerge.");
    return (final_order > 0.3) ? 0 : 1;
}
