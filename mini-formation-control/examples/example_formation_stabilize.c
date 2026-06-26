/**
 * @file example_formation_stabilize.c
 * @brief Example: Stabilize 4-agent square formation using gradient control.
 *
 * Demonstrates the core formation control loop:
 * 1. Define a framework (square with diagonals) with desired edge lengths
 * 2. Initialize agents near the desired positions
 * 3. Apply gradient descent formation controller
 * 4. Print formation error over time
 *
 * Knowledge: L5 Gradient-Based Formation Control, L6 Canonical Problem
 */

#include <stdio.h>
#include <math.h>
#include "../include/formation_types.h"
#include "../include/formation_control.h"
#include "../include/consensus.h"

int main(void)
{
    int n_agents = 4;
    int dim = 2;
    double dt = 0.01;
    double t_max = 20.0;
    double K_p = 1.0;
    double K_d = 2.0;

    printf("=== Formation Stabilization: 4-Agent Square ===\n\n");

    /* Build framework: square with one diagonal */
    Framework fw;
    framework_init(&fw, n_agents, dim);

    /* Desired positions: square of side length 1.0 */
    framework_set_position(&fw, 0, 0.0, 0.0, 0.0);
    framework_set_position(&fw, 1, 1.0, 0.0, 0.0);
    framework_set_position(&fw, 2, 1.0, 1.0, 0.0);
    framework_set_position(&fw, 3, 0.0, 1.0, 0.0);

    /* Edges: square perimeter + one diagonal (for rigidity) */
    formation_graph_add_edge(&fw.graph, 0, 1, 1.0);
    formation_graph_add_edge(&fw.graph, 1, 2, 1.0);
    formation_graph_add_edge(&fw.graph, 2, 3, 1.0);
    formation_graph_add_edge(&fw.graph, 3, 0, 1.0);
    formation_graph_add_edge(&fw.graph, 0, 2, 1.0); /* diagonal for rigidity */
    formation_graph_build_laplacian(&fw.graph);

    fw.edge_lengths[0] = 1.0;
    fw.edge_lengths[1] = 1.0;
    fw.edge_lengths[2] = 1.0;
    fw.edge_lengths[3] = 1.0;
    fw.edge_lengths[4] = sqrt(2.0);

    /* Initialize agents with perturbed positions */
    AgentState agents[4];
    agent_state_init(&agents[0], 0, dim, 0.3, -0.2, 0.0, 0);
    agent_state_init(&agents[1], 1, dim, 1.4, 0.3, 0.0, 0);
    agent_state_init(&agents[2], 2, dim, 0.8, 1.5, 0.0, 0);
    agent_state_init(&agents[3], 3, dim, -0.5, 0.7, 0.0, 0);

    printf("Initial positions:\n");
    int i;
    for (i = 0; i < n_agents; i++)
        printf("  Agent %d: (%.2f, %.2f)\n", i,
               agents[i].position[0], agents[i].position[1]);

    printf("\nDesired edge lengths: 1.0, 1.0, 1.0, 1.0, sqrt(2)=1.414\n");
    printf("Simulating for t=%.0f s with dt=%.3f...\n\n", t_max, dt);

    /* Simulation loop */
    double t;
    int steps = 0;
    for (t = 0.0; t < t_max; t += dt) {
        double u[4][FORM_DIM_3D];
        int i, d;
        /* Update framework positions to current agent positions */
        for (i = 0; i < n_agents; i++) {
            fw.positions[i][0] = agents[i].position[0];
            fw.positions[i][1] = agents[i].position[1];
        }
        /* Compute control */
        formation_control_gradient_descent(&fw, agents, K_p, K_d, u);
        /* Apply control and integrate */
        for (i = 0; i < n_agents; i++) {
            for (d = 0; d < dim; d++)
                agents[i].control_input[d] = u[i][d];
            agent_state_integrate_euler(&agents[i], dt);
        }
        steps++;
    }

    printf("Final positions (after %d steps):\n", steps);
    for (i = 0; i < n_agents; i++)
        printf("  Agent %d: (%.4f, %.4f)\n", i,
               agents[i].position[0], agents[i].position[1]);

    /* Compute formation error */
    double desired_dists[] = {1.0, 1.0, 1.0, 1.0, sqrt(2.0)};
    double error = framework_formation_error(&fw, desired_dists);
    printf("\nFormation error (RMS): %.6f\n", error);

    /* Check convergence */
    FormationPotential pot;
    formation_potential_eval(&fw, &pot);
    printf("Final potential value V(p): %.6f\n", pot.potential_value);
    printf("V -> 0 => formation achieved.\n");

    return (error < 0.01) ? 0 : 1;
}
