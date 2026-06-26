#include "agent_graph.h"
#include "formation_graph.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Formation Control Demo ===\n\n");
    int n = 6;
    AgentGraph* g = agent_graph_create(n, TOPO_UNDIRECTED, 2);

    /* Place agents in a distorted hexagon */
    double init_poses[6][2] = {
        {5.0, 0.0}, {3.0, 4.0}, {-1.0, 5.0},
        {-4.0, 1.0}, {-2.0, -3.0}, {2.0, -4.0}
    };
    for (int i = 0; i < n; i++)
        agent_graph_add_agent(g, "agent", AGENT_FOLLOWER,
                               init_poses[i][0], init_poses[i][1]);
    agent_graph_build_complete(g);

    /* Create a regular hexagon formation */
    FormationSpec* form = formation_create(FORMATION_DISTANCE_BASED,
                                            SHAPE_HEXAGON, n);
    formation_define_hexagon(form, 3.0);

    printf("Initial positions:\n");
    for (int i = 0; i < n; i++)
        printf("  Agent %d: (%.2f, %.2f)\n", i,
               g->agents[i].pose_2d.x, g->agents[i].pose_2d.y);

    printf("\nDesired: regular hexagon, side=3.0\n");
    printf("Number of distance constraints: %d\n", form->n_dist_constraints);
    printf("Laman condition check: |E|=%d, 2n-3=%d, minimally rigid=%s\n",
           form->n_dist_constraints, 2*n-3,
           formation_check_laman_condition(form, g) ? "YES" : "NO");

    /* Run formation control */
    printf("\nRunning formation gradient control...\n");
    for (int iter = 0; iter < 500; iter++) {
        formation_distance_gradient(form, g, 0.05);
        if (iter % 100 == 0) {
            printf("  iter %3d: max_error=%.4f, rms_error=%.4f, energy=%.4f\n",
                   iter, form->max_error, form->rms_error,
                   form->formation_energy);
        }
    }

    printf("\nFinal positions:\n");
    for (int i = 0; i < n; i++)
        printf("  Agent %d: (%.4f, %.4f)\n", i,
               g->agents[i].pose_2d.x, g->agents[i].pose_2d.y);
    printf("Final errors: total=%.4f, max=%.4f, rms=%.4f\n",
           form->total_error, form->max_error, form->rms_error);

    formation_free(form);
    agent_graph_free(g);
    printf("\n=== Formation Demo Complete ===\n");
    return 0;
}