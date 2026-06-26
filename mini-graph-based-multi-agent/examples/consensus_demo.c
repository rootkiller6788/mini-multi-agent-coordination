#include "agent_graph.h"
#include "consensus_graph.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Consensus on Graphs Demo ===\n\n");
    int n = 10;
    AgentGraph* g = agent_graph_create(n, TOPO_UNDIRECTED, 2);

    /* Create agents in a circle */
    for (int i = 0; i < n; i++) {
        double angle = 2.0 * 3.1415926535 * i / n;
        agent_graph_add_agent(g, "agent", AGENT_FOLLOWER,
                               cos(angle)*10.0, sin(angle)*10.0);
    }
    agent_graph_build_ring(g);

    /* Average consensus: find average of initial values */
    ConsensusState* cs = consensus_create(n, CONSENSUS_AVERAGE,
                                           CONSENSUS_DISCRETE, 1);
    double init[10] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0};
    consensus_set_initial_values(cs, init);
    cs->step_size = 0.3;

    printf("Initial values: ");
    for (int i = 0; i < n; i++) printf("%.1f ", init[i]);
    printf("\nExpected average: 5.5\n\n");

    /* Run consensus */
    consensus_run(cs, g, 500, 1e-6);

    printf("After %d iterations:\n", cs->iteration);
    printf("  Final values: ");
    for (int i = 0; i < n && i < 8; i++)
        printf("%.4f ", cs->current_values[i]);
    printf("\n  Final average: %.4f\n", cs->metrics.final_avg);
    printf("  Final disagreement: %.6e\n", cs->metrics.final_disagreement);
    printf("  Convergence rate: %.4f\n", cs->metrics.convergence_rate);
    printf("  Settling time: %.2f iterations\n", cs->metrics.settling_time);

    /* Compare different consensus protocols */
    printf("\n--- Protocol Comparison ---\n");
    ConsensusType types[] = {CONSENSUS_AVERAGE, CONSENSUS_MAX, CONSENSUS_MIN,
                              CONSENSUS_FINITE_TIME};
    const char* names[] = {"Average", "Max", "Min", "Finite-Time"};
    for (int t = 0; t < 4; t++) {
        ConsensusState* cs2 = consensus_create(n, types[t], CONSENSUS_DISCRETE, 1);
        cs2->step_size = 0.3;
        consensus_set_initial_values(cs2, init);
        consensus_run(cs2, g, 200, 1e-6);
        printf("  %s: %d iters, final=%.4f, converged=%s\n",
               names[t], cs2->iteration, cs2->current_values[0],
               cs2->metrics.converged ? "YES" : "NO");
        consensus_free(cs2);
    }

    consensus_free(cs);
    agent_graph_free(g);
    printf("\n=== Consensus Demo Complete ===\n");
    return 0;
}