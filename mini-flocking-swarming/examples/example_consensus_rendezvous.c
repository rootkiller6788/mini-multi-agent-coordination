/**
 * L6 Canonical Problem: Rendezvous via Consensus
 *
 * Demonstrates the rendezvous problem: agents starting at arbitrary
 * positions converge to a common meeting point using only local
 * information exchange (consensus protocol).
 */
#include "consensus.h"
#include "topology.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Rendezvous via Consensus (L6 Canonical Problem) ===\n");
    printf("8 agents converge to common position via nearest-neighbor consensus\n\n");

    swarm_config_t cfg;
    cfg.num_agents = 8;
    cfg.dimension = 2;
    cfg.time_step = 0.1;
    cfg.max_speed = 5.0;
    cfg.max_acceleration = 10.0;
    cfg.boundary_width = 100.0;
    cfg.boundary_height = 100.0;
    cfg.boundary_condition = 0;

    swarm_state_t *swarm = swarm_init(&cfg);
    if (swarm == NULL) {
        printf("Error: failed to initialize swarm\n");
        return 1;
    }

    printf("Initial positions:\n");
    int i;
    for (i = 0; i < 8; i++) {
        printf("  Agent %d: (%.1f, %.1f)\n", i,
               swarm->agents[i].pos.x, swarm->agents[i].pos.y);
    }

    /* Build proximity graph from current positions */
    graph_t *g = topology_graph_init(8);
    if (g == NULL) { swarm_free(swarm); return 1; }

    topology_proximity_graph(swarm, 50.0, g);

    /* Rendezvous via position consensus */
    int total_steps = 1000;
    consensus_position_rendezvous(swarm, g->laplacian, 0.01, total_steps);

    printf("\nFinal positions (after %d consensus steps):\n", total_steps);
    double cx = 0.0, cy = 0.0;
    for (i = 0; i < 8; i++) {
        printf("  Agent %d: (%.3f, %.3f)\n", i,
               swarm->agents[i].pos.x, swarm->agents[i].pos.y);
        cx += swarm->agents[i].pos.x;
        cy += swarm->agents[i].pos.y;
    }
    cx /= 8.0; cy /= 8.0;
    printf("\nCentroid: (%.3f, %.3f)\n", cx, cy);

    /* Check rendezvous: all agents should be very close to centroid */
    double max_dev = 0.0;
    for (i = 0; i < 8; i++) {
        double dev = sqrt(pow(swarm->agents[i].pos.x - cx, 2) +
                         pow(swarm->agents[i].pos.y - cy, 2));
        if (dev > max_dev) max_dev = dev;
    }
    printf("Max deviation from centroid: %.4f\n", max_dev);

    if (max_dev < 1.0) {
        printf("\nRendezvous achieved! (max deviation < 1.0)\n");
    }

    topology_graph_free(g);
    swarm_free(swarm);
    printf("\n=== Complete ===\n");
    return 0;
}
