#include "agent_graph.h"
#include "graph_coordination.h"
#include "spectral_agent.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Flocking and Spectral Analysis Demo ===\n\n");
    int n = 15;
    AgentGraph* g = agent_graph_create(n, TOPO_PROXIMITY, 2);

    /* Create agents at random positions */
    srand(42);
    for (int i = 0; i < n; i++) {
        double x = (double)rand() / RAND_MAX * 30.0;
        double y = (double)rand() / RAND_MAX * 30.0;
        int id = agent_graph_add_agent(g, "bird", AGENT_FOLLOWER, x, y);
        g->agents[id].pose_2d.theta = (double)rand() / RAND_MAX * 6.283;
        g->agents[id].pose_2d.v = 1.0;
    }

    /* Build proximity graph */
    agent_graph_build_proximity(g, 10.0);
    printf("Proximity graph: %d agents, %d edges\n", g->n_agents, g->n_edges);

    /* Spectral analysis */
    agent_graph_compute_spectral(g);
    agent_graph_compute_metrics(g);
    printf("Graph metrics: lambda2=%.4f, sync=%.4f, avg_path=%.2f, clustering=%.3f\n",
           g->lambda2, g->synchronizability, g->avg_path_length, g->clustering_coeff);

    /* Spectral clustering */
    int k = spectral_optimal_clusters(g, 5);
    SpectralClustering* sc = spectral_cluster_agents(g, k, true);
    printf("Optimal clusters: %d, silhouette=%.3f\n", k, sc->silhouette_score);
    spectral_clustering_free(sc);

    /* Flocking */
    FlockingParams* fp = flocking_create();
    fp->goal[0] = 15.0; fp->goal[1] = 15.0;
    fp->separation_range = 5.0;
    fp->alignment_range = 10.0;

    printf("\nInitial order parameter: ");
    flocking_order_parameter(fp, g);
    printf("%.3f\n", fp->order_parameter);

    printf("Running flocking simulation...\n");
    for (int iter = 0; iter < 200; iter++) {
        /* Update proximity graph */
        agent_graph_build_proximity(g, 10.0);
        flocking_update(fp, g, 0.05);
        if (iter % 50 == 0) {
            printf("  iter %3d: order=%.3f, spread=%.2f, edges=%d\n",
                   iter, fp->order_parameter, fp->group_spread, g->n_edges);
        }
    }

    printf("Final order parameter: %.3f\n", fp->order_parameter);
    printf("Final group spread: %.2f\n", fp->group_spread);

    /* Vicsek model comparison */
    FlockingParams* fp2 = flocking_create();
    printf("\nVicsek model (10 steps, noise=0.1):\n");
    for (int iter = 0; iter < 10; iter++) {
        flocking_vicsek_update(fp2, g, 0.1, 0.05);
        printf("  step %d: order=%.3f\n", iter, fp2->order_parameter);
    }

    flocking_free(fp); flocking_free(fp2);
    agent_graph_free(g);
    printf("\n=== Flocking Demo Complete ===\n");
    return 0;
}