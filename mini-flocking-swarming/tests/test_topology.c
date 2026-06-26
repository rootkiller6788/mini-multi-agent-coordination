#include "topology.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <math.h>

static int test_graph_init_free(void) {
    graph_t *g = topology_graph_init(5);
    assert(g != NULL);
    assert(g->num_vertices == 5);
    assert(g->num_edges == 0);
    assert(g->adjacency != NULL);
    assert(g->laplacian != NULL);
    assert(g->degree != NULL);

    topology_graph_free(g);

    /* Null safety */
    topology_graph_free(NULL);

    return 1;
}

static int test_proximity_graph(void) {
    swarm_config_t cfg = {4, 2, 0.1, 5.0, 10.0, 100.0, 100.0, 0};
    swarm_state_t *swarm = swarm_init(&cfg);
    assert(swarm != NULL);

    /* Place agents at corners of a unit square */
    swarm->agents[0].pos = vec2d_init(0.0, 0.0);
    swarm->agents[1].pos = vec2d_init(1.0, 0.0);
    swarm->agents[2].pos = vec2d_init(0.0, 1.0);
    swarm->agents[3].pos = vec2d_init(1.0, 1.0);

    graph_t *g = topology_graph_init(4);
    assert(g != NULL);

    /* Radius 0.6: only edges (0,2) and (1,3) exist (distance=1.0 > 0.6) */
    /* Actually all distances are >= 1.0, so radius=0.6 => no edges */
    topology_proximity_graph(swarm, 0.6, g);
    assert(g->num_edges == 0);
    assert(topology_is_connected(g) == 0);

    /* Radius 1.5: unit square fully connected */
    topology_proximity_graph(swarm, 1.5, g);
    assert(g->num_edges >= 4); /* At least the perimeter */
    assert(topology_is_connected(g) == 1);
    assert(topology_algebraic_connectivity(g) > 0.0);

    topology_graph_free(g);
    swarm_free(swarm);

    /* Null safety */
    topology_proximity_graph(NULL, 0.0, NULL);

    return 1;
}

static int test_graph_laplacian_properties(void) {
    graph_t *g = topology_graph_init(3);
    assert(g != NULL);

    /* Path graph: 0-1-2 */
    g->adjacency[0 * 3 + 1] = g->adjacency[1 * 3 + 0] = 1.0;
    g->adjacency[1 * 3 + 2] = g->adjacency[2 * 3 + 1] = 1.0;
    g->degree[0] = 1; g->degree[1] = 2; g->degree[2] = 1;
    g->num_edges = 2;

    topology_compute_laplacian(g);

    /* L * [1,1,1]^T = [0,0,0]^T (constant vector is null space) */
    double sum0 = g->laplacian[0] + g->laplacian[1] + g->laplacian[2];
    double sum3 = g->laplacian[3] + g->laplacian[4] + g->laplacian[5];
    double sum6 = g->laplacian[6] + g->laplacian[7] + g->laplacian[8];
    assert(fabs(sum0) < 1e-10);
    assert(fabs(sum3) < 1e-10);
    assert(fabs(sum6) < 1e-10);

    /* Connected graph */
    assert(topology_is_connected(g) == 1);

    topology_graph_free(g);
    return 1;
}

static int test_graph_diameter(void) {
    graph_t *g = topology_graph_init(4);
    assert(g != NULL);

    /* Path graph: 0-1-2-3, diameter = 3 */
    g->adjacency[0 * 4 + 1] = g->adjacency[1 * 4 + 0] = 1.0;
    g->adjacency[1 * 4 + 2] = g->adjacency[2 * 4 + 1] = 1.0;
    g->adjacency[2 * 4 + 3] = g->adjacency[3 * 4 + 2] = 1.0;
    g->degree[0] = 1; g->degree[1] = 2; g->degree[2] = 2; g->degree[3] = 1;
    g->num_edges = 3;

    int diam = topology_graph_diameter(g);
    assert(diam == 3);

    topology_graph_free(g);
    return 1;
}

static int test_connected_components(void) {
    graph_t *g = topology_graph_init(5);
    assert(g != NULL);

    /* Two components: {0,1} and {2,3,4} */
    g->adjacency[0 * 5 + 1] = g->adjacency[1 * 5 + 0] = 1.0;
    g->adjacency[2 * 5 + 3] = g->adjacency[3 * 5 + 2] = 1.0;
    g->adjacency[3 * 5 + 4] = g->adjacency[4 * 5 + 3] = 1.0;
    g->degree[0] = 1; g->degree[1] = 1;
    g->degree[2] = 1; g->degree[3] = 2; g->degree[4] = 1;
    g->num_edges = 3;

    int comps[5];
    int nc = topology_connected_components(g, comps);
    assert(nc == 2);
    assert(comps[0] == comps[1]);
    assert(comps[2] == comps[3] && comps[3] == comps[4]);
    assert(comps[0] != comps[2]);

    topology_graph_free(g);
    return 1;
}

static int test_switching_topology(void) {
    swarm_config_t cfg = {4, 2, 0.1, 5.0, 10.0, 100.0, 100.0, 0};
    swarm_state_t *swarm = swarm_init(&cfg);
    assert(swarm != NULL);

    swarm->agents[0].pos = vec2d_init(0.0, 0.0);
    swarm->agents[1].pos = vec2d_init(1.0, 0.0);
    swarm->agents[2].pos = vec2d_init(0.0, 1.0);
    swarm->agents[3].pos = vec2d_init(1.0, 1.0);

    graph_t *g = topology_graph_init(4);
    assert(g != NULL);

    /* With switching prob=0, all edges kept (same as proximity graph) */
    topology_switching_graph(swarm, NULL, 1.5, 0.0, g);
    assert(g->num_edges >= 4);

    /* With switching prob=1, all edges dropped */
    topology_switching_graph(swarm, NULL, 1.5, 1.0, g);
    assert(g->num_edges == 0);

    /* Null safety */
    topology_switching_graph(NULL, NULL, 0.0, 0.0, NULL);

    topology_graph_free(g);
    swarm_free(swarm);
    return 1;
}

int main(void) {
    int passed = 0;
    passed += test_graph_init_free();
    passed += test_proximity_graph();
    passed += test_graph_laplacian_properties();
    passed += test_graph_diameter();
    passed += test_connected_components();
    passed += test_switching_topology();
    printf("test_topology: %d/6 tests passed\n", passed);
    assert(passed == 6);
    printf("All topology tests passed!\n");
    return 0;
}
