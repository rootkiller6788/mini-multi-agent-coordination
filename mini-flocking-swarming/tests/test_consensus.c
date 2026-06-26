#include "consensus.h"
#include "topology.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <math.h>

static int test_discrete_average_consensus(void) {
    int N = 5;
    double values[] = {1.0, 2.0, 3.0, 4.0, 5.0};
    double adj[25] = {0};

    /* Create a ring graph adjacency */
    int i;
    for (i = 0; i < N; i++) {
        adj[i * N + (i + 1) % N] = 1.0;
        adj[(i + 1) % N * N + i] = 1.0;
    }

    consensus_protocol_t params;
    params.protocol_type = 0;
    params.gain = 0.3;
    params.max_iterations = 10000;
    params.tolerance = 1e-6;
    params.use_max_consensus = 0;

    int iters;
    int result = consensus_discrete_average(values, adj, N, &params, &iters);
    assert(result == 0);
    assert(iters < params.max_iterations);

    /* Check convergence to average (3.0) */
    for (i = 0; i < N; i++) {
        assert(fabs(values[i] - 3.0) < 1e-4);
    }

    /* Test convergence check */
    assert(consensus_check_convergence(values, N, 1e-4) == 1);

    /* Null safety */
    int null_result = consensus_discrete_average(NULL, NULL, 0, NULL, NULL);
    assert(null_result == -1);

    return 1;
}

static int test_discrete_max_consensus(void) {
    int N = 5;
    double values[] = {1.0, 5.0, 3.0, 7.0, 2.0};
    double adj[25] = {0};

    /* Complete graph (fast convergence) */
    int i, j;
    for (i = 0; i < N; i++)
        for (j = i + 1; j < N; j++)
            adj[i * N + j] = adj[j * N + i] = 1.0;

    consensus_protocol_t params;
    params.protocol_type = 0;
    params.gain = 1.0;
    params.max_iterations = 100;
    params.tolerance = 1e-10;
    params.use_max_consensus = 1;

    int iters;
    int result = consensus_discrete_max(values, adj, N, &params, &iters, 1);
    assert(result == 0);

    /* All values should be max = 7.0 */
    for (i = 0; i < N; i++)
        assert(fabs(values[i] - 7.0) < 1e-10);

    /* Test min consensus */
    double values2[] = {1.0, 5.0, 3.0, 7.0, 2.0};
    result = consensus_discrete_max(values2, adj, N, &params, &iters, 0);
    assert(result == 0);
    for (i = 0; i < N; i++)
        assert(fabs(values2[i] - 1.0) < 1e-10);

    return 1;
}

static int test_continuous_consensus(void) {
    int N = 4;
    double values[] = {1.0, 2.0, 3.0, 8.0};

    /* Path graph Laplacian: 0-1-2-3 */
    double L[16] = {
         1, -1,  0,  0,
        -1,  2, -1,  0,
         0, -1,  2, -1,
         0,  0, -1,  1
    };

    consensus_continuous_euler(values, L, N, 0.1, 1000);
    assert(consensus_check_convergence(values, N, 0.01) == 1);

    double expected_avg = (1.0 + 2.0 + 3.0 + 8.0) / 4.0;
    int i;
    for (i = 0; i < N; i++)
        assert(fabs(values[i] - expected_avg) < 0.05);

    /* Null safety */
    consensus_continuous_euler(NULL, NULL, 0, 0.0, 0);

    return 1;
}

static int test_consensus_rendezvous(void) {
    swarm_config_t cfg = {4, 2, 0.01, 5.0, 10.0, 100.0, 100.0, 0};
    swarm_state_t *swarm = swarm_init(&cfg);
    assert(swarm != NULL);

    /* Set known positions */
    swarm->agents[0].pos = vec2d_init(10.0, 10.0);
    swarm->agents[1].pos = vec2d_init(90.0, 10.0);
    swarm->agents[2].pos = vec2d_init(10.0, 90.0);
    swarm->agents[3].pos = vec2d_init(90.0, 90.0);

    /* Ring graph Laplacian */
    double L[16] = {
         2, -1,  0, -1,
        -1,  2, -1,  0,
         0, -1,  2, -1,
        -1,  0, -1,  2
    };

    consensus_position_rendezvous(swarm, L, 0.01, 5000);

    /* All agents should converge near centroid (50, 50) */
    int i;
    for (i = 0; i < 4; i++) {
        assert(fabs(swarm->agents[i].pos.x - 50.0) < 1.0);
        assert(fabs(swarm->agents[i].pos.y - 50.0) < 1.0);
    }

    swarm_free(swarm);
    return 1;
}

int main(void) {
    int passed = 0;
    passed += test_discrete_average_consensus();
    passed += test_discrete_max_consensus();
    passed += test_continuous_consensus();
    passed += test_consensus_rendezvous();
    printf("test_consensus: %d/4 tests passed\n", passed);
    assert(passed == 4);
    printf("All consensus tests passed!\n");
    return 0;
}
