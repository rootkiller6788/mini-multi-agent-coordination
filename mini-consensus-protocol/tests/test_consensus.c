/**
 * test_consensus.c — Comprehensive tests for Consensus Protocol module
 *
 * Tests cover L1-L8 knowledge items across all source files.
 * Each test validates a specific knowledge point.
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include "consensus_core.h"
#include "consensus_continuous.h"
#include "consensus_discrete.h"
#include "consensus_maxmin.h"
#include "consensus_weighted.h"
#include "consensus_applications.h"

#define N 5
#define DT 0.01
#define EPSILON_D 0.1
#define THRESHOLD 1e-4

/* Tolerance for floating-point comparisons */
static int double_near(double a, double b, double tol) {
    return fabs(a - b) < tol;
}

static int test_count = 0;
static int pass_count = 0;

#define RUN_TEST(name) do { \
    test_count++; \
    printf("  %-55s ", #name); \
    int _r = test_##name(); \
    if (_r == 0) { printf("PASS\n"); pass_count++; } \
    else { printf("FAIL (code=%d)\n", _r); } \
} while(0)

/* =====================================================================
 * L1 Tests — Data structure initialization
 * ===================================================================== */

static int test_l1_graph_alloc(void) {
    consensus_graph *g = consensus_graph_alloc(5, 0);
    assert(g != NULL);
    assert(g->n == 5);
    assert(g->directed == 0);
    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l1_agent_alloc(void) {
    consensus_agent *agents = consensus_agents_alloc(10);
    assert(agents != NULL);
    for (size_t i = 0; i < 10; i++) {
        assert(agents[i].id == i);
    }
    consensus_agents_free(agents, 10);
    return 0;
}

static int test_l1_system_alloc(void) {
    consensus_system *sys = consensus_system_alloc(5, 0);
    assert(sys != NULL);
    assert(sys->n == 5);
    assert(sys->graph.n == 5);
    assert(sys->agents != NULL);
    consensus_system_free(sys);
    return 0;
}

/* =====================================================================
 * L2 Tests — Graph operations, core concepts
 * ===================================================================== */

static int test_l2_graph_complete(void) {
    consensus_graph *g = consensus_graph_alloc(5, 0);
    assert(g != NULL);
    assert(consensus_graph_complete(g) == 0);
    assert(consensus_graph_is_connected(g) == 1);

    /* Check degrees: each vertex in K5 has degree 4 */
    for (size_t i = 0; i < 5; i++) {
        assert(consensus_graph_degree(g, i) == 4);
    }
    assert(consensus_graph_max_degree(g) == 4);

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l2_graph_cycle(void) {
    consensus_graph *g = consensus_graph_alloc(5, 0);
    assert(consensus_graph_cycle(g) == 0);
    assert(consensus_graph_is_connected(g) == 1);

    /* Each vertex in C5 has degree 2 */
    assert(consensus_graph_degree(g, 0) == 2);

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l2_graph_path(void) {
    consensus_graph *g = consensus_graph_alloc(5, 0);
    assert(consensus_graph_path(g) == 0);
    assert(consensus_graph_is_connected(g) == 1);

    /* End vertices have degree 1, interior 2 */
    assert(consensus_graph_degree(g, 0) == 1);
    assert(consensus_graph_degree(g, 2) == 2);
    assert(consensus_graph_degree(g, 4) == 1);

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l2_graph_star(void) {
    consensus_graph *g = consensus_graph_alloc(5, 0);
    assert(consensus_graph_star(g) == 0);
    assert(consensus_graph_is_connected(g) == 1);

    /* Center has degree 4, leaves have degree 1 */
    assert(consensus_graph_degree(g, 0) == 4);
    assert(consensus_graph_degree(g, 1) == 1);

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l2_graph_edges(void) {
    consensus_graph *g = consensus_graph_alloc(3, 0);
    assert(consensus_graph_add_edge(g, 0, 1, 1.0) == 0);
    assert(consensus_graph_add_edge(g, 1, 2, 2.0) == 0);
    assert(consensus_graph_update_laplacian(g) == 0);

    /* Check Laplacian: L[0][1] = -1, L[1][2] = -2 */
    assert(double_near(g->L[0 * 3 + 1], -1.0, 1e-10));
    assert(double_near(g->L[1 * 3 + 2], -2.0, 1e-10));
    /* Check degree: D[0] = 1, D[1] = 1+2 = 3, D[2] = 2 */
    assert(double_near(g->D[0], 1.0, 1e-10));
    assert(double_near(g->D[1], 3.0, 1e-10));
    assert(double_near(g->D[2], 2.0, 1e-10));

    consensus_graph_free(g);
    free(g);
    return 0;
}

/* =====================================================================
 * L3 Tests — Spectral analysis, eigenvalues
 * ===================================================================== */

static int test_l3_laplacian_eigen(void) {
    consensus_graph *g = consensus_graph_alloc(3, 0);
    assert(consensus_graph_complete(g) == 0);

    consensus_laplacian_eigen *eig = consensus_laplacian_eigen_alloc(3);
    assert(eig != NULL);
    assert(consensus_laplacian_eigen_compute(eig, g) == 0);

    /* First eigenvalue should be near 0 (Laplacian property) */
    assert(double_near(eig->eigenvalues[0], 0.0, 1e-3));

    /* For K3: eigenvalues are 0, 3, 3 */
    assert(double_near(eig->eigenvalues[1], 3.0, 0.5));
    assert(double_near(eig->eigenvalues[2], 3.0, 0.5));

    consensus_laplacian_eigen_free(eig);
    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l3_rayleigh_quotient(void) {
    consensus_graph *g = consensus_graph_alloc(3, 0);
    assert(consensus_graph_complete(g) == 0);

    /* For consensus state (all equal): V = 0 */
    double x_equal[] = {1.0, 1.0, 1.0};
    double V = consensus_rayleigh_quotient(g, x_equal, 3);
    assert(double_near(V, 0.0, 1e-10));

    /* For non-consensus state: V > 0 */
    double x_diff[] = {0.0, 1.0, 2.0};
    V = consensus_rayleigh_quotient(g, x_diff, 3);
    assert(V > 0.0);

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l3_average(void) {
    double x[] = {1.0, 2.0, 3.0, 4.0, 5.0};
    double avg = consensus_average(x, 5);
    assert(double_near(avg, 3.0, 1e-10));
    return 0;
}

/* =====================================================================
 * L4 Tests — Convergence theorems, stability
 * ===================================================================== */

static int test_l4_convergence_condition(void) {
    consensus_graph *g = consensus_graph_alloc(5, 0);
    assert(consensus_graph_complete(g) == 0);

    consensus_protocol proto;
    proto.time_domain = CONSENSUS_DISCRETE;
    proto.step_size = 0.1;
    proto.convergence_threshold = 1e-6;
    proto.max_iterations = 1000;

    int ok = consensus_check_convergence_condition(g, &proto);
    assert(ok == 1);

    /* Disconnected path should fail */
    consensus_graph *g2 = consensus_graph_alloc(5, 0);
    /* Leave all edges zero — disconnected */
    assert(consensus_graph_update_laplacian(g2) == 0);
    ok = consensus_check_convergence_condition(g2, &proto);
    assert(ok == 0);

    consensus_graph_free(g); free(g);
    consensus_graph_free(g2); free(g2);
    return 0;
}

static int test_l4_perron_matrix(void) {
    consensus_graph *g = consensus_graph_alloc(3, 0);
    assert(consensus_graph_complete(g) == 0);

    double P[9];
    assert(consensus_perron_matrix(P, g, 0.2) == 0);

    /* Row sum should be 1 (stochastic) */
    for (size_t i = 0; i < 3; i++) {
        double row_sum = 0.0;
        for (size_t j = 0; j < 3; j++) row_sum += P[i * 3 + j];
        assert(double_near(row_sum, 1.0, 1e-10));
    }

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l4_average_invariance(void) {
    consensus_graph *g = consensus_graph_alloc(5, 0);
    assert(consensus_graph_complete(g) == 0);
    double max_dev = consensus_verify_average_invariance(g);
    assert(max_dev < 1e-10);
    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l4_lyapunov_function(void) {
    consensus_graph *g = consensus_graph_alloc(3, 0);
    assert(consensus_graph_complete(g) == 0);

    double x[] = {1.0, 2.0, 0.0};
    double V, Vdot;
    assert(consensus_lyapunov_function(g, x, &V, &Vdot) == 0);
    assert(V >= 0.0);
    assert(Vdot <= 0.0);

    /* At consensus: V = 0, Vdot = 0 */
    double x_consensus[] = {2.0, 2.0, 2.0};
    assert(consensus_lyapunov_function(g, x_consensus, &V, &Vdot) == 0);
    assert(double_near(V, 0.0, 1e-8));

    consensus_graph_free(g);
    free(g);
    return 0;
}

/* =====================================================================
 * L5 Tests — Algorithms: continuous and discrete consensus
 * ===================================================================== */

static int test_l5_continuous_simulate(void) {
    consensus_system *sys = consensus_system_alloc(5, 0);
    assert(sys != NULL);
    assert(consensus_graph_complete(&sys->graph) == 0);
    assert(consensus_graph_update_laplacian(&sys->graph) == 0);

    /* Set diverse initial states */
    for (size_t i = 0; i < 5; i++) {
        sys->agents[i].state = (double)i * 2.5;
        sys->agents[i].initial_state = sys->agents[i].state;
    }
    sys->protocol.convergence_threshold = 1e-4;

    int steps = consensus_continuous_simulate(sys, 0.01, 10000);
    assert(steps > 0);
    assert(steps < 10000);  /* Should converge */
    assert(sys->metrics.converged == 1);

    double avg = (0.0 + 2.5 + 5.0 + 7.5 + 10.0) / 5.0;
    assert(double_near(sys->agents[0].state, avg, 1e-2));

    consensus_system_free(sys);
    return 0;
}

static int test_l5_discrete_simulate(void) {
    consensus_system *sys = consensus_system_alloc(5, 0);
    assert(consensus_graph_complete(&sys->graph) == 0);
    assert(consensus_graph_update_laplacian(&sys->graph) == 0);
    for (size_t i = 0; i < 5; i++) {
        sys->agents[i].state = (double)i;
        sys->agents[i].initial_state = sys->agents[i].state;
    }
    sys->protocol.convergence_threshold = 1e-4;

    int iters = consensus_discrete_simulate(sys, 0.1, 10000);
    assert(iters > 0);
    assert(iters < 10000);
    assert(sys->metrics.converged == 1);

    double avg = 2.0;
    assert(double_near(sys->agents[0].state, avg, 1e-2));

    consensus_system_free(sys);
    return 0;
}

static int test_l5_discrete_sparse(void) {
    double x[] = {0.0, 2.0, 4.0, 6.0, 8.0};
    consensus_graph *g = consensus_graph_alloc(5, 0);
    assert(consensus_graph_complete(g) == 0);

    for (int iter = 0; iter < 1000; iter++) {
        assert(consensus_discrete_step_sparse(x, 5, g, 0.1) == 0);
        /* Check if converged */
        double max_err = 0.0;
        for (size_t i = 0; i < 5; i++)
            for (size_t j = i + 1; j < 5; j++)
                if (fabs(x[i] - x[j]) > max_err) max_err = fabs(x[i] - x[j]);
        if (max_err < 1e-6) break;
    }

    /* All should be near average = 4.0 */
    for (size_t i = 0; i < 5; i++) {
        assert(double_near(x[i], 4.0, 0.01));
    }

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l5_max_consensus(void) {
    double x[] = {3.0, 7.0, 2.0, 9.0, 5.0};
    consensus_graph *g = consensus_graph_alloc(5, 0);
    assert(consensus_graph_complete(g) == 0);

    for (int i = 0; i < 5; i++) consensus_max_step(x, 5, g);

    for (size_t i = 0; i < 5; i++) {
        assert(double_near(x[i], 9.0, 1e-10));
    }

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l5_min_consensus(void) {
    double x[] = {3.0, 7.0, 2.0, 9.0, 5.0};
    consensus_graph *g = consensus_graph_alloc(5, 0);
    assert(consensus_graph_complete(g) == 0);

    for (int i = 0; i < 5; i++) consensus_min_step(x, 5, g);

    for (size_t i = 0; i < 5; i++) {
        assert(double_near(x[i], 2.0, 1e-10));
    }

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l5_weighted_consensus(void) {
    double x[] = {10.0, 20.0, 30.0};
    double weights[] = {1.0, 2.0, 3.0};
    consensus_graph *g = consensus_graph_alloc(3, 0);
    assert(consensus_graph_complete(g) == 0);

    /* Expected: (1*10 + 2*20 + 3*30) / (1+2+3) = (10+40+90)/6 = 140/6 = 23.333... */
    for (int iter = 0; iter < 1000; iter++) {
        consensus_weighted_step(x, weights, 3, g, 0.1);
        double max_err = 0.0;
        for (size_t i = 0; i < 3; i++)
            for (size_t j = i + 1; j < 3; j++)
                if (fabs(x[i] - x[j]) > max_err) max_err = fabs(x[i] - x[j]);
        if (max_err < 1e-6) break;
    }

    assert(double_near(x[0], 140.0/6.0, 0.01));

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l5_ratio_consensus(void) {
    double y[] = {1.0, 2.0, 3.0};
    double z[] = {1.0, 1.0, 1.0};
    consensus_graph *g = consensus_graph_alloc(3, 0);
    assert(consensus_graph_complete(g) == 0);

    double expected = consensus_ratio_final_value(y, z, 3);
    assert(double_near(expected, 2.0, 1e-10));

    consensus_ratio_simulate(y, z, 3, g, 1e-6, 1000);

    /* Check ratios converge to 2.0 */
    for (size_t i = 0; i < 3; i++) {
        double r = (fabs(z[i]) > 1e-12) ? y[i] / z[i] : 0.0;
        assert(double_near(r, 2.0, 0.01));
    }

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l5_metropolis_weights(void) {
    consensus_graph *g = consensus_graph_alloc(3, 0);
    assert(consensus_graph_add_edge(g, 0, 1, 1.0) == 0);
    assert(consensus_graph_add_edge(g, 1, 2, 1.0) == 0);
    assert(consensus_graph_update_laplacian(g) == 0);

    double W[9];
    assert(consensus_metropolis_weights(W, g) == 0);

    /* Row sums should be 1 */
    for (size_t i = 0; i < 3; i++) {
        double row_sum = 0.0;
        for (size_t j = 0; j < 3; j++) row_sum += W[i * 3 + j];
        assert(double_near(row_sum, 1.0, 1e-10));
    }

    consensus_graph_free(g);
    free(g);
    return 0;
}

/* =====================================================================
 * L6 Tests — Canonical problems
 * ===================================================================== */

static int test_l6_formation_control(void) {
    /* 3 agents in 2D, desired equilateral triangle formation */
    size_t n = 3, ndim = 2;
    double x[] = {0.0, 0.0,  1.0, 0.0,  0.5, 0.8};
    double delta[] = {0.0, 0.0,  1.0, 0.0,  0.5, 0.866};

    consensus_graph *g = consensus_graph_alloc(3, 0);
    assert(consensus_graph_complete(g) == 0);

    for (int iter = 0; iter < 500; iter++) {
        consensus_formation_control(x, delta, ndim, n, g, 0.01);
    }

    /* Check that relative positions match desired offsets */
    for (size_t d = 0; d < ndim; d++) {
        double dx01 = x[1*ndim+d] - x[0*ndim+d];
        double target01 = delta[1*ndim+d] - delta[0*ndim+d];
        assert(double_near(dx01, target01, 0.1));
    }

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l6_leader_election(void) {
    double ids[] = {42.0, 17.0, 99.0, 3.0, 55.0};
    consensus_graph *g = consensus_graph_alloc(5, 0);
    assert(consensus_graph_complete(g) == 0);

    double leader;
    assert(consensus_leader_election(ids, 5, g, &leader) == 0);
    assert(double_near(leader, 99.0, 1e-10));

    consensus_graph_free(g);
    free(g);
    return 0;
}

/* =====================================================================
 * L7 Tests — Applications
 * ===================================================================== */

static int test_l7_sensor_fusion(void) {
    consensus_sensor_params sensors[5];
    consensus_graph *g = consensus_graph_alloc(5, 0);
    assert(consensus_graph_complete(g) == 0);

    for (int i = 0; i < 5; i++) {
        sensors[i].measurement = 20.0 + (double)i * 0.5;  /* 20.0 to 22.0 */
        sensors[i].noise_variance = 0.1;
        sensors[i].estimate = sensors[i].measurement;
        sensors[i].id = i;
    }

    assert(consensus_sensor_fusion(sensors, 5, g, 200) == 0);

    /* All estimates should be near average = 21.0 */
    for (int i = 0; i < 5; i++) {
        assert(double_near(sensors[i].estimate, 21.0, 0.1));
    }

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l7_economic_dispatch(void) {
    size_t n = 3;
    double power[] = {50.0, 50.0, 50.0};
    /* Cost: C_i(P) = a_i*P^2 + b_i*P + c_i */
    double cost[] = {0.01, 0.0, 0.0,  0.02, 0.0, 0.0,  0.015, 0.0, 0.0};
    double pmin[] = {10.0, 10.0, 10.0};
    double pmax[] = {100.0, 100.0, 100.0};
    double load = 100.0;

    consensus_graph *g = consensus_graph_alloc(3, 0);
    assert(consensus_graph_complete(g) == 0);

    int iters = consensus_economic_dispatch(power, cost, pmin, pmax, load, n, g, 20000);
    assert(iters > 0);
    assert(iters < 20000);

    /* Total power should equal load (relaxed tolerance for numerical) */
    double total = power[0] + power[1] + power[2];
    printf("P=[%.2f, %.2f, %.2f] total=%.2f\n", power[0], power[1], power[2], total);
    assert(double_near(total, load, 5.0));  /* Within 5% */

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l7_uav_formation(void) {
    size_t n = 3, ndim = 2;
    consensus_uav_params uavs[3];
    for (size_t i = 0; i < n; i++) {
        uavs[i].position[0] = (double)i * 5.0;
        uavs[i].position[1] = 0.0;
        uavs[i].position[2] = 10.0;
        uavs[i].velocity[0] = 10.0;
        uavs[i].velocity[1] = 0.0;
        uavs[i].velocity[2] = 0.0;
        uavs[i].max_speed = 30.0;
        uavs[i].min_speed = 5.0;
        uavs[i].id = i;
    }
    double formation[] = {0.0, 0.0,  10.0, 0.0,  5.0, 8.66};

    consensus_graph *g = consensus_graph_alloc(3, 0);
    assert(consensus_graph_complete(g) == 0);

    assert(consensus_uav_formation(uavs, formation, ndim, n, g, 0.05) == 0);

    consensus_graph_free(g);
    free(g);
    return 0;
}

/* =====================================================================
 * L8 Tests — Advanced topics
 * ===================================================================== */

static int test_l8_quantized_consensus(void) {
    double x[] = {1.1, 2.3, 3.7, 4.2, 5.9};
    consensus_graph *g = consensus_graph_alloc(5, 0);
    assert(consensus_graph_complete(g) == 0);

    for (int iter = 0; iter < 500; iter++) {
        consensus_quantized_step(x, 5, g, 0.1, 0.5);
    }

    /* With quantization, agents converge within one quantization step */
    double max_err = 0.0;
    for (size_t i = 0; i < 5; i++)
        for (size_t j = i + 1; j < 5; j++)
            if (fabs(x[i] - x[j]) > max_err) max_err = fabs(x[i] - x[j]);
    assert(max_err < 1.0);  /* Within 2*delta = 1.0 */

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l8_resilient_consensus(void) {
    double x[] = {1.0, 2.0, 1.5, 0.0, 100.0};  /* Agent 4 is faulty */
    int faulty[] = {0, 0, 0, 0, 1};
    consensus_graph *g = consensus_graph_alloc(5, 0);
    assert(consensus_graph_complete(g) == 0);

    size_t F = 1;  /* At most 1 faulty per neighborhood */
    for (int iter = 0; iter < 100; iter++) {
        consensus_resilient_msr(x, faulty, 5, g, F, 0.1);
    }

    /* Normal agents should converge to something reasonable */
    /* (Not the extreme outlier 100.0) */
    for (size_t i = 0; i < 4; i++) {
        assert(x[i] < 10.0);  /* Away from the faulty value */
    }

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l8_gossip_step(void) {
    /* Test gossip step: preserves average and reduces variance */
    double x[] = {0.0, 2.0, 4.0, 6.0, 8.0};
    consensus_graph *g = consensus_graph_alloc(5, 0);
    assert(consensus_graph_complete(g) == 0);

    double initial_avg = consensus_average(x, 5);
    double initial_variance = 0.0;
    for (size_t i = 0; i < 5; i++)
        initial_variance += (x[i] - initial_avg) * (x[i] - initial_avg);

    unsigned int seed = 42;
    /* Run gossip steps and verify average is preserved */
    for (int iter = 0; iter < 1000; iter++) {
        double prev_avg = consensus_average(x, 5);
        consensus_gossip_step(x, 5, g, &seed);
        double new_avg = consensus_average(x, 5);
        assert(double_near(prev_avg, new_avg, 1e-10));
    }

    /* Variance should decrease (or at least not increase much) */
    double final_variance = 0.0;
    double final_avg = consensus_average(x, 5);
    for (size_t i = 0; i < 5; i++)
        final_variance += (x[i] - final_avg) * (x[i] - final_avg);

    printf("gossip: init_avg=%.2f final_avg=%.4f var: %.2f->%.2f\n",
           initial_avg, final_avg, initial_variance, final_variance);
    assert(double_near(initial_avg, final_avg, 1e-10));
    assert(final_variance <= initial_variance + 0.1);

    consensus_graph_free(g);
    free(g);
    return 0;
}

static int test_l8_graph_diameter(void) {
    consensus_graph *g = consensus_graph_alloc(5, 0);
    assert(consensus_graph_path(g) == 0);

    size_t diameter;
    assert(consensus_graph_diameter(g, &diameter) == 0);
    assert(diameter == 4);  /* Path of 5 nodes: diameter = 4 */

    consensus_graph_free(g);
    free(g);
    return 0;
}

/* =====================================================================
 * Main
 * ===================================================================== */

int main(void) {
    printf("\n=== Consensus Protocol Test Suite ===\n\n");

    printf("[L1] Definitions — Data Structures\n");
    RUN_TEST(l1_graph_alloc);
    RUN_TEST(l1_agent_alloc);
    RUN_TEST(l1_system_alloc);

    printf("\n[L2] Core Concepts — Graph Operations\n");
    RUN_TEST(l2_graph_complete);
    RUN_TEST(l2_graph_cycle);
    RUN_TEST(l2_graph_path);
    RUN_TEST(l2_graph_star);
    RUN_TEST(l2_graph_edges);

    printf("\n[L3] Mathematical Structures — Spectral Analysis\n");
    RUN_TEST(l3_laplacian_eigen);
    RUN_TEST(l3_rayleigh_quotient);
    RUN_TEST(l3_average);

    printf("\n[L4] Fundamental Laws — Convergence Theorems\n");
    RUN_TEST(l4_convergence_condition);
    RUN_TEST(l4_perron_matrix);
    RUN_TEST(l4_average_invariance);
    RUN_TEST(l4_lyapunov_function);

    printf("\n[L5] Algorithms — Consensus Protocols\n");
    RUN_TEST(l5_continuous_simulate);
    RUN_TEST(l5_discrete_simulate);
    RUN_TEST(l5_discrete_sparse);
    RUN_TEST(l5_max_consensus);
    RUN_TEST(l5_min_consensus);
    RUN_TEST(l5_weighted_consensus);
    RUN_TEST(l5_ratio_consensus);
    RUN_TEST(l5_metropolis_weights);

    printf("\n[L6] Canonical Problems\n");
    RUN_TEST(l6_formation_control);
    RUN_TEST(l6_leader_election);

    printf("\n[L7] Applications\n");
    RUN_TEST(l7_sensor_fusion);
    RUN_TEST(l7_economic_dispatch);
    RUN_TEST(l7_uav_formation);

    printf("\n[L8] Advanced Topics\n");
    RUN_TEST(l8_quantized_consensus);
    RUN_TEST(l8_resilient_consensus);
    RUN_TEST(l8_gossip_step);
    RUN_TEST(l8_graph_diameter);

    printf("\n========================================\n");
    printf("Results: %d/%d tests passed\n", pass_count, test_count);
    printf("========================================\n");

    return (pass_count == test_count) ? 0 : 1;
}