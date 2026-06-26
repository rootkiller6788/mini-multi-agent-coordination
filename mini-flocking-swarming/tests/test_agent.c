/**
 * mini-flocking-swarming: Agent Tests (L1 Definitions)
 *
 * Tests for agent initialization, kinematics, neighbor detection,
 * swarm management, and order parameter computation.
 */
#include "agent.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int test_vec2d_operations(void) {
    vec2d_t a = vec2d_init(3.0, 4.0);
    vec2d_t b = vec2d_init(1.0, 2.0);
    vec2d_t s = vec2d_add(a, b);
    assert(fabs(s.x - 4.0) < 1e-10);
    assert(fabs(s.y - 6.0) < 1e-10);

    vec2d_t d = vec2d_sub(a, b);
    assert(fabs(d.x - 2.0) < 1e-10);
    assert(fabs(d.y - 2.0) < 1e-10);

    double n = vec2d_norm(a);
    assert(fabs(n - 5.0) < 1e-10);

    double nsq = vec2d_norm_sq(a);
    assert(fabs(nsq - 25.0) < 1e-10);

    vec2d_t u = vec2d_normalize(a);
    double un = vec2d_norm(u);
    assert(fabs(un - 1.0) < 1e-10);

    double dot = vec2d_dot(a, b);
    assert(fabs(dot - (3.0*1.0 + 4.0*2.0)) < 1e-10);

    double dist = vec2d_distance(a, b);
    assert(fabs(dist - sqrt(8.0)) < 1e-10);

    vec2d_t clamped = vec2d_clamp_norm(vec2d_init(10.0, 0.0), 5.0);
    assert(fabs(vec2d_norm(clamped) - 5.0) < 1e-10);

    vec2d_t zero = vec2d_init(0.0, 0.0);
    vec2d_t nz = vec2d_normalize(zero);
    assert(fabs(nz.x) < 1e-10 && fabs(nz.y) < 1e-10);

    return 1;
}

static int test_agent_init(void) {
    agent_state_t a = agent_init(0, 1.0, 2.0, 0.5, 0.0);
    assert(a.id == 0);
    assert(fabs(a.pos.x - 1.0) < 1e-10);
    assert(fabs(a.pos.y - 2.0) < 1e-10);
    assert(fabs(a.vel.x - 0.5) < 1e-10);
    assert(fabs(a.vel.y) < 1e-10);
    assert(fabs(a.mass - 1.0) < 1e-10);
    assert(a.radius > 0.0);
    assert(a.sensing_radius > 0.0);
    return 1;
}

static int test_agent_update_single_integrator(void) {
    agent_state_t a = agent_init(0, 0.0, 0.0, 0.0, 0.0);
    vec2d_t ctrl = vec2d_init(1.0, 0.0);
    agent_update_single_integrator(&a, ctrl, 1.0);
    assert(fabs(a.pos.x - 1.0) < 1e-10);
    assert(fabs(a.pos.y) < 1e-10);
    assert(fabs(a.vel.x - 1.0) < 1e-10);

    /* Null pointer safety */
    agent_update_single_integrator(NULL, ctrl, 1.0);

    /* Zero dt safety */
    agent_update_single_integrator(&a, ctrl, 0.0);

    return 1;
}

static int test_agent_update_double_integrator(void) {
    agent_state_t a = agent_init(0, 0.0, 0.0, 0.0, 0.0);
    vec2d_t accel = vec2d_init(2.0, 0.0);
    agent_update_double_integrator(&a, accel, 1.0);
    assert(fabs(a.vel.x - 2.0) < 1e-10);
    assert(fabs(a.pos.x - 2.0) < 1e-10);
    return 1;
}

static int test_agent_update_unicycle(void) {
    agent_state_t a = agent_init(0, 0.0, 0.0, 0.0, 0.0);
    a.heading = 0.0;
    agent_update_unicycle(&a, 1.0, 0.0, 1.0);
    assert(fabs(a.pos.x - 1.0) < 1e-10);
    assert(fabs(a.pos.y) < 1e-10);

    /* Test heading update */
    agent_update_unicycle(&a, 0.0, M_PI/2.0, 1.0);
    assert(fabs(a.heading - M_PI/2.0) < 1e-6);

    return 1;
}

static int test_swarm_init_and_stats(void) {
    swarm_config_t cfg;
    cfg.num_agents = 10;
    cfg.dimension = 2;
    cfg.time_step = 0.1;
    cfg.max_speed = 5.0;
    cfg.max_acceleration = 10.0;
    cfg.boundary_width = 100.0;
    cfg.boundary_height = 100.0;
    cfg.boundary_condition = 0;

    swarm_state_t *swarm = swarm_init(&cfg);
    assert(swarm != NULL);
    assert(swarm->agents != NULL);
    assert(swarm->config.num_agents == 10);
    assert(swarm->step == 0);
    assert(fabs(swarm->time) < 1e-10);

    double op = swarm_compute_order_parameter(swarm);
    assert(op >= 0.0 && op <= 1.0);

    vec2d_t cent = swarm_compute_centroid(swarm);
    assert(cent.x >= 0.0 && cent.x <= 100.0);
    assert(cent.y >= 0.0 && cent.y <= 100.0);

    swarm_apply_boundary(swarm);
    /* All positions should still be within bounds */
    int i;
    for (i = 0; i < cfg.num_agents; i++) {
        assert(swarm->agents[i].pos.x >= 0.0 && swarm->agents[i].pos.x <= 100.0);
        assert(swarm->agents[i].pos.y >= 0.0 && swarm->agents[i].pos.y <= 100.0);
    }

    swarm_free(swarm);

    /* Null safety */
    swarm_free(NULL);
    swarm_state_t *ns = swarm_init(NULL);
    assert(ns == NULL);

    return 1;
}

static int test_agent_detect_neighbors(void) {
    swarm_config_t cfg;
    cfg.num_agents = 5;
    cfg.dimension = 2;
    cfg.time_step = 0.1;
    cfg.max_speed = 5.0;
    cfg.max_acceleration = 10.0;
    cfg.boundary_width = 100.0;
    cfg.boundary_height = 100.0;
    cfg.boundary_condition = 0;

    swarm_state_t *swarm = swarm_init(&cfg);
    assert(swarm != NULL);

    /* Position one agent to have known neighbors */
    swarm->agents[0].pos = vec2d_init(50.0, 50.0);
    swarm->agents[0].sensing_radius = 10.0;
    swarm->agents[1].pos = vec2d_init(55.0, 50.0);
    swarm->agents[2].pos = vec2d_init(45.0, 50.0);
    swarm->agents[3].pos = vec2d_init(80.0, 80.0);
    swarm->agents[4].pos = vec2d_init(50.0, 55.0);

    agent_neighborhood_t nh;
    agent_detect_neighbors(&swarm->agents[0], swarm, &nh);

    /* Agents 1, 2, 4 should be within 10.0 of agent 0 */
    /* Agent 3 at (80,80) should NOT be within 10.0 of (50,50) */
    assert(nh.num_neighbors >= 3);

    /* Test kNN */
    agent_detect_knn(&swarm->agents[0], swarm, 3, &nh);
    assert(nh.num_neighbors == 3);

    swarm_free(swarm);

    /* Null safety */
    agent_detect_neighbors(NULL, NULL, NULL);
    agent_detect_knn(NULL, NULL, 0, NULL);

    return 1;
}

static int test_order_parameter_extremes(void) {
    swarm_config_t cfg;
    cfg.num_agents = 4;
    cfg.dimension = 2;
    cfg.time_step = 0.1;
    cfg.max_speed = 5.0;
    cfg.max_acceleration = 10.0;
    cfg.boundary_width = 100.0;
    cfg.boundary_height = 100.0;
    cfg.boundary_condition = 0;

    swarm_state_t *swarm = swarm_init(&cfg);
    assert(swarm != NULL);

    /* Test perfect alignment: all velocities (1,0) */
    int i;
    for (i = 0; i < 4; i++) {
        swarm->agents[i].vel = vec2d_init(1.0, 0.0);
    }
    double op = swarm_compute_order_parameter(swarm);
    assert(fabs(op - 1.0) < 1e-10);

    /* Test anti-alignment: alternating directions */
    swarm->agents[0].vel = vec2d_init(1.0, 0.0);
    swarm->agents[1].vel = vec2d_init(-1.0, 0.0);
    swarm->agents[2].vel = vec2d_init(1.0, 0.0);
    swarm->agents[3].vel = vec2d_init(-1.0, 0.0);
    op = swarm_compute_order_parameter(swarm);
    assert(fabs(op) < 1e-10);

    swarm_free(swarm);
    return 1;
}

int main(void) {
    int passed = 0;
    passed += test_vec2d_operations();
    passed += test_agent_init();
    passed += test_agent_update_single_integrator();
    passed += test_agent_update_double_integrator();
    passed += test_agent_update_unicycle();
    passed += test_swarm_init_and_stats();
    passed += test_agent_detect_neighbors();
    passed += test_order_parameter_extremes();
    printf("test_agent: %d/8 tests passed\n", passed);
    assert(passed == 8);
    printf("All agent tests passed!\n");
    return 0;
}
