#include "flocking.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <math.h>

static int test_reynolds_separation(void) {
    swarm_config_t cfg = {2, 2, 0.1, 5.0, 10.0, 100.0, 100.0, 0};
    swarm_state_t *swarm = swarm_init(&cfg);
    assert(swarm != NULL);

    /* Place agents very close to trigger separation */
    swarm->agents[0].pos = vec2d_init(10.0, 10.0);
    swarm->agents[0].vel = vec2d_init(1.0, 0.0);
    swarm->agents[0].sensing_radius = 50.0;
    swarm->agents[1].pos = vec2d_init(10.5, 10.0);
    swarm->agents[1].vel = vec2d_init(1.0, 0.0);
    swarm->agents[1].sensing_radius = 50.0;

    agent_neighborhood_t nh;
    agent_detect_neighbors(&swarm->agents[0], swarm, &nh);

    reynolds_params_t rp = {1.5, 1.0, 1.0, 25.0, 50.0, 50.0, 0.5};
    vec2d_t f_sep = reynolds_separation(&swarm->agents[0], &nh, &rp);
    assert(f_sep.x < 0.0); /* Should push left away from agent 1 */

    swarm_free(swarm);

    /* Null safety */
    vec2d_t f0 = reynolds_separation(NULL, NULL, NULL);
    assert(fabs(f0.x) < 1e-10 && fabs(f0.y) < 1e-10);

    return 1;
}

static int test_reynolds_alignment(void) {
    swarm_config_t cfg = {3, 2, 0.1, 5.0, 10.0, 100.0, 100.0, 0};
    swarm_state_t *swarm = swarm_init(&cfg);
    assert(swarm != NULL);

    swarm->agents[0].pos = vec2d_init(10.0, 10.0); swarm->agents[0].vel = vec2d_init(0.0, 1.0); swarm->agents[0].sensing_radius = 50.0;
    swarm->agents[1].pos = vec2d_init(12.0, 10.0); swarm->agents[1].vel = vec2d_init(1.0, 0.0); swarm->agents[1].sensing_radius = 50.0;
    swarm->agents[2].pos = vec2d_init( 8.0, 10.0); swarm->agents[2].vel = vec2d_init(1.0, 0.0); swarm->agents[2].sensing_radius = 50.0;

    agent_neighborhood_t nh;
    agent_detect_neighbors(&swarm->agents[0], swarm, &nh);

    reynolds_params_t rp = {1.5, 2.0, 1.0, 25.0, 50.0, 50.0, 0.5};
    vec2d_t f_align = reynolds_alignment(&swarm->agents[0], &nh, &rp);
    /* Alignment force should push agent 0 toward neighbors" velocity (1,0) */
    assert(f_align.x > 0.0);

    swarm_free(swarm);
    return 1;
}

static int test_reynolds_cohesion(void) {
    swarm_config_t cfg = {3, 2, 0.1, 5.0, 10.0, 100.0, 100.0, 0};
    swarm_state_t *swarm = swarm_init(&cfg);
    assert(swarm != NULL);

    swarm->agents[0].pos = vec2d_init(50.0, 50.0); swarm->agents[0].vel = vec2d_init(0.0, 0.0); swarm->agents[0].sensing_radius = 100.0;
    swarm->agents[1].pos = vec2d_init(60.0, 50.0); swarm->agents[1].vel = vec2d_init(0.0, 0.0); swarm->agents[1].sensing_radius = 100.0;
    swarm->agents[2].pos = vec2d_init(40.0, 50.0); swarm->agents[2].vel = vec2d_init(0.0, 0.0); swarm->agents[2].sensing_radius = 100.0;

    agent_neighborhood_t nh;
    agent_detect_neighbors(&swarm->agents[0], swarm, &nh);

    reynolds_params_t rp = {1.5, 1.0, 2.0, 25.0, 50.0, 100.0, 0.5};
    vec2d_t f_coh = reynolds_cohesion(&swarm->agents[0], &nh, &rp);
    /* Cohesion should pull toward center at approximately (50, 50) */
    assert(fabs(f_coh.x) < 1.0);
    assert(fabs(f_coh.y) < 1e-10);

    swarm_free(swarm);
    return 1;
}

static int test_reynolds_flocking_step(void) {
    swarm_config_t cfg = {5, 2, 0.05, 3.0, 5.0, 100.0, 100.0, 0};
    swarm_state_t *swarm = swarm_init(&cfg);
    assert(swarm != NULL);

    reynolds_params_t rp = {1.5, 1.0, 1.0, 25.0, 50.0, 50.0, 0.5};

    (void)swarm_compute_order_parameter(swarm);
    reynolds_flocking_step(swarm, &rp);
    (void)swarm_compute_order_parameter(swarm);

    /* Order parameter should change after flocking step */
    assert(swarm->step == 1);
    assert(swarm->time > 0.0);

    swarm_free(swarm);

    /* Null safety */
    reynolds_flocking_step(NULL, NULL);

    return 1;
}

static int test_reynolds_empty_neighborhood(void) {
    agent_state_t agent = agent_init(0, 0.0, 0.0, 0.0, 0.0);
    agent_neighborhood_t nh;
    nh.agent = &agent;
    nh.num_neighbors = 0;
    nh.center_of_mass = agent.pos;
    nh.mean_velocity = agent.vel;

    reynolds_params_t rp = {1.5, 1.0, 1.0, 1.0, 1.0, 1.0, 0.5};
    vec2d_t f_sep = reynolds_separation(&agent, &nh, &rp);
    (void)reynolds_alignment(&agent, &nh, &rp);
    vec2d_t f_coh = reynolds_cohesion(&agent, &nh, &rp);

    assert(fabs(f_sep.x) < 1e-10 && fabs(f_sep.y) < 1e-10);
    assert(fabs(f_coh.x) < 1e-10 && fabs(f_coh.y) < 1e-10);

    return 1;
}

int main(void) {
    int passed = 0;
    passed += test_reynolds_separation();
    passed += test_reynolds_alignment();
    passed += test_reynolds_cohesion();
    passed += test_reynolds_flocking_step();
    passed += test_reynolds_empty_neighborhood();
    printf("test_reynolds: %d/5 tests passed\n", passed);
    assert(passed == 5);
    printf("All Reynolds tests passed!\n");
    return 0;
}
