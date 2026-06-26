#include "potential.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <math.h>

static int test_lennard_jones_minimum(void) {
    collective_potential_t cp = {0, 2.0, 1.0, 10.0, 0};

    double v_min = potential_lennard_jones(2.0, &cp);
    double v_near = potential_lennard_jones(1.99, &cp);
    double v_far = potential_lennard_jones(2.01, &cp);

    /* Minimum should be at r = d_eq */
    assert(v_min < v_near);
    assert(v_min < v_far);
    assert(fabs(v_min - (-1.0)) < 0.01);

    /* Short range: strongly repulsive */
    double v_close = potential_lennard_jones(0.5, &cp);
    assert(v_close > 0.0);

    /* Long range: asymptotically zero */
    double v_long = potential_lennard_jones(100.0, &cp);
    assert(fabs(v_long) < 1e-4);

    /* Division by zero safety */
    double v_zero = potential_lennard_jones(0.0, &cp);
    assert(v_zero > 1000.0);

    return 1;
}

static int test_potential_morse(void) {
    collective_potential_t cp = {1, 2.0, 1.0, 10.0, 0};

    double v_eq = potential_morse(2.0, &cp);
    assert(fabs(v_eq - (-1.0)) < 0.01);

    double v_near = potential_morse(1.0, &cp);
    assert(v_near > v_eq); /* Repulsive at short range */

    double v_far = potential_morse(4.0, &cp);
    assert(v_far > v_eq && v_far < 0.0); /* Attractive at long range */

    return 1;
}

static int test_potential_polynomial(void) {
    collective_potential_t cp = {2, 2.0, 1.0, 5.0, 0};

    double v_in = potential_polynomial(3.0, &cp);
    assert(v_in >= 0.0);

    double v_out = potential_polynomial(10.0, &cp);
    assert(fabs(v_out) < 1e-10);

    double v_zero = potential_polynomial(5.0, &cp);
    assert(fabs(v_zero) < 1e-10);

    return 1;
}

static int test_collective_energy(void) {
    swarm_config_t cfg = {3, 2, 0.1, 5.0, 10.0, 100.0, 100.0, 0};
    swarm_state_t *swarm = swarm_init(&cfg);
    assert(swarm != NULL);

    swarm->agents[0].pos = vec2d_init(0.0, 0.0);
    swarm->agents[1].pos = vec2d_init(2.0, 0.0);
    swarm->agents[2].pos = vec2d_init(0.0, 2.0);

    collective_potential_t cp = {0, 2.0, 1.0, 10.0, 0};
    double energy = potential_collective_energy(swarm, &cp);
    assert(energy < 0.0); /* Negative at equilibrium spacing */

    swarm_free(swarm);

    /* Null safety */
    double e0 = potential_collective_energy(NULL, NULL);
    assert(fabs(e0) < 1e-10);

    return 1;
}

static int test_potential_force(void) {
    swarm_config_t cfg = {3, 2, 0.1, 5.0, 10.0, 100.0, 100.0, 0};
    swarm_state_t *swarm = swarm_init(&cfg);
    assert(swarm != NULL);

    /* Place agent 0 at origin, agent 1 at (1.0, 0) = closer than d_eq=2.0 */
    swarm->agents[0].pos = vec2d_init(0.0, 0.0);
    swarm->agents[1].pos = vec2d_init(1.0, 0.0);
    swarm->agents[2].pos = vec2d_init(10.0, 10.0);

    collective_potential_t cp = {0, 2.0, 1.0, 10.0, 0};
    vec2d_t f = potential_force_on_agent(0, swarm, &cp);

    /* Force should push away from agent 1 (repulsive at r < d_eq) */
    assert(f.x < 0.0);

    /* Null safety */
    vec2d_t f0 = potential_force_on_agent(-1, NULL, NULL);
    assert(fabs(f0.x) < 1e-10 && fabs(f0.y) < 1e-10);

    swarm_free(swarm);
    return 1;
}

static int test_obstacle_force(void) {
    agent_state_t a = agent_init(0, 2.0, 0.0, 1.0, 0.0);
    obstacle_t obs[1] = {{0.0, 0.0, 1.0, 5.0}};
    obstacle_field_t of = {obs, 1};

    vec2d_t f = potential_obstacle_force(&a, &of);
    /* Agent at (2,0) moving right, obstacle at (0,0): should repel */
    assert(f.x > 0.0 && f.y < 1e-10);

    /* Far from obstacle: force should be zero */
    agent_state_t a2 = agent_init(1, 100.0, 0.0, 0.0, 0.0);
    vec2d_t f2 = potential_obstacle_force(&a2, &of);
    assert(fabs(f2.x) < 1e-10 && fabs(f2.y) < 1e-10);

    /* Null safety */
    vec2d_t f0 = potential_obstacle_force(NULL, NULL);
    assert(fabs(f0.x) < 1e-10 && fabs(f0.y) < 1e-10);

    return 1;
}

int main(void) {
    int passed = 0;
    passed += test_lennard_jones_minimum();
    passed += test_potential_morse();
    passed += test_potential_polynomial();
    passed += test_collective_energy();
    passed += test_potential_force();
    passed += test_obstacle_force();
    printf("test_potential: %d/6 tests passed\n", passed);
    assert(passed == 6);
    printf("All potential tests passed!\n");
    return 0;
}
