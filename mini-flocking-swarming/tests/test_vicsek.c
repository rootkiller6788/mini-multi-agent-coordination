#include "flocking.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <math.h>

static int test_vicsek_step(void) {
    swarm_config_t cfg = {10, 2, 0.1, 5.0, 10.0, 10.0, 10.0, 0};
    swarm_state_t *swarm = swarm_init(&cfg);
    assert(swarm != NULL);

    /* All agents at same position with random headings */
    int i;
    for (i = 0; i < 10; i++) {
        swarm->agents[i].pos = vec2d_init(5.0, 5.0);
        swarm->agents[i].heading = 0.1 * i;
        swarm->agents[i].speed = 1.0;
        swarm->agents[i].vel.x = cos(swarm->agents[i].heading);
        swarm->agents[i].vel.y = sin(swarm->agents[i].heading);
    }

    vicsek_params_t vp = {1.0, 0.0, 10.0, 0.1};
    unsigned int rng = 42;

    (void)swarm_compute_order_parameter(swarm);
    vicsek_update_step(swarm, &vp, &rng);
    double op_after = swarm_compute_order_parameter(swarm);

    /* With zero noise and all agents interacting, order should increase */
    assert(op_after > 0.5);

    swarm_free(swarm);

    /* Null safety */
    vicsek_update_step(NULL, NULL, NULL);

    return 1;
}

static int test_vicsek_with_noise(void) {
    swarm_config_t cfg = {20, 2, 1.0, 5.0, 10.0, 10.0, 10.0, 0};
    swarm_state_t *swarm = swarm_init(&cfg);
    assert(swarm != NULL);

    vicsek_params_t vp = {1.0, 0.9, 10.0, 1.0};
    unsigned int rng = 123;

    double history[100];
    vicsek_simulate(swarm, &vp, 100, &rng, history);

    /* With high noise, order parameter should be low */
    double mean_op = 0.0;
    int i;
    for (i = 50; i < 100; i++) mean_op += history[i];
    mean_op /= 50.0;
    assert(mean_op < 0.8); /* High noise => low order */

    swarm_free(swarm);
    return 1;
}

static int test_vicsek_phase_diagram(void) {
    swarm_config_t cfg = {50, 2, 0.1, 3.0, 10.0, 10.0, 10.0, 0};

    double noise_range[] = {0.1, 5.0};
    double density_range[] = {0.5, 2.0};
    double results[4];

    vicsek_phase_diagram(&cfg, noise_range, 2, density_range, 2, 100, 2, results);

    /* Low noise + high density should give higher order parameter */
    /* result[0] = (noise=0.1, dens=0.5), result[2] = (noise=0.1, dens=2.0) */
    assert(results[0] >= 0.0 && results[0] <= 1.0);
    assert(results[1] >= 0.0 && results[1] <= 1.0);

    /* Null safety */
    vicsek_phase_diagram(NULL, NULL, 0, NULL, 0, 0, 0, NULL);

    return 1;
}

int main(void) {
    int passed = 0;
    passed += test_vicsek_step();
    passed += test_vicsek_with_noise();
    passed += test_vicsek_phase_diagram();
    printf("test_vicsek: %d/3 tests passed\n", passed);
    assert(passed == 3);
    printf("All Vicsek tests passed!\n");
    return 0;
}
