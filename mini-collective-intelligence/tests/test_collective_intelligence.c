#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include "collective_intelligence.h"
#include "swarm_optimization.h"
#include "ant_colony.h"
#include "consensus.h"
#include "emergence.h"

static int tests_run = 0, tests_passed = 0;
#define T(n) do { tests_run++; printf("  %s... ", n); } while(0)
#define P() do { tests_passed++; printf("OK\n"); } while(0)
#define F(m) do { printf("FAIL: %s\n", m); return; } while(0)
#define CHK_EQ(a,b) if((a)!=(b)) F("eq")
#define CHK_NEAR(a,b,tol) if(fabs((a)-(b))>(tol)) { printf("FAIL: %.6f!=%.6f\n",(double)(a),(double)(b)); return; }
#define CHK(cond) if(!(cond)) F("assert")

static void t_agent_create(void) {
    T("agent_create");
    CIAgent* a = ci_agent_create(0, 5);
    CHK(a != NULL);
    CHK_EQ(a->dimension, 5);
    CHK_NEAR(a->fitness, 1e308, 1.0);
    ci_agent_free(a);
    P();
}

static void t_agent_eval(void) {
    T("agent_evaluate");
    CIAgent* a = ci_agent_create(2, 2);
    a->position[0] = 3.0; a->position[1] = 4.0;
    ci_agent_evaluate(a, ci_benchmark_sphere);
    CHK_NEAR(a->fitness, 25.0, 1e-10);
    ci_agent_free(a);
    P();
}

static void t_swarm_create(void) {
    T("swarm_create");
    CISwarm* s = ci_swarm_create(20, 3, "test");
    CHK(s != NULL);
    CHK_EQ(s->population_size, 20);
    CHK_NEAR(s->global_best_fitness, 1e308, 1.0);
    ci_swarm_free(s);
    P();
}

static void t_bench_sphere(void) {
    T("bench_sphere");
    double z[] = {0,0,0};
    CHK_NEAR(ci_benchmark_sphere(z,3), 0.0, 1e-10);
    double x[] = {1,2,3};
    CHK_NEAR(ci_benchmark_sphere(x,3), 14.0, 1e-10);
    P();
}

static void t_bench_rastrigin(void) {
    T("bench_rastrigin");
    double z[] = {0,0};
    CHK_NEAR(ci_benchmark_rastrigin(z,2), 0.0, 1e-8);
    P();
}

static void t_bench_rosenbrock(void) {
    T("bench_rosenbrock");
    double x[] = {1,1};
    CHK_NEAR(ci_benchmark_rosenbrock(x,2), 0.0, 1e-8);
    P();
}

static void t_bench_ackley(void) {
    T("bench_ackley");
    double z[] = {0,0};
    CHK_NEAR(ci_benchmark_ackley(z,2), 0.0, 1e-6);
    P();
}

static void t_wisdom_crowds(void) {
    T("wisdom_crowds");
    double e[] = {48,52,47,53,50,49,51,50};
    CIWisdomOfCrowds* w = ci_wisdom_create(e, 8);
    ci_wisdom_set_truth(w, 50.0);
    ci_wisdom_compute(w);
    CHK_NEAR(w->crowd_average, 50.0, 1.0);
    ci_wisdom_free(w);
    P();
}

static void t_graph_full(void) {
    T("graph_full");
    CIGraph* g = ci_graph_create(5, CI_TOPOLOGY_FULL);
    CHK(ci_graph_is_connected(g));
    int dist[6];
    ci_graph_degree_distribution(g, dist, 5);
    CHK_EQ(dist[4], 5);
    ci_graph_free(g);
    P();
}

static void t_graph_ring(void) {
    T("graph_ring");
    CIGraph* g = ci_graph_create(6, CI_TOPOLOGY_RING);
    CHK(ci_graph_is_connected(g));
    ci_graph_free(g);
    P();
}

static void t_stigmergy(void) {
    T("stigmergy");
    CIStigmergy* s = ci_stigmergy_create(5, 0.1, 1.0, 1.0, 2.0);
    int path[] = {0,1,2,3,4};
    ci_stigmergy_deposit_path(s, path, 5, 1.0);
    CHK(s->pheromone[0][1] > s->initial_level);
    ci_stigmergy_evaporate(s);
    CHK(s->pheromone[0][1] < s->initial_level + 1.0);
    ci_stigmergy_free(s);
    P();
}

static void t_consensus_basic(void) {
    T("consensus_basic");
    CIGraph* g = ci_graph_create(10, CI_TOPOLOGY_FULL);
    ConsensusConfig cfg = consensus_config_default();
    cfg.epsilon = 1e-6;

    double init[] = {1,2,3,4,5,6,7,8,9,10};
    ConsensusState* cs = consensus_metropolis(g, init, &cfg);
    CHK(cs != NULL);
    CHK(cs->converged);
    CHK_NEAR(cs->consensus_value, 5.5, 1e-4);
    consensus_state_free(cs);
    ci_graph_free(g);
    P();
}

static void t_consensus_max(void) {
    T("consensus_max");
    CIGraph* g = ci_graph_create(8, CI_TOPOLOGY_FULL);
    ConsensusConfig cfg = consensus_config_max();
    double init[] = {3,7,2,9,1,5,8,4};
    ConsensusState* cs = consensus_max(g, init, &cfg);
    CHK_NEAR(cs->consensus_value, 9.0, 1e-4);
    consensus_state_free(cs);
    ci_graph_free(g);
    P();
}

static void t_consensus_min(void) {
    T("consensus_min");
    CIGraph* g = ci_graph_create(5, CI_TOPOLOGY_FULL);
    ConsensusConfig cfg = consensus_config_default();
    double init[] = {3,7,2,9,1};
    ConsensusState* cs = consensus_min(g, init, &cfg);
    CHK_NEAR(cs->consensus_value, 1.0, 1e-4);
    consensus_state_free(cs);
    ci_graph_free(g);
    P();
}

static void t_pso_sphere(void) {
    T("pso_sphere");
    CISwarm* s = ci_swarm_create(30, 2, "pso");
    PSOConfig cfg = pso_config_default();
    cfg.max_iterations = 200;
    ci_rand_init(123);
    double r = pso_optimize(s, ci_benchmark_sphere, &cfg, -10.0, 10.0);
    CHK(r < 1.0);
    ci_swarm_free(s);
    P();
}

static void t_tsp_small(void) {
    T("tsp_small");
    double x[] = {0,0,10,10}, y[] = {0,10,10,0};
    TSPInstance* tsp = tsp_create(x, y, 4, "sq");
    CHK_NEAR(tsp_distance(tsp,0,1), 10.0, 1e-10);
    ACOConfig cfg = aco_config_default(ACO_ANT_SYSTEM);
    cfg.n_ants = 10; cfg.max_iterations = 50;
    ci_rand_init(42);
    ACOAnt* best = aco_optimize(tsp, &cfg);
    CHK(best->is_valid);
    CHK(best->tour_length <= 41.0);
    aco_ant_free(best); tsp_free(tsp);
    P();
}

static void t_boids(void) {
    T("boids");
    ci_rand_init(100);
    BoidsFlock* f = boids_flock_create(30, 300.0, 300.0);
    for (int i=0; i<10; i++) boids_flock_step(f);
    double o = boids_order_parameter(f);
    CHK(o >= 0.0 && o <= 1.0);
    boids_flock_free(f);
    P();
}

static void t_ca_gol(void) {
    T("ca_game_of_life");
    CellularAutomaton* ca = ca_game_of_life(10, 10);
    ca_set_cell(ca,5,4,1); ca_set_cell(ca,5,5,1); ca_set_cell(ca,5,6,1);
    CHK_EQ(ca_population(ca), 3);
    ca_step(ca);
    CHK_EQ(ca_population(ca), 3);
    ca_free(ca);
    P();
}

static void t_bench_lookup(void) {
    T("bench_lookup");
    CHK(ci_benchmark_get("sphere") == ci_benchmark_sphere);
    CHK_NEAR(ci_benchmark_global_minimum("sphere"), 0.0, 1e-10);
    CHK(ci_benchmark_get("nonexistent") == NULL);
    P();
}

static void t_emergence_metrics(void) {
    T("emergence_metrics");
    int mi[]={1,2,1,2,3,1,2,1,2,3}, ma[]={10,12,10,12,11};
    CIEmergenceMetrics* em = ci_emergence_compute(mi,10,ma,5);
    CHK(em->emergence_index >= 0.0 && em->emergence_index <= 1.0);
    ci_emergence_free(em);
    P();
}

static void t_cascade(void) {
    T("cascade");
    ci_rand_init(42);
    CIInformationCascade* ic = ci_cascade_create(20, 0.7);
    ci_cascade_simulate(ic);
    CHK_EQ(ic->n_agents, 20);
    ci_cascade_free(ic);
    P();
}

static void t_div_metrics(void) {
    T("diversity_metrics");
    double v[] = {1,2,3,4,5,6,7,8,9,10};
    double h = ci_shannon_diversity(v, 10, 5);
    CHK(h > 0.0);
    double d = ci_simpson_diversity(v, 10, 5);
    CHK(d > 0.0 && d < 1.0);
    P();
}

static void t_metropolis_weights(void) {
    T("metropolis_weights");
    CIGraph* g = ci_graph_create(5, CI_TOPOLOGY_RING);
    double** W = consensus_metropolis_weights(g);
    CHK(W != NULL);
    /* Row sum should be approximately 1.0 */
    for (int i=0; i<5; i++) {
        double rs = 0.0;
        for (int j=0; j<5; j++) rs += W[i][j];
        CHK_NEAR(rs, 1.0, 1e-10);
        free(W[i]);
    }
    free(W);
    ci_graph_free(g);
    P();
}

int main(void) {
    printf("=== mini-collective-intelligence Test Suite ===\n\n");
    printf("[L1] Core Definitions\n");
    t_agent_create(); t_agent_eval(); t_swarm_create();
    printf("[L2] Core Concepts\n");
    t_wisdom_crowds(); t_graph_full(); t_graph_ring();
    t_cascade(); t_emergence_metrics(); t_div_metrics();
    printf("[L3] Math Structures\n");
    t_stigmergy(); t_metropolis_weights();
    printf("[L4] Theorems\n");
    t_consensus_basic(); t_consensus_max(); t_consensus_min();
    printf("[L5] Algorithms\n");
    t_pso_sphere();
    printf("[L6] Canonical Problems\n");
    t_bench_sphere(); t_bench_rastrigin(); t_bench_rosenbrock();
    t_bench_ackley(); t_bench_lookup(); t_tsp_small();
    printf("[L8] Advanced\n");
    t_boids(); t_ca_gol();
    printf("\n=== %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
