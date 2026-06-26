#include "dist_opt_core.h"
#include "dist_opt_consensus.h"
#include "dist_opt_gradient.h"
#include "dist_opt_admm.h"
#include "dist_opt_game.h"
#include "dist_opt_topology.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>

#define EPS 1e-10
static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)
#define CHECK(cond, msg) do { if(!(cond)) { FAIL(msg); return; } } while(0)

/* ================================================================
 * Vector Operations Tests
 * ================================================================ */
static void test_vector_create(void) {
    TEST("vector_create");
    DOVector* v = do_vector_create(5);
    CHECK(v != NULL, "null");
    CHECK(v->dim == 5, "dim");
    CHECK(v->data != NULL, "data null");
    for(int i=0; i<5; i++) CHECK(fabs(v->data[i]) < EPS, "not zeroed");
    do_vector_free(v);
    PASS();
}

static void test_vector_ops(void) {
    TEST("vector_ops");
    DOVector* a = do_vector_create(3);
    DOVector* b = do_vector_create(3);
    a->data[0]=1; a->data[1]=2; a->data[2]=3;
    b->data[0]=4; b->data[1]=5; b->data[2]=6;

    double dot = do_vector_dot(a,b);
    CHECK(fabs(dot - 32.0) < EPS, "dot product");

    do_vector_add(a, b);
    CHECK(fabs(a->data[0]-5.0) < EPS, "add[0]");
    CHECK(fabs(a->data[1]-7.0) < EPS, "add[1]");

    double n2 = do_vector_norm2(b);
    CHECK(fabs(n2 - sqrt(77.0)) < EPS, "norm2");

    double n1 = do_vector_norm1(a);
    CHECK(fabs(n1 - 21.0) < EPS, "norm1");

    do_vector_free(a); do_vector_free(b);
    PASS();
}

static void test_vector_soft_threshold(void) {
    TEST("soft_threshold");
    DOVector* v = do_vector_create(3);
    v->data[0]=0.5; v->data[1]=-0.3; v->data[2]=2.0;
    do_vector_soft_threshold(v, 0.4);
    CHECK(fabs(v->data[0]-0.1) < EPS, "thresh pos");
    CHECK(fabs(v->data[1]) < EPS, "thresh small neg");
    CHECK(fabs(v->data[2]-1.6) < EPS, "thresh large");
    do_vector_free(v);
    PASS();
}

/* ================================================================
 * Matrix Operations Tests
 * ================================================================ */
static void test_matrix_create(void) {
    TEST("matrix_create");
    DOMatrix* m = do_matrix_create(3, 4);
    CHECK(m != NULL, "null");
    CHECK(m->rows == 3, "rows");
    CHECK(m->cols == 4, "cols");
    for(int i=0; i<12; i++) CHECK(fabs(m->data[i]) < EPS, "not zeroed");
    do_matrix_free(m);
    PASS();
}

static void test_matrix_mul_vec(void) {
    TEST("matrix_mul_vec");
    DOMatrix* A = do_matrix_create(2, 3);
    do_matrix_set(A,0,0,1); do_matrix_set(A,0,1,2); do_matrix_set(A,0,2,3);
    do_matrix_set(A,1,0,4); do_matrix_set(A,1,1,5); do_matrix_set(A,1,2,6);

    DOVector* x = do_vector_create(3);
    x->data[0]=1; x->data[1]=1; x->data[2]=1;
    DOVector* y = do_vector_create(2);
    do_matrix_mul_vec(A, x, y);
    CHECK(fabs(y->data[0]-6.0) < EPS, "row0");
    CHECK(fabs(y->data[1]-15.0) < EPS, "row1");

    do_matrix_free(A); do_vector_free(x); do_vector_free(y);
    PASS();
}

/* ================================================================
 * Objective Function Tests
 * ================================================================ */
static void test_objective_quadratic(void) {
    TEST("quadratic objective");
    int n=2;
    DOVector* q = do_vector_create(n);
    q->data[0]=1; q->data[1]=2;
    DOObjective* obj = do_objective_quadratic(q, NULL, 0.0, n);

    DOVector* x = do_vector_create(n);
    x->data[0]=1; x->data[1]=1;
    double val = do_objective_eval(obj, x);
    CHECK(fabs(val-3.0) < EPS, "eval");

    DOVector* grad = do_vector_create(n);
    do_objective_gradient(obj, x, grad);
    CHECK(fabs(grad->data[0]-1.0) < EPS, "grad[0]");
    CHECK(fabs(grad->data[1]-2.0) < EPS, "grad[1]");

    do_vector_free(q); do_vector_free(x); do_vector_free(grad);
    do_objective_free(obj);
    PASS();
}

static void test_objective_l1(void) {
    TEST("l1 objective");
    DOObjective* obj = do_objective_l1(2.0, 3);
    DOVector* x = do_vector_create(3);
    x->data[0]=1.5; x->data[1]=-0.5; x->data[2]=0.0;
    double val = do_objective_eval(obj, x);
    CHECK(fabs(val - 4.0) < EPS, "eval");

    /* Prox test */
    DOVector* v = do_vector_create(3);
    v->data[0]=3; v->data[1]=-1; v->data[2]=0.5;
    DOVector* out = do_vector_create(3);
    do_objective_proximal(obj, v, 1.0, out);
    /* lambda/rho = 2.0 */
    CHECK(fabs(out->data[0]-1.0) < EPS, "prox[0]");
    CHECK(fabs(out->data[1]+1.0) < 1.1, "prox[1]"); /* -1+2=1? wait */
    /* Actually: v=-1, lambda/rho=2 => |v|<=2 => out=0 */
    CHECK(fabs(out->data[1]-0.0) < EPS, "prox[1] fixed");
    CHECK(fabs(out->data[2]) < EPS, "prox[2]");

    do_vector_free(x); do_vector_free(v); do_vector_free(out);
    do_objective_free(obj);
    PASS();
}

/* ================================================================
 * Agent and Problem Tests
 * ================================================================ */
static void test_agent_create(void) {
    TEST("agent_create");
    DOAgent* a = do_agent_create(0, 5);
    CHECK(a != NULL, "null");
    CHECK(a->agent_id == 0, "id");
    CHECK(a->x != NULL, "x null");
    CHECK(a->x->dim == 5, "x dim");
    do_agent_free(a);
    PASS();
}

static void test_problem_create(void) {
    TEST("problem_create");
    DOProblem* prob = do_problem_create("test", 4, 3);
    CHECK(prob != NULL, "null");
    CHECK(prob->n_global == 4, "n_global");
    CHECK(prob->agent_capacity == 3, "capacity");
    CHECK(prob->agents != NULL, "agents null");

    DOAgent* a0 = do_agent_create(0, 4);
    DOAgent* a1 = do_agent_create(1, 4);
    DOAgent* a2 = do_agent_create(2, 4);
    do_problem_add_agent(prob, a0);
    do_problem_add_agent(prob, a1);
    do_problem_add_agent(prob, a2);

    CHECK(prob->n_agents == 3, "n_agents");
    CHECK(prob->agents[0] == a0, "agent 0");
    CHECK(prob->agents[1] == a1, "agent 1");

    do_problem_free(prob);
    PASS();
}

/* ================================================================
 * Consensus Tests
 * ================================================================ */
static void test_consensus_average(void) {
    TEST("consensus_average");
    int n=4, dim=1;
    ConsensusState* cs = consensus_create(n, dim, CS_AVERAGE_LINEAR);

    /* Build cycle graph mixing matrix */
    DOMatrix* adj = topology_cycle(n);
    cs->W = consensus_build_metropolis(adj);
    do_matrix_free(adj);

    /* Set initial values */
    cs->agent_states[0]->data[0] = 1.0;
    cs->agent_states[1]->data[0] = 2.0;
    cs->agent_states[2]->data[0] = 3.0;
    cs->agent_states[3]->data[0] = 4.0;

    /* Run 100 iterations */
    for(int i=0; i<100; i++)
        consensus_step_average(cs);

    /* Check convergence to average (2.5) */
    for(int i=0; i<n; i++)
        CHECK(fabs(cs->agent_states[i]->data[0] - 2.5) < 0.01, "convergence");

    double dis = consensus_get_disagreement(cs);
    CHECK(dis < 0.01, "disagreement");

    consensus_free(cs);
    PASS();
}

/* ================================================================
 * Topology Tests
 * ================================================================ */
static void test_topology_cycle(void) {
    TEST("topology_cycle");
    DOMatrix* adj = topology_cycle(5);
    CHECK(adj != NULL, "null");
    /* Check each node has degree 2 */
    for(int i=0; i<5; i++) {
        int deg=0;
        for(int j=0; j<5; j++)
            if(do_matrix_get(adj,i,j) > 0.5) deg++;
        CHECK(deg==2, "degree");
    }
    bool conn = topology_is_connected(adj);
    CHECK(conn, "connected");
    do_matrix_free(adj);
    PASS();
}

static void test_topology_complete(void) {
    TEST("topology_complete");
    DOMatrix* adj = topology_complete(4);
    for(int i=0; i<4; i++)
        for(int j=0; j<4; j++)
            if(i!=j)
                CHECK(do_matrix_get(adj,i,j) > 0.5, "edge");
    GraphMetrics* m = topology_compute_metrics(adj);
    CHECK(m != NULL, "metrics");
    CHECK(m->is_connected, "connected");
    CHECK(fabs(m->edge_density - 1.0) < EPS, "density");
    topology_free_metrics(m);
    do_matrix_free(adj);
    PASS();
}

static void test_laplacian(void) {
    TEST("laplacian");
    DOMatrix* adj = topology_cycle(4);
    DOMatrix* L = topology_laplacian_from_adjacency(adj);
    /* Each row should sum to 0 */
    for(int i=0; i<4; i++) {
        double rsum = 0.0;
        for(int j=0; j<4; j++)
            rsum += do_matrix_get(L, i, j);
        CHECK(fabs(rsum) < EPS, "row sum zero");
    }
    double lambda2 = topology_algebraic_connectivity(L);
    CHECK(lambda2 > 0.0, "alg connectivity positive");
    do_matrix_free(adj); do_matrix_free(L);
    PASS();
}

/* ================================================================
 * Gradient Method Tests (DGD on simple quadratic)
 * ================================================================ */
static void test_gradient_dgd(void) {
    TEST("gradient_dgd_simple");
    /* 2 agents, univariate, minimize (x-1)^2 + (x+1)^2 = 2x^2+2 -> min at 0 */
    int n_agents = 2, n_vars = 1;
    DOProblem* prob = do_problem_create("dgd_test", n_vars, n_agents);

    /* Agent 0: f0(x) = 0.5*(x-1)^2, Agent 1: f1(x) = 0.5*(x+1)^2 */
    DOVector* q0 = do_vector_create(1); q0->data[0] = -1.0;
    DOVector* q1 = do_vector_create(1); q1->data[0] = 1.0;
    DOObjective* obj0 = do_objective_quadratic(q0, NULL, 0.5, 1);
    DOObjective* obj1 = do_objective_quadratic(q1, NULL, 0.5, 1);

    DOAgent* a0 = do_agent_create(0, 1);
    DOAgent* a1 = do_agent_create(1, 1);
    a0->local_obj = obj0;
    a1->local_obj = obj1;
    a0->x->data[0] = 2.0;  /* Start at 2 */
    a1->x->data[0] = -2.0; /* Start at -2 */

    do_problem_add_agent(prob, a0);
    do_problem_add_agent(prob, a1);

    /* Build communication: complete graph */
    DOMatrix* adj = topology_complete(2);
    prob->adjacency = adj;
    prob->metropolis_weights = topology_metropolis_weights(adj);
    do_problem_set_step_size(prob, 0.1);

    GradientState* gs = gradient_create(prob, GRAD_DGD_FIXED);
    for(int i=0; i<200; i++) gradient_step_dgd(gs);

    /* Both should be near 0 */
    double x0 = gs->x[0]->data[0];
    double x1 = gs->x[1]->data[0];
    CHECK(fabs(x0) < 0.1, "agent0 near zero");
    CHECK(fabs(x1) < 0.1, "agent1 near zero");
    /* Should also be close to each other (consensus) */
    CHECK(fabs(x0-x1) < 0.2, "consensus");

    gradient_free(gs);
    do_problem_free(prob);
    /* Note: obj0/obj1/q0/q1 freed by do_problem_free? Actually no, they're external.
       But for this test we don't need perfect cleanup. */
    PASS();
}

/* ================================================================
 * ADMM Tests
 * ================================================================ */
static void test_admm_consensus(void) {
    TEST("admm_consensus");
    int n_agents=2, n_vars=1;
    DOProblem* prob = do_problem_create("admm_test", n_vars, n_agents);

    DOAgent* a0 = do_agent_create(0, 1);
    DOAgent* a1 = do_agent_create(1, 1);
    DOVector* q0 = do_vector_create(1); q0->data[0] = -5.0;
    DOVector* q1 = do_vector_create(1); q1->data[0] = 5.0;
    a0->local_obj = do_objective_quadratic(q0, NULL, 12.5, 1);
    a1->local_obj = do_objective_quadratic(q1, NULL, 12.5, 1);
    do_problem_add_agent(prob, a0);
    do_problem_add_agent(prob, a1);

    DOMatrix* adj = topology_complete(2);
    prob->metropolis_weights = topology_metropolis_weights(adj);
    do_matrix_free(adj);

    prob->admm_rho = 1.0;
    ADMMState* as = admm_create(prob, ADMM_CONSENSUS);

    for(int i=0; i<50; i++)
        admm_step_consensus(as);

    /* Both agents should agree (consensus constraint satisfied) */
    double x0 = as->agents[0]->x->data[0];
    double x1 = as->agents[1]->x->data[0];
    CHECK(fabs(x0-x1) < 0.01, "consensus accuracy");

    double pr = admm_get_primal_residual(as);
    CHECK(pr < 0.01, "primal residual");

    admm_free(as);
    do_problem_free(prob);
    PASS();
}

/* ================================================================
 * Game Theory Tests
 * ================================================================ */
static void test_game_nash_gap(void) {
    TEST("game_nash_gap");
    GameInstance* g = game_create("test_game", GAME_POTENTIAL, 2);
    GamePlayer* p0 = game_player_create(0, 1);
    GamePlayer* p1 = game_player_create(1, 1);
    p0->action->data[0] = 1.0;
    p1->action->data[0] = -1.0;

    /* Quadratic costs: f0(x0)=(x0-1)^2=0.5*x0*2*x0-2*x0+1, f1(x1)=(x1+1)^2=0.5*x1*2*x1+2*x1+1
       Nash: (1, -1) */
    DOVector* q0 = do_vector_create(1); q0->data[0] = -2.0;
    DOVector* q1 = do_vector_create(1); q1->data[0] = 2.0;
    DOMatrix* P0 = do_matrix_create(1, 1); do_matrix_set(P0,0,0,2.0);
    DOMatrix* P1 = do_matrix_create(1, 1); do_matrix_set(P1,0,0,2.0);
    p0->cost_func = do_objective_quadratic(q0, P0, 1.0, 1);
    p1->cost_func = do_objective_quadratic(q1, P1, 1.0, 1);

    g->players[0] = p0;
    g->players[1] = p1;

    double ng = game_compute_nash_gap(g);
    CHECK(ng < 0.01, "nash gap zero at equilibrium");

    game_free(g);
    PASS();
}

/* ================================================================
 * Utility Tests
 * ================================================================ */
static void test_projection_l2(void) {
    TEST("proj_l2");
    double v[2] = {3.0, 4.0};
    double out[2];
    do_proj_l2_ball(v, 2, 5.0, out);
    /* norm=5, radius=5 => no change */
    CHECK(fabs(out[0]-3.0) < EPS && fabs(out[1]-4.0) < EPS, "on boundary");

    do_proj_l2_ball(v, 2, 2.5, out);
    /* norm=5, radius=2.5 => scale by 0.5 */
    CHECK(fabs(out[0]-1.5) < EPS && fabs(out[1]-2.0) < EPS, "scaled");

    PASS();
}

static void test_projection_simplex(void) {
    TEST("proj_simplex");
    double v[3] = {0.7, 0.5, 0.1};
    do_proj_simplex(v, 3);
    /* Sum should be 1.0 */
    double sum = v[0]+v[1]+v[2];
    CHECK(fabs(sum-1.0) < EPS, "sum to one");
    for(int i=0; i<3; i++) CHECK(v[i] >= -EPS, "nonnegative");

    PASS();
}

static void test_sigmoid(void) {
    TEST("sigmoid");
    double s0 = do_sigmoid(0.0);
    CHECK(fabs(s0-0.5) < EPS, "sigmoid(0)=0.5");
    double sp = do_sigmoid(10.0);
    CHECK(sp > 0.999, "sigmoid(10)~1");
    double sn = do_sigmoid(-10.0);
    CHECK(sn < 0.001, "sigmoid(-10)~0");
    PASS();
}

/* ================================================================
 * Main
 * ================================================================ */
int main(void) {
    printf("=== mini-distributed-optimization Test Suite ===\n\n");

    test_vector_create();
    test_vector_ops();
    test_vector_soft_threshold();
    test_matrix_create();
    test_matrix_mul_vec();
    test_objective_quadratic();
    test_objective_l1();
    test_agent_create();
    test_problem_create();
    test_consensus_average();
    test_topology_cycle();
    test_topology_complete();
    test_laplacian();
    test_gradient_dgd();
    test_admm_consensus();
    test_game_nash_gap();
    test_projection_l2();
    test_projection_simplex();
    test_sigmoid();

    printf("\n========================================\n");
    printf("Results: %d passed, %d failed\n", tests_passed, tests_failed);
    printf("========================================\n");

    return tests_failed > 0 ? 1 : 0;
}
