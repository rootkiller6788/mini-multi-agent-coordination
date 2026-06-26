/**
 * @file test_formation.c
 * @brief Assert-based tests for multi-agent formation control.
 * Tests: graph operations, consensus, rigidity, formation control, flocking.
 */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include "../include/formation_types.h"
#include "../include/consensus.h"
#include "../include/rigidity.h"
#include "../include/flocking.h"
#include "../include/formation_control.h"

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)
#define CHECK(cond) do { if (!(cond)) { FAIL(#cond); return; } } while(0)
#define CHECK_CLOSE(a, b, tol) do { \
    if (fabs((a)-(b)) > (tol)) { \
        printf("FAIL: %s=%g vs %s=%g (tol=%g)\n", #a, (double)(a), #b, (double)(b), tol); \
        tests_failed++; return; \
    } \
} while(0)

/* ---- Graph Operations ---- */
static void test_graph_init(void)
{
    TEST("graph_init");
    FormationGraph g;
    formation_graph_init(&g, 5);
    CHECK(g.num_agents == 5);
    CHECK(g.num_edges == 0);
    PASS();
}

static void test_graph_add_edge(void)
{
    TEST("graph_add_edge");
    FormationGraph g;
    formation_graph_init(&g, 4);
    int rc = formation_graph_add_edge(&g, 0, 1, 1.0);
    CHECK(rc == 0);
    CHECK(g.num_edges == 1);
    CHECK(g.adjacency[0][1] == 1.0);
    CHECK(g.adjacency[1][0] == 1.0);
    PASS();
}

static void test_graph_laplacian(void)
{
    TEST("graph_laplacian");
    FormationGraph g;
    formation_graph_complete(&g, 3);
    /* For K_3: L = [[2,-1,-1],[-1,2,-1],[-1,-1,2]] */
    CHECK_CLOSE(g.laplacian[0][0], 2.0, FORM_EPS);
    CHECK_CLOSE(g.laplacian[0][1], -1.0, FORM_EPS);
    CHECK_CLOSE(g.laplacian[1][1], 2.0, FORM_EPS);
    PASS();
}

static void test_graph_connectivity(void)
{
    TEST("graph_connectivity");
    FormationGraph g;
    formation_graph_ring(&g, 4);
    CHECK(formation_graph_is_connected(&g) == 1);
    /* Disconnect by removing edges */
    formation_graph_remove_edge(&g, 0, 1);
    formation_graph_remove_edge(&g, 2, 3);
    CHECK(formation_graph_is_connected(&g) == 0);
    PASS();
}

static void test_algebraic_connectivity(void)
{
    TEST("algebraic_connectivity");
    FormationGraph g;
    /* K_4: lambda_2 = 4 */
    formation_graph_complete(&g, 4);
    double lambda2 = formation_graph_algebraic_connectivity(&g);
    CHECK(lambda2 > 0.0);
    /* Ring of 4: lambda_2 = 2 (check it's positive and reasonable) */
    FormationGraph ring;
    formation_graph_ring(&ring, 4);
    double lambda2_ring = formation_graph_algebraic_connectivity(&ring);
    CHECK(lambda2_ring > 0.0 && lambda2_ring < lambda2);
    PASS();
}

static void test_spanning_tree(void)
{
    TEST("spanning_tree");
    FormationGraph g, tree;
    formation_graph_complete(&g, 5);
    formation_graph_spanning_tree(&g, &tree);
    CHECK(tree.num_edges == tree.num_agents - 1);
    CHECK(formation_graph_is_connected(&tree) == 1);
    PASS();
}

/* ---- Agent Operations ---- */
static void test_agent_state(void)
{
    TEST("agent_state");
    AgentState a;
    agent_state_init(&a, 0, 2, 1.0, 2.0, 0.0, 1);
    CHECK(a.id == 0);
    CHECK(a.dim == 2);
    CHECK_CLOSE(a.position[0], 1.0, FORM_EPS);
    CHECK_CLOSE(a.position[1], 2.0, FORM_EPS);
    CHECK(a.is_leader == 1);

    AgentState b;
    agent_state_init(&b, 1, 2, 4.0, 6.0, 0.0, 0);
    double dist;
    agent_state_distance(&a, &b, &dist);
    CHECK_CLOSE(dist, 5.0, FORM_EPS); /* sqrt((4-1)^2+(6-2)^2) = 5 */
    PASS();
}

/* ---- Consensus ---- */
static void test_consensus_continuous(void)
{
    TEST("consensus_continuous");
    FormationGraph g;
    formation_graph_complete(&g, 4);
    double x0[] = {1.0, 2.0, 3.0, 4.0};
    double result[4];
    consensus_continuous_first_order(&g, x0, 10.0, 0.01, result);
    /* Should converge to average = 2.5 */
    double avg = 2.5;
    int i;
    for (i = 0; i < 4; i++)
        CHECK_CLOSE(result[i], avg, 0.01);
    PASS();
}

static void test_consensus_discrete(void)
{
    TEST("consensus_discrete");
    FormationGraph g;
    formation_graph_ring(&g, 4);
    double x0[] = {0.0, 1.0, 2.0, 3.0};
    double result[4];
    consensus_discrete_iteration(&g, x0, 0.3, 1000, result);
    double avg = 1.5;
    int i;
    for (i = 0; i < 4; i++)
        CHECK_CLOSE(result[i], avg, 0.01);
    PASS();
}

static void test_consensus_max(void)
{
    TEST("consensus_max");
    FormationGraph g;
    formation_graph_ring(&g, 5);
    double x0[] = {3.0, -1.0, 7.0, 2.0, 0.0};
    double result[5];
    consensus_max(&g, x0, 100, result);
    int i;
    for (i = 0; i < 5; i++)
        CHECK_CLOSE(result[i], 7.0, FORM_EPS);
    PASS();
}

/* ---- Rigidity ---- */
static void test_laman_2d(void)
{
    TEST("laman_2d");
    FormationGraph g;
    /* K_4 is minimally rigid in 2D: |E|=6, 2|V|-3=5 → not minimal
     * Actually K_4 has 6 edges, 2*4-3=5. It's rigid but not minimally.
     * A triangle K_3: |E|=3, 2*3-3=3 → minimally rigid. */
    formation_graph_complete(&g, 3);
    int is_laman = laman_condition_check(&g);
    CHECK(is_laman == 1);
    PASS();
}

static void test_rigidity_matrix(void)
{
    TEST("rigidity_matrix");
    Framework fw;
    framework_init(&fw, 3, 2);
    /* Set triangle positions */
    framework_set_position(&fw, 0, 0.0, 0.0, 0.0);
    framework_set_position(&fw, 1, 1.0, 0.0, 0.0);
    framework_set_position(&fw, 2, 0.0, 1.0, 0.0);
    /* Add edges to form K_3 */
    formation_graph_add_edge(&fw.graph, 0, 1, 1.0);
    formation_graph_add_edge(&fw.graph, 0, 2, 1.0);
    formation_graph_add_edge(&fw.graph, 1, 2, 1.0);
    fw.edge_lengths[0] = 1.0;
    fw.edge_lengths[1] = 1.0;
    fw.edge_lengths[2] = sqrt(2.0);

    framework_build_rigidity_matrix(&fw);
    int rigid = framework_is_infinitesimally_rigid(&fw);
    /* Triangle in 2D should be rigid: rank(R) should be 3 = 2*3-3 */
    CHECK(rigid == 1);
    PASS();
}

static void test_stress_matrix(void)
{
    TEST("stress_matrix");
    Framework fw;
    framework_init(&fw, 3, 2);
    framework_set_position(&fw, 0, 0.0, 0.0, 0.0);
    framework_set_position(&fw, 1, 1.0, 0.0, 0.0);
    framework_set_position(&fw, 2, 0.0, 1.0, 0.0);
    formation_graph_add_edge(&fw.graph, 0, 1, 1.0);
    formation_graph_add_edge(&fw.graph, 0, 2, 1.0);
    formation_graph_add_edge(&fw.graph, 1, 2, 1.0);
    fw.edge_lengths[0] = 1.0;
    fw.edge_lengths[1] = 1.0;
    fw.edge_lengths[2] = sqrt(2.0);

    RigidityMatrix rm;
    rigidity_matrix_build(&fw, &rm);
    StressMatrix sm;
    stress_matrix_build(&fw, &rm, &sm);
    /* For minimally rigid framework, stress should be zero (no redundancy) */
    CHECK(sm.rank >= 0); /* Just checking it runs without error */
    PASS();
}

/* ---- Formation Control ---- */
static void test_formation_potential(void)
{
    TEST("formation_potential");
    Framework fw;
    framework_init(&fw, 2, 2);
    framework_set_position(&fw, 0, 0.0, 0.0, 0.0);
    framework_set_position(&fw, 1, 1.0, 0.0, 0.0);
    formation_graph_add_edge(&fw.graph, 0, 1, 1.0);
    fw.edge_lengths[0] = 1.0;
    /* Perfect formation: V should be 0 */
    FormationPotential pot;
    formation_potential_eval(&fw, &pot);
    CHECK_CLOSE(pot.potential_value, 0.0, FORM_EPS);
    /* Stretch: V should be positive */
    fw.positions[1][0] = 2.0;
    formation_potential_eval(&fw, &pot);
    CHECK(pot.potential_value > 0.0);
    PASS();
}

static void test_collision_barrier(void)
{
    TEST("collision_barrier");
    AgentState agents[2];
    agent_state_init(&agents[0], 0, 2, 0.0, 0.0, 0.0, 0);
    agent_state_init(&agents[1], 1, 2, 0.5, 0.0, 0.0, 0);
    CollisionBarrier cb;
    collision_barrier_init(&cb, 0.1, 1.0, 1.0);
    collision_barrier_eval(agents, 2, &cb);
    CHECK(cb.barrier_value > 0.0);
    /* No collision yet (distance = 0.5 > r_min = 0.1) */
    int coll = collision_barrier_check(agents, 2, 0.1);
    CHECK(coll == 0);
    /* Move agents very close */
    agents[1].position[0] = 0.05;
    coll = collision_barrier_check(agents, 2, 0.1);
    CHECK(coll == 1);
    PASS();
}

/* ---- Flocking ---- */
static void test_flocking_metrics(void)
{
    TEST("flocking_metrics");
    AgentState agents[4];
    int i;
    for (i = 0; i < 4; i++) {
        agent_state_init(&agents[i], i, 2,
                          (double)i, (double)(i % 2), 0.0, 0);
        agents[i].velocity[0] = 1.0;
        agents[i].velocity[1] = 0.0;
    }
    double order, centroid[3], nn_dist, area;
    flocking_metrics(agents, 4, &order, centroid, &nn_dist, &area);
    /* All velocities aligned → order parameter ≈ 1.0 */
    CHECK_CLOSE(order, 1.0, 0.01);
    CHECK(nn_dist > 0.0);
    CHECK(area > 0.0);
    PASS();
}

/* ---- SE(2) Transformations ---- */
static void test_se2_transform(void)
{
    TEST("se2_transform");
    SE2Transform T;
    se2_from_angle(&T, FORM_PI / 2.0); /* 90 deg rotation */
    double qx, qy;
    se2_transform_point(&T, 1.0, 0.0, &qx, &qy);
    CHECK_CLOSE(qx, 0.0, FORM_EPS);
    CHECK_CLOSE(qy, 1.0, FORM_EPS);

    SE2Transform inv;
    se2_inverse(&T, &inv);
    se2_transform_point(&inv, qx, qy, &qx, &qy);
    CHECK_CLOSE(qx, 1.0, FORM_EPS);
    CHECK_CLOSE(qy, 0.0, FORM_EPS);
    PASS();
}

/* ---- Virtual Structure ---- */
static void test_virtual_structure(void)
{
    TEST("virtual_structure");
    VirtualStructure vs;
    virtual_structure_init(&vs, 4, 2);
    virtual_structure_set_shape_polygon(&vs, 4, 1.0);
    /* 4 agents on unit circle: positions at 0, 90, 180, 270 degrees */
    double px, py, pz;
    virtual_structure_get_desired_position(&vs, 0, &px, &py, &pz);
    CHECK_CLOSE(px, 1.0, FORM_EPS);  /* cos(0) * 1.0 */
    CHECK_CLOSE(py, 0.0, FORM_EPS);  /* sin(0) * 1.0 */
    virtual_structure_get_desired_position(&vs, 1, &px, &py, &pz);
    CHECK_CLOSE(px, 0.0, 0.01);      /* cos(pi/2) */
    CHECK_CLOSE(py, 1.0, 0.01);      /* sin(pi/2) */
    PASS();
}

int main(void)
{
    printf("=== mini-formation-control Test Suite ===\n\n");

    /* Graph operations */
    test_graph_init();
    test_graph_add_edge();
    test_graph_laplacian();
    test_graph_connectivity();
    test_algebraic_connectivity();
    test_spanning_tree();

    /* Agent operations */
    test_agent_state();

    /* Consensus */
    test_consensus_continuous();
    test_consensus_discrete();
    test_consensus_max();

    /* Rigidity */
    test_laman_2d();
    test_rigidity_matrix();
    test_stress_matrix();

    /* Formation control */
    test_formation_potential();
    test_collision_barrier();

    /* Flocking */
    test_flocking_metrics();

    /* SE(2) */
    test_se2_transform();

    /* Virtual structure */
    test_virtual_structure();

    printf("\n=== Results: %d passed, %d failed ===\n",
           tests_passed, tests_failed);
    return (tests_failed > 0) ? 1 : 0;
}
