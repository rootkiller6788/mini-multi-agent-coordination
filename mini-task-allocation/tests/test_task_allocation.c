#include "../include/ta_core.h"
#include "../include/ta_assignment.h"
#include "../include/ta_auction.h"
#include "../include/ta_consensus.h"
#include "../include/ta_optimization.h"
#include "../include/ta_utility.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

#define EPS 1e-6
static int test_count = 0;
static int pass_count = 0;

#define TEST(name) do { test_count++; printf("  TEST %s... ", name); } while(0)
#define PASS() do { pass_count++; printf("PASS\n"); } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); } while(0)
#define CHECK(cond) do { if (!(cond)) { FAIL(#cond); return; } } while(0)

static void test_task_create(void) {
    TEST("task_create");
    TATask* t = ta_task_create(1, "surveillance", TA_TYPE_SINGLE_AGENT, TA_PRIORITY_HIGH);
    CHECK(t != NULL);
    CHECK(t->id == 1);
    CHECK(t->priority == TA_PRIORITY_HIGH);
    CHECK(t->status == TA_STATUS_PENDING);
    ta_task_set_deadline(t, 100.0);
    ta_task_set_location(t, 10.0, 20.0);
    ta_task_set_reward(t, 50.0, 10.0);
    ta_task_add_requirement(t, "camera", 0.8);
    CHECK(t->requirements.n_caps == 1);
    ta_task_free(t);
    PASS();
}

static void test_agent_create(void) {
    TEST("agent_create");
    TAAgent* a = ta_agent_create(0, "UAV-1", 0.0, 0.0, 2.5);
    CHECK(a != NULL);
    CHECK(a->id == 0);
    CHECK(a->state == TA_AGENT_IDLE);
    ta_agent_set_energy(a, 200.0, 0.8);
    ta_agent_add_capability(a, "camera", 0.9);
    ta_agent_add_capability(a, "lift", 0.7);
    CHECK(a->energy == 200.0);
    CHECK(a->capabilities.n_caps == 2);
    ta_agent_free(a);
    PASS();
}

static void test_capability_set(void) {
    TEST("capability_set");
    TACapabilitySet* avail = ta_capset_create();
    ta_capset_add(avail, "camera", 0.9);
    ta_capset_add(avail, "lift", 0.6);
    TACapabilitySet* req = ta_capset_create();
    ta_capset_add(req, "camera", 0.5);
    ta_capset_add(req, "lift", 0.5);
    CHECK(ta_capset_satisfies(avail, req));
    ta_capset_add(req, "gripper", 0.5);
    CHECK(!ta_capset_satisfies(avail, req));
    ta_capset_free(avail);
    ta_capset_free(req);
    PASS();
}

static void test_coalition(void) {
    TEST("coalition");
    TACoalition* coal = ta_coalition_create(0, 5);
    CHECK(coal != NULL);
    ta_coalition_add_agent(coal, 0);
    ta_coalition_add_agent(coal, 1);
    ta_coalition_add_agent(coal, 2);
    CHECK(coal->n_agents == 3);
    CHECK(ta_coalition_contains(coal, 1));
    CHECK(!ta_coalition_contains(coal, 99));
    ta_coalition_free(coal);
    PASS();
}

static void test_agent_task_assignment(void) {
    TEST("agent_task_assignment");
    TAAgent* a = ta_agent_create(0, "Agent0", 0, 0, 1.0);
    ta_agent_assign_task(a, 10, 25.0);
    ta_agent_assign_task(a, 20, 35.0);
    CHECK(a->n_assigned == 2);
    CHECK(a->state == TA_AGENT_BUSY);
    ta_agent_remove_task(a, 10);
    CHECK(a->n_assigned == 1);
    ta_agent_free(a);
    PASS();
}

static void test_assignment_matrix(void) {
    TEST("assignment_matrix");
    TAAssignmentMatrix* mat = ta_matrix_create(3, 4, false);
    CHECK(mat != NULL);
    CHECK(mat->rows == 3 && mat->cols == 4);
    ta_matrix_set(mat, 0, 0, 5.0);
    ta_matrix_set(mat, 2, 3, 7.0);
    CHECK(fabs(ta_matrix_get(mat, 0, 0) - 5.0) < EPS);
    CHECK(fabs(ta_matrix_get(mat, 2, 3) - 7.0) < EPS);
    ta_matrix_free(mat);
    PASS();
}

static void test_matrix_transpose(void) {
    TEST("matrix_transpose");
    TAAssignmentMatrix* mat = ta_matrix_create(2, 3, true);
    ta_matrix_set(mat, 0, 0, 1); ta_matrix_set(mat, 0, 1, 2); ta_matrix_set(mat, 0, 2, 3);
    ta_matrix_set(mat, 1, 0, 4); ta_matrix_set(mat, 1, 1, 5); ta_matrix_set(mat, 1, 2, 6);
    TAAssignmentMatrix* t = ta_matrix_transpose(mat);
    CHECK(t->rows == 3 && t->cols == 2);
    CHECK(fabs(ta_matrix_get(t, 0, 0) - 1) < EPS);
    CHECK(fabs(ta_matrix_get(t, 2, 1) - 6) < EPS);
    ta_matrix_free(mat); ta_matrix_free(t);
    PASS();
}

static void test_hungarian_algorithm(void) {
    TEST("hungarian_algorithm");
    TAAssignmentMatrix* cost = ta_matrix_create(3, 3, true);
    ta_matrix_set(cost, 0, 0, 4); ta_matrix_set(cost, 0, 1, 1); ta_matrix_set(cost, 0, 2, 3);
    ta_matrix_set(cost, 1, 0, 2); ta_matrix_set(cost, 1, 1, 0); ta_matrix_set(cost, 1, 2, 5);
    ta_matrix_set(cost, 2, 0, 3); ta_matrix_set(cost, 2, 1, 2); ta_matrix_set(cost, 2, 2, 2);
    TAHungarianState* hs = ta_hungarian_create(3, 3);
    int* assign = NULL;
    int count = ta_hungarian_solve(hs, cost, &assign);
    CHECK(count == 3);
    double total = 0;
    bool* agent_used = (bool*)calloc(3, sizeof(bool));
    bool valid = true;
    for (int i = 0; i < 3; i++) {
        CHECK(assign[i] >= 0 && assign[i] < 3);
        if (agent_used[assign[i]]) valid = false;
        agent_used[assign[i]] = true;
        total += ta_matrix_get(cost, i, assign[i]);
    }
    CHECK(valid);
    CHECK(fabs(total - 5.0) < EPS);
    free(agent_used);
    ta_hungarian_free(hs); ta_matrix_free(cost); free(assign);
    PASS();
}

static void test_stable_matching(void) {
    TEST("stable_matching");
    int n = 3;
    TAStableMatchState* sm = ta_stable_match_create(n, n);
    int** prefs_a = (int**)malloc(n * sizeof(int*));
    int** prefs_b = (int**)malloc(n * sizeof(int*));
    for (int i = 0; i < n; i++) {
        prefs_a[i] = (int*)malloc(n * sizeof(int));
        prefs_b[i] = (int*)malloc(n * sizeof(int));
    }
    prefs_a[0][0]=0; prefs_a[0][1]=1; prefs_a[0][2]=2;
    prefs_a[1][0]=1; prefs_a[1][1]=0; prefs_a[1][2]=2;
    prefs_a[2][0]=0; prefs_a[2][1]=2; prefs_a[2][2]=1;
    prefs_b[0][0]=1; prefs_b[0][1]=0; prefs_b[0][2]=2;
    prefs_b[1][0]=0; prefs_b[1][1]=1; prefs_b[1][2]=2;
    prefs_b[2][0]=0; prefs_b[2][1]=2; prefs_b[2][2]=1;
    ta_stable_match_set_prefs(sm, prefs_a, prefs_b);
    ta_stable_match_solve(sm);
    CHECK(ta_stable_match_verify(sm));
    for (int i = 0; i < n; i++) CHECK(sm->match_a[i] >= 0);
    ta_stable_match_free(sm);
    for (int i = 0; i < n; i++) { free(prefs_a[i]); free(prefs_b[i]); }
    free(prefs_a); free(prefs_b);
    PASS();
}

static void test_greedy_assignment(void) {
    TEST("greedy_assignment");
    TAAssignmentMatrix* mat = ta_matrix_create(3, 3, true);
    ta_matrix_set(mat, 0, 0, 5); ta_matrix_set(mat, 0, 1, 2); ta_matrix_set(mat, 0, 2, 1);
    ta_matrix_set(mat, 1, 0, 3); ta_matrix_set(mat, 1, 1, 5); ta_matrix_set(mat, 1, 2, 2);
    ta_matrix_set(mat, 2, 0, 1); ta_matrix_set(mat, 2, 1, 4); ta_matrix_set(mat, 2, 2, 3);
    int* assign = NULL;
    int count = ta_greedy_assign(mat, &assign);
    CHECK(count == 3);
    double total = ta_greedy_total_cost(mat, assign, 3);
    CHECK(total > 0);
    ta_matrix_free(mat); free(assign);
    PASS();
}

static void test_auction_run(void) {
    TEST("auction_run");
    TAAssignmentMatrix* cost = ta_matrix_create(3, 4, true);
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 4; j++)
            ta_matrix_set(cost, i, j, (double)((i + j) % 5 + 1));
    TAAuction* auction = ta_auction_create(TA_AUCTION_FIRST_PRICE, 3, 4, 50);
    ta_auction_set_epsilon(auction, 0.01);
    int* assign = NULL;
    int n_assigned = ta_auction_run(auction, cost, &assign);
    CHECK(n_assigned >= 0);
    if (n_assigned > 0 && assign) {
        bool* used = (bool*)calloc(4, sizeof(bool));
        bool ok = true;
        for (int i = 0; i < 3; i++) {
            if (assign[i] >= 0) {
                if (used[assign[i]]) ok = false;
                used[assign[i]] = true;
            }
        }
        CHECK(ok);
        free(used);
    }
    ta_auction_free(auction);
    ta_matrix_free(cost);
    free(assign);
    PASS();
}

static void test_cbba_run(void) {
    TEST("cbba_run");
    int n_tasks = 4, n_agents = 3;
    TATask* tasks[4];
    TAAgent* agents[3];
    for (int t = 0; t < n_tasks; t++) {
        char name[32]; sprintf(name, "Task%d", t);
        tasks[t] = ta_task_create(t, name, TA_TYPE_SINGLE_AGENT, TA_PRIORITY_NORMAL);
        ta_task_set_location(tasks[t], (double)(t * 10), (double)(t * 5));
        ta_task_set_reward(tasks[t], 10.0 + t * 5.0, 0.0);
        ta_task_set_duration(tasks[t], 2.0);
    }
    for (int a = 0; a < n_agents; a++) {
        char name[32]; sprintf(name, "Agent%d", a);
        agents[a] = ta_agent_create(a, name, (double)(a * 8), (double)(a * 3), 1.5);
        ta_agent_add_capability(agents[a], "generic", 1.0);
        ta_agent_set_energy(agents[a], 500.0, 0.5);
    }
    TACBBAParams params = ta_cbba_params_default();
    params.max_iterations = 20;
    TACBBAState* cbba = ta_cbba_create(n_agents, n_tasks, &params);
    ta_cbba_run(cbba, tasks, n_tasks, agents, n_agents);
    double score = ta_cbba_total_score(cbba);
    CHECK(score >= 0.0);
    ta_cbba_free(cbba);
    for (int t = 0; t < n_tasks; t++) ta_task_free(tasks[t]);
    for (int a = 0; a < n_agents; a++) ta_agent_free(agents[a]);
    PASS();
}

static void test_genetic_algorithm(void) {
    TEST("genetic_algorithm");
    TAAssignmentMatrix* cost = ta_matrix_create(4, 3, true);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 3; j++)
            ta_matrix_set(cost, i, j, (double)((i * 3 + j) % 10));
    TAGAPopulation* ga = ta_ga_create(50, 4, 3, 0.05, 0.8);
    ta_ga_run(ga, 50, cost, NULL, NULL, 0);
    int* best = ta_ga_get_best(ga);
    CHECK(best != NULL);
    double fit = ta_ga_get_best_fitness(ga);
    CHECK(fit != 0.0);
    ta_ga_free(ga); ta_matrix_free(cost); free(best);
    PASS();
}

static void test_simulated_annealing(void) {
    TEST("simulated_annealing");
    TAAssignmentMatrix* cost = ta_matrix_create(4, 3, true);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 3; j++)
            ta_matrix_set(cost, i, j, (double)((i + j) % 7 + 1));
    TASAState* sa = ta_sa_create(4, 3, 100.0, 0.95, 0.1, 10);
    ta_sa_run(sa, cost);
    int* best = ta_sa_get_best(sa);
    CHECK(best != NULL);
    for (int i = 0; i < 4; i++) CHECK(best[i] >= 0);
    ta_sa_free(sa); ta_matrix_free(cost); free(best);
    PASS();
}

static void test_constraints(void) {
    TEST("constraints");
    TAConstraintSet* cs = ta_constraint_set_create();
    ta_constraint_add_mutex(cs, 0, 1);
    ta_constraint_add_ordering(cs, 2, 3);
    int assign1[] = {0, 0, 0, 1};
    CHECK(!ta_constraint_check(cs, assign1, 4, NULL, 0));
    int assign2[] = {0, 1, 0, 1};
    CHECK(ta_constraint_check(cs, assign2, 4, NULL, 0));
    int assign3[] = {0, 1, 1, 0};
    CHECK(!ta_constraint_check(cs, assign3, 4, NULL, 0));
    ta_constraint_set_free(cs);
    PASS();
}

static void test_utility_helpers(void) {
    TEST("utility_helpers");
    double d = ta_distance_2d(0, 0, 3, 4);
    CHECK(fabs(d - 5.0) < EPS);
    double data[] = {1.0, 2.0, 3.0, 4.0, 5.0};
    double m = ta_mean(data, 5);
    CHECK(fabs(m - 3.0) < EPS);
    double v = ta_variance(data, 5, m);
    CHECK(fabs(v - 2.0) < EPS);
    PASS();
}

static void test_workload_metrics(void) {
    TEST("workload_metrics");
    TAAgent* agents[3];
    for (int a = 0; a < 3; a++) {
        char name[32]; sprintf(name, "A%d", a);
        agents[a] = ta_agent_create(a, name, 0, 0, 1.0);
        for (int tt = 0; tt < a + 1; tt++) ta_agent_assign_task(agents[a], tt, 1.0);
    }
    const TAAgent* cagents[3];
    for (int i = 0; i < 3; i++) cagents[i] = agents[i];
    TAWorkloadMetrics wm = ta_workload_compute(cagents, 3);
    CHECK(wm.n_agents == 3);
    CHECK(wm.mean_load > 0);
    CHECK(wm.fairness_index > 0.0);
    for (int i = 0; i < 3; i++) ta_agent_free(agents[i]);
    free((void*)wm.agent_loads);
    PASS();
}

static void test_performance_metrics(void) {
    TEST("performance_metrics");
    TAPerformanceMetrics pm = ta_perf_create();
    ta_perf_record_assignment(&pm, 50.0, 2.0);
    ta_perf_record_assignment(&pm, 30.0, 5.0);
    ta_perf_record_completion(&pm, true, true);
    ta_perf_record_completion(&pm, false, false);
    CHECK(pm.n_tasks_total == 2);
    double weights[] = {1.0, 1.0, 1.0, 1.0, 0.1};
    double score = ta_perf_overall_score(&pm, weights);
    CHECK(score > 0.0);
    PASS();
}

static void test_pareto_front(void) {
    TEST("pareto_front");
    TAParetoFront* front = ta_pareto_create(2);
    int assignA[] = {0, 1, 2};
    int assignB[] = {1, 0, 2};
    int assignC[] = {0, 0, 1};
    double objA[] = {1.0, 5.0};
    double objB[] = {2.0, 3.0};
    double objC[] = {4.0, 1.0};
    ta_pareto_add(front, assignA, 3, objA);
    ta_pareto_add(front, assignB, 3, objB);
    ta_pareto_add(front, assignC, 3, objC);
    ta_pareto_non_dominated_sort(front);
    ta_pareto_crowding_distance(front);
    int pf_size = ta_pareto_front_size(front);
    CHECK(pf_size >= 1);
    ta_pareto_free(front);
    PASS();
}

static void test_lp_relaxation(void) {
    TEST("lp_relaxation");
    TAAssignmentMatrix* cost = ta_matrix_create(3, 2, true);
    ta_matrix_set(cost, 0, 0, 1); ta_matrix_set(cost, 0, 1, 3);
    ta_matrix_set(cost, 1, 0, 2); ta_matrix_set(cost, 1, 1, 1);
    ta_matrix_set(cost, 2, 0, 4); ta_matrix_set(cost, 2, 1, 2);
    TALPRelaxation* lp = ta_lp_create(3, 2);
    ta_lp_solve_frank_wolfe(lp, cost, 100, 1e-6);
    CHECK(lp->feasible);
    CHECK(lp->iterations > 0);
    int assign[3];
    ta_lp_round_solution(lp, assign);
    for (int i = 0; i < 3; i++) CHECK(assign[i] >= 0 && assign[i] < 2);
    ta_lp_free(lp); ta_matrix_free(cost);
    PASS();
}

static void test_full_allocation_workflow(void) {
    TEST("full_allocation_workflow");
    int n_tasks = 5, n_agents = 3;
    TATask* tasks[5];
    const char* tnames[] = {"Scout", "Transport", "Rescue", "Patrol", "Monitor"};
    for (int t = 0; t < n_tasks; t++) {
        tasks[t] = ta_task_create(t, tnames[t], TA_TYPE_SINGLE_AGENT, TA_PRIORITY_NORMAL);
        ta_task_set_location(tasks[t], t * 20.0, t * 10.0);
        ta_task_set_reward(tasks[t], 20.0 + t * 10.0, 5.0);
        ta_task_set_duration(tasks[t], 3.0 + t);
        ta_task_set_deadline(tasks[t], 500.0);
        ta_task_add_requirement(tasks[t], "mobility", 0.5);
    }
    TAAgent* agents[3];
    for (int a = 0; a < n_agents; a++) {
        char aname[32]; sprintf(aname, "UAV-%d", a);
        agents[a] = ta_agent_create(a, aname, a * 15.0, a * 10.0, 3.0);
        ta_agent_set_energy(agents[a], 1000.0, 1.0);
        ta_agent_add_capability(agents[a], "mobility", 0.8 + 0.1 * a);
        ta_agent_add_capability(agents[a], "camera", 0.7 + 0.15 * a);
    }
    TASystemConfig config = ta_config_default();
    config.n_tasks = n_tasks;
    config.n_agents = n_agents;
    config.default_strategy = TA_STRATEGY_OPTIMAL;
    TAAllocationResult* result = ta_result_create();
    ta_allocate_execute(result, tasks, n_tasks, agents, n_agents, &config);
    CHECK(result->n_assignments > 0);
    CHECK(result->total_utility > 0.0);
    ta_result_free(result);
    for (int t = 0; t < n_tasks; t++) ta_task_free(tasks[t]);
    for (int a = 0; a < n_agents; a++) ta_agent_free(agents[a]);
    PASS();
}

static void test_scheduling(void) {
    TEST("scheduling_edf");
    TATask* tasks[3];
    tasks[0] = ta_task_create(0, "T0", TA_TYPE_SINGLE_AGENT, TA_PRIORITY_NORMAL);
    tasks[1] = ta_task_create(1, "T1", TA_TYPE_SINGLE_AGENT, TA_PRIORITY_NORMAL);
    tasks[2] = ta_task_create(2, "T2", TA_TYPE_SINGLE_AGENT, TA_PRIORITY_NORMAL);
    ta_task_set_deadline(tasks[0], 10.0); ta_task_set_duration(tasks[0], 3.0);
    ta_task_set_deadline(tasks[1], 5.0);  ta_task_set_duration(tasks[1], 1.0);
    ta_task_set_deadline(tasks[2], 8.0);  ta_task_set_duration(tasks[2], 2.0);
    int* ordering = ta_earliest_deadline_first(tasks, 3);
    CHECK(ordering[0] == 1);
    CHECK(ordering[1] == 2);
    CHECK(ordering[2] == 0);
    double ms = ta_makespan((const TATask**)tasks, 3, ordering);
    CHECK(fabs(ms - 6.0) < EPS);
    free(ordering);
    for (int t = 0; t < 3; t++) ta_task_free(tasks[t]);
    PASS();
}

static void test_spatial_stats(void) {
    TEST("spatial_stats");
    TAPosition2D pts[4] = {{0,0}, {10,0}, {10,10}, {0,10}};
    TASpatialStats ss = ta_spatial_compute(pts, 4);
    CHECK(fabs(ss.mean_x - 5.0) < EPS);
    CHECK(fabs(ss.mean_y - 5.0) < EPS);
    int* knn = ta_spatial_k_nearest(pts, 4, 0, 2);
    CHECK(knn != NULL);
    free(knn);
    PASS();
}

static void test_vcg_payments(void) {
    TEST("vcg_payments");
    TAAssignmentMatrix* cost = ta_matrix_create(2, 2, true);
    ta_matrix_set(cost, 0, 0, 2.0); ta_matrix_set(cost, 0, 1, 5.0);
    ta_matrix_set(cost, 1, 0, 4.0); ta_matrix_set(cost, 1, 1, 3.0);
    int assign[] = {0, 1};
    double* payments = ta_vcg_compute_payments(cost, assign, 2, 2);
    CHECK(payments != NULL);
    CHECK(payments[0] >= 0.0);
    CHECK(payments[1] >= 0.0);
    free(payments);
    ta_matrix_free(cost);
    PASS();
}

int main(void) {
    printf("=== mini-task-allocation Test Suite ===\n\n");
    printf("L1: Core Definitions\n");
    test_task_create();
    test_agent_create();
    test_capability_set();
    printf("\nL2: Core Concepts\n");
    test_coalition();
    test_agent_task_assignment();
    printf("\nL3: Mathematical Structures\n");
    test_assignment_matrix();
    test_matrix_transpose();
    printf("\nL4: Fundamental Theorems\n");
    test_hungarian_algorithm();
    test_stable_matching();
    test_greedy_assignment();
    printf("\nL5: Algorithms\n");
    test_auction_run();
    test_cbba_run();
    test_genetic_algorithm();
    test_simulated_annealing();
    printf("\nL6: Canonical Problems\n");
    test_constraints();
    printf("\nL7: Applications\n");
    test_utility_helpers();
    test_workload_metrics();
    test_performance_metrics();
    test_scheduling();
    printf("\nL8: Advanced Topics\n");
    test_pareto_front();
    test_lp_relaxation();
    printf("\nIntegration Tests\n");
    test_full_allocation_workflow();
    test_spatial_stats();
    test_vcg_payments();
    printf("\n=== Results: %d/%d tests passed ===\n", pass_count, test_count);
    return (pass_count == test_count) ? 0 : 1;
}