#include "ta_core.h"
#include "ta_assignment.h"
#include "ta_consensus.h"
#include "ta_optimization.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#define PI 3.14159265358979323846
#define INIT_CAP 8

/* ============================================================================
 * Internal Helpers
 * ============================================================================ */

static char* strdup_safe(const char* src) {
    if (!src) return NULL;
    size_t len = strlen(src);
    char* dst = (char*)malloc(len + 1);
    if (dst) memcpy(dst, src, len + 1);
    return dst;
}

/* ============================================================================
 * Task Management
 * ============================================================================ */

TATask* ta_task_create(int id, const char* name, TATaskType type,
                       TAPriority priority) {
    TATask* task = (TATask*)calloc(1, sizeof(TATask));
    if (!task) return NULL;
    task->id = id;
    task->name = strdup_safe(name ? name : "unnamed");
    task->type = type;
    task->priority = priority;
    task->status = TA_STATUS_PENDING;
    task->deadline = 1e9;
    task->duration = 1.0;
    task->reward = 1.0;
    task->penalty = 0.0;
    task->location.x = 0.0;
    task->location.y = 0.0;
    task->requirements.caps = NULL;
    task->requirements.n_caps = 0;
    task->requirements.capacity = 0;
    task->dependencies = NULL;
    task->n_dependencies = 0;
    task->dependency_capacity = 0;
    task->arrival_time = 0.0;
    task->start_time = -1.0;
    task->completion_time = -1.0;
    return task;
}

void ta_task_free(TATask* task) {
    if (!task) return;
    free(task->name);
    if (task->requirements.caps) {
        for (int i = 0; i < task->requirements.n_caps; i++)
            free(task->requirements.caps[i].name);
        free(task->requirements.caps);
    }
    free(task->dependencies);
    free(task);
}

void ta_task_set_deadline(TATask* task, double deadline) {
    if (task) task->deadline = deadline;
}

void ta_task_set_duration(TATask* task, double duration) {
    if (task && duration > 0.0) task->duration = duration;
}

void ta_task_set_location(TATask* task, double x, double y) {
    if (task) { task->location.x = x; task->location.y = y; }
}

void ta_task_set_reward(TATask* task, double reward, double penalty) {
    if (task) { task->reward = reward; task->penalty = penalty; }
}

void ta_task_add_requirement(TATask* task, const char* cap_name, double level) {
    if (!task || !cap_name) return;
    TACapabilitySet* cs = &task->requirements;
    if (cs->n_caps >= cs->capacity) {
        cs->capacity = (cs->capacity == 0) ? INIT_CAP : cs->capacity * 2;
        cs->caps = (TACapability*)realloc(cs->caps,
                                           cs->capacity * sizeof(TACapability));
    }
    cs->caps[cs->n_caps].name = strdup_safe(cap_name);
    cs->caps[cs->n_caps].level = level;
    cs->n_caps++;
}

void ta_task_add_dependency(TATask* task, int depends_on_id) {
    if (!task) return;
    if (task->n_dependencies >= task->dependency_capacity) {
        task->dependency_capacity = (task->dependency_capacity == 0)
            ? INIT_CAP : task->dependency_capacity * 2;
        task->dependencies = (int*)realloc(task->dependencies,
            task->dependency_capacity * sizeof(int));
    }
    task->dependencies[task->n_dependencies++] = depends_on_id;
}

bool ta_task_check_requirements(const TATask* task, const TACapabilitySet* caps) {
    if (!task || !caps) return false;
    if (task->requirements.n_caps == 0) return true;
    return ta_capset_satisfies(caps, &task->requirements);
}

void ta_task_update_status(TATask* task, TATaskStatus new_status) {
    if (!task) return;
    task->status = new_status;
    if (new_status == TA_STATUS_IN_PROGRESS && task->start_time < 0)
        task->start_time = task->arrival_time; /* simplified */
    if (new_status == TA_STATUS_COMPLETED)
        task->completion_time = task->start_time + task->duration;
}

void ta_task_print(const TATask* task) {
    if (!task) { printf("TATask: (null)\n"); return; }
    printf("TATask %d [%s] type=%d priority=%d status=%d\n",
           task->id, task->name, task->type, task->priority, task->status);
    printf("  location=(%.2f, %.2f) deadline=%.2f duration=%.2f\n",
           task->location.x, task->location.y, task->deadline, task->duration);
    printf("  reward=%.2f penalty=%.2f reqs=%d deps=%d\n",
           task->reward, task->penalty,
           task->requirements.n_caps, task->n_dependencies);
}

/* ============================================================================
 * Agent Management
 * ============================================================================ */

TAAgent* ta_agent_create(int id, const char* name, double x, double y,
                          double speed) {
    TAAgent* agent = (TAAgent*)calloc(1, sizeof(TAAgent));
    if (!agent) return NULL;
    agent->id = id;
    agent->name = strdup_safe(name ? name : "agent");
    agent->state = TA_AGENT_IDLE;
    agent->position.x = x;
    agent->position.y = y;
    agent->speed = (speed > 0) ? speed : 1.0;
    agent->energy = 100.0;
    agent->energy_capacity = 100.0;
    agent->energy_consumption = 0.5;
    agent->capabilities.caps = NULL;
    agent->capabilities.n_caps = 0;
    agent->capabilities.capacity = 0;
    agent->assigned_tasks = NULL;
    agent->n_assigned = 0;
    agent->task_capacity = 5;
    agent->task_utilities = NULL;
    agent->total_utility = 0.0;
    agent->busy_until = 0.0;
    return agent;
}

void ta_agent_free(TAAgent* agent) {
    if (!agent) return;
    free(agent->name);
    if (agent->capabilities.caps) {
        for (int i = 0; i < agent->capabilities.n_caps; i++)
            free(agent->capabilities.caps[i].name);
        free(agent->capabilities.caps);
    }
    free(agent->assigned_tasks);
    free(agent->task_utilities);
    free(agent);
}

void ta_agent_set_energy(TAAgent* agent, double energy, double consumption) {
    if (!agent) return;
    agent->energy = energy;
    agent->energy_capacity = energy;
    agent->energy_consumption = consumption;
}

void ta_agent_add_capability(TAAgent* agent, const char* cap_name, double level) {
    if (!agent || !cap_name) return;
    TACapabilitySet* cs = &agent->capabilities;
    if (cs->n_caps >= cs->capacity) {
        cs->capacity = (cs->capacity == 0) ? INIT_CAP : cs->capacity * 2;
        cs->caps = (TACapability*)realloc(cs->caps,
                                           cs->capacity * sizeof(TACapability));
    }
    cs->caps[cs->n_caps].name = strdup_safe(cap_name);
    cs->caps[cs->n_caps].level = level;
    cs->n_caps++;
}

void ta_agent_assign_task(TAAgent* agent, int task_id, double utility) {
    if (!agent) return;
    int n = agent->n_assigned;
    agent->assigned_tasks = (int*)realloc(agent->assigned_tasks,
                                           (n + 1) * sizeof(int));
    agent->task_utilities = (double*)realloc(agent->task_utilities,
                                              (n + 1) * sizeof(double));
    agent->assigned_tasks[n] = task_id;
    agent->task_utilities[n] = utility;
    agent->n_assigned = n + 1;
    agent->total_utility += utility;
    if (agent->n_assigned >= agent->task_capacity)
        agent->state = TA_AGENT_OVERLOADED;
    else
        agent->state = TA_AGENT_BUSY;
}

void ta_agent_remove_task(TAAgent* agent, int task_id) {
    if (!agent) return;
    for (int i = 0; i < agent->n_assigned; i++) {
        if (agent->assigned_tasks[i] == task_id) {
            agent->total_utility -= agent->task_utilities[i];
            for (int j = i; j < agent->n_assigned - 1; j++) {
                agent->assigned_tasks[j] = agent->assigned_tasks[j + 1];
                agent->task_utilities[j] = agent->task_utilities[j + 1];
            }
            agent->n_assigned--;
            if (agent->n_assigned == 0)
                agent->state = TA_AGENT_IDLE;
            else if (agent->n_assigned < agent->task_capacity)
                agent->state = TA_AGENT_BUSY;
            return;
        }
    }
}

bool ta_agent_can_accept(const TAAgent* agent, const TATask* task) {
    if (!agent || !task) return false;
    if (agent->state == TA_AGENT_UNAVAILABLE) return false;
    if (agent->n_assigned >= agent->task_capacity) return false;
    if (agent->energy < agent->energy_consumption * task->duration) return false;
    if (!ta_task_check_requirements(task, &agent->capabilities)) return false;
    return true;
}

void ta_agent_move_toward(TAAgent* agent, double target_x, double target_y,
                           double dt) {
    if (!agent || dt <= 0) return;
    double dx = target_x - agent->position.x;
    double dy = target_y - agent->position.y;
    double dist = sqrt(dx * dx + dy * dy);
    if (dist < 0.01) return; /* Already there */
    double step = agent->speed * dt;
    double ratio = (step < dist) ? step / dist : 1.0;
    agent->position.x += dx * ratio;
    agent->position.y += dy * ratio;
    agent->energy -= agent->energy_consumption * step;
    if (agent->energy < 0) agent->energy = 0;
    if (agent->energy < 1.0) agent->state = TA_AGENT_RECHARGING;
}

void ta_agent_print(const TAAgent* agent) {
    if (!agent) { printf("TAAgent: (null)\n"); return; }
    printf("TAAgent %d [%s] state=%d pos=(%.2f, %.2f) speed=%.2f\n",
           agent->id, agent->name, agent->state,
           agent->position.x, agent->position.y, agent->speed);
    printf("  energy=%.2f/%.2f tasks=%d/%d total_util=%.2f busy_until=%.2f\n",
           agent->energy, agent->energy_capacity,
           agent->n_assigned, agent->task_capacity,
           agent->total_utility, agent->busy_until);
    printf("  capabilities: ");
    for (int i = 0; i < agent->capabilities.n_caps; i++)
        printf("%s=%.2f ", agent->capabilities.caps[i].name,
               agent->capabilities.caps[i].level);
    printf("\n");
}

/* ============================================================================
 * Capability Set Operations
 * ============================================================================ */

TACapabilitySet* ta_capset_create(void) {
    TACapabilitySet* cs = (TACapabilitySet*)calloc(1, sizeof(TACapabilitySet));
    return cs;
}

void ta_capset_free(TACapabilitySet* cs) {
    if (!cs) return;
    for (int i = 0; i < cs->n_caps; i++)
        free(cs->caps[i].name);
    free(cs->caps);
    free(cs);
}

void ta_capset_add(TACapabilitySet* cs, const char* name, double level) {
    if (!cs || !name) return;
    if (cs->n_caps >= cs->capacity) {
        cs->capacity = (cs->capacity == 0) ? INIT_CAP : cs->capacity * 2;
        cs->caps = (TACapability*)realloc(cs->caps,
                                           cs->capacity * sizeof(TACapability));
    }
    cs->caps[cs->n_caps].name = strdup_safe(name);
    cs->caps[cs->n_caps].level = level;
    cs->n_caps++;
}

double ta_capset_get(const TACapabilitySet* cs, const char* name) {
    if (!cs || !name) return 0.0;
    for (int i = 0; i < cs->n_caps; i++) {
        if (strcmp(cs->caps[i].name, name) == 0)
            return cs->caps[i].level;
    }
    return 0.0;
}

bool ta_capset_satisfies(const TACapabilitySet* available,
                          const TACapabilitySet* required) {
    if (!available || !required) return false;
    for (int r = 0; r < required->n_caps; r++) {
        bool found = false;
        for (int a = 0; a < available->n_caps; a++) {
            if (strcmp(required->caps[r].name, available->caps[a].name) == 0) {
                if (available->caps[a].level >= required->caps[r].level) {
                    found = true;
                    break;
                }
            }
        }
        if (!found) return false;
    }
    return true;
}

void ta_capset_print(const TACapabilitySet* cs) {
    if (!cs) { printf("CapabilitySet: (null)\n"); return; }
    printf("CapabilitySet (%d capabilities):\n", cs->n_caps);
    for (int i = 0; i < cs->n_caps; i++)
        printf("  %s: %.2f\n", cs->caps[i].name, cs->caps[i].level);
}

/* ============================================================================
 * Coalition Management
 * ============================================================================ */

TACoalition* ta_coalition_create(int coalition_id, int task_id) {
    TACoalition* coalition = (TACoalition*)calloc(1, sizeof(TACoalition));
    if (!coalition) return NULL;
    coalition->coalition_id = coalition_id;
    coalition->task_id = task_id;
    coalition->agent_ids = NULL;
    coalition->n_agents = 0;
    coalition->agent_capacity = 0;
    coalition->coalition_utility = 0.0;
    coalition->stability_metric = 0.0;
    return coalition;
}

void ta_coalition_free(TACoalition* coalition) {
    if (!coalition) return;
    free(coalition->agent_ids);
    free(coalition);
}

void ta_coalition_add_agent(TACoalition* coalition, int agent_id) {
    if (!coalition) return;
    if (coalition->n_agents >= coalition->agent_capacity) {
        coalition->agent_capacity = (coalition->agent_capacity == 0)
            ? INIT_CAP : coalition->agent_capacity * 2;
        coalition->agent_ids = (int*)realloc(coalition->agent_ids,
            coalition->agent_capacity * sizeof(int));
    }
    coalition->agent_ids[coalition->n_agents++] = agent_id;
}

bool ta_coalition_contains(const TACoalition* coalition, int agent_id) {
    if (!coalition) return false;
    for (int i = 0; i < coalition->n_agents; i++)
        if (coalition->agent_ids[i] == agent_id) return true;
    return false;
}

double ta_coalition_utility_compute(TACoalition* coalition,
                                     TAAgent** agents, int n_agents) {
    if (!coalition || !agents) return 0.0;
    double util = 0.0;
    for (int i = 0; i < coalition->n_agents; i++) {
        int aid = coalition->agent_ids[i];
        for (int j = 0; j < n_agents; j++) {
            if (agents[j]->id == aid) {
                util += agents[j]->total_utility;
                break;
            }
        }
    }
    /* Stability metric: how much better this coalition is than alternatives */
    coalition->coalition_utility = util;
    coalition->stability_metric = (coalition->n_agents > 1)
        ? util / coalition->n_agents : util;
    return util;
}

void ta_coalition_print(const TACoalition* coalition) {
    if (!coalition) { printf("Coalition: (null)\n"); return; }
    printf("Coalition %d for task %d: %d agents, utility=%.2f, stability=%.4f\n",
           coalition->coalition_id, coalition->task_id,
           coalition->n_agents, coalition->coalition_utility,
           coalition->stability_metric);
    printf("  agents: [");
    for (int i = 0; i < coalition->n_agents; i++)
        printf("%d%s", coalition->agent_ids[i],
               (i < coalition->n_agents - 1) ? ", " : "");
    printf("]\n");
}

/* ============================================================================
 * System Configuration
 * ============================================================================ */

TASystemConfig ta_config_default(void) {
    TASystemConfig config;
    config.n_tasks = 0;
    config.n_agents = 0;
    config.max_iterations = 100;
    config.time_step = 0.1;
    config.communication_range = 50.0;
    config.allow_coalitions = false;
    config.allow_reallocation = true;
    config.allow_preemption = false;
    config.default_strategy = TA_STRATEGY_GREEDY;
    return config;
}

void ta_config_print(const TASystemConfig* config) {
    if (!config) return;
    printf("TASystemConfig: tasks=%d agents=%d iter=%d dt=%.2f\n",
           config->n_tasks, config->n_agents,
           config->max_iterations, config->time_step);
    printf("  comm_range=%.2f coalitions=%d realloc=%d preempt=%d strategy=%d\n",
           config->communication_range, config->allow_coalitions,
           config->allow_reallocation, config->allow_preemption,
           config->default_strategy);
}

/* ============================================================================
 * Allocation Result Management
 * ============================================================================ */

TAAllocationResult* ta_result_create(void) {
    TAAllocationResult* result = (TAAllocationResult*)calloc(1, sizeof(TAAllocationResult));
    if (!result) return NULL;
    result->assignments = NULL;
    result->n_assignments = 0;
    result->capacity = 0;
    result->total_utility = 0.0;
    result->total_cost = 0.0;
    result->n_unassigned = 0;
    result->computation_time = 0.0;
    result->iterations = 0;
    return result;
}

void ta_result_free(TAAllocationResult* result) {
    if (!result) return;
    free(result->assignments);
    free(result);
}

void ta_result_add(TAAllocationResult* result, int task_id, int agent_id,
                   double utility, double cost, TAAllocationStrategy strategy) {
    if (!result) return;
    if (result->n_assignments >= result->capacity) {
        result->capacity = (result->capacity == 0)
            ? INIT_CAP : result->capacity * 2;
        result->assignments = (TAAllocation*)realloc(result->assignments,
            result->capacity * sizeof(TAAllocation));
    }
    TAAllocation* a = &result->assignments[result->n_assignments++];
    a->task_id = task_id;
    a->agent_id = agent_id;
    a->utility = utility;
    a->cost = cost;
    a->timestamp = 0.0;
    a->strategy = strategy;
    a->is_committed = false;
    result->total_utility += utility;
    result->total_cost += cost;
}

void ta_result_print(const TAAllocationResult* result) {
    if (!result) { printf("TAAllocationResult: (null)\n"); return; }
    printf("=== Allocation Result: %d assignments ===\n", result->n_assignments);
    printf("  total_utility=%.2f total_cost=%.2f unassigned=%d\n",
           result->total_utility, result->total_cost, result->n_unassigned);
    printf("  computation_time=%.4f iterations=%d\n",
           result->computation_time, result->iterations);
    for (int i = 0; i < result->n_assignments; i++) {
        TAAllocation* a = &result->assignments[i];
        printf("  T%d -> A%d util=%.2f cost=%.2f strategy=%d committed=%d\n",
               a->task_id, a->agent_id, a->utility, a->cost,
               a->strategy, a->is_committed);
    }
}

/* ============================================================================
 * Allocation Lifecycle
 * ============================================================================ */

void ta_allocate_execute(TAAllocationResult* result,
                          TATask** tasks, int n_tasks,
                          TAAgent** agents, int n_agents,
                          const TASystemConfig* config) {
    if (!result || !tasks || !agents || !config) return;

    /* Compute utility matrix */
    TAAssignmentMatrix* mat = ta_matrix_create(n_tasks, n_agents, false);
    if (!mat) return;
    ta_matrix_fill_utility(mat, tasks, n_tasks, agents, n_agents, 0.0);

    /* Determine strategy */
    TAAllocationStrategy strategy = config->default_strategy;
    int* assignment = (int*)malloc(n_tasks * sizeof(int));
    for (int i = 0; i < n_tasks; i++) assignment[i] = -1;

    switch (strategy) {
        case TA_STRATEGY_GREEDY:
            result->n_assignments = ta_greedy_assign(mat, &assignment);
            result->iterations = 1;
            break;
        case TA_STRATEGY_OPTIMAL: {
            TAHungarianState* hs = ta_hungarian_create(n_tasks, n_agents);
            if (hs) {
                result->n_assignments = ta_hungarian_solve(hs, mat, &assignment);
                ta_hungarian_free(hs);
                result->iterations = 1;
            }
            break;
        }
        case TA_STRATEGY_CONSENSUS: {
            TACBBAParams cbba_params = ta_cbba_params_default();
            TACBBAState* cbba = ta_cbba_create(n_agents, n_tasks, &cbba_params);
            if (cbba) {
                ta_cbba_run(cbba, tasks, n_tasks, agents, n_agents);
                int* cbba_assign = ta_cbba_get_assignment(cbba);
                if (cbba_assign) {
                    for (int t = 0; t < n_tasks; t++) {
                        if (cbba_assign[t] >= 0) {
                            assignment[t] = cbba_assign[t];
                            result->n_assignments++;
                        }
                    }
                }
                result->iterations = cbba->current_iteration;
                ta_cbba_free(cbba);
            }
            break;
        }
        case TA_STRATEGY_GENETIC: {
            TAGAPopulation* ga = ta_ga_create(100, n_tasks, n_agents, 0.05, 0.8);
            if (ga) {
                ta_ga_run(ga, 200, mat, NULL, tasks, n_tasks);
                int* best = ta_ga_get_best(ga);
                if (best) {
                    for (int t = 0; t < n_tasks; t++) {
                        assignment[t] = best[t];
                        if (best[t] >= 0) result->n_assignments++;
                    }
                }
                result->iterations = ga->generations;
                ta_ga_free(ga);
            }
            break;
        }
        default:
            result->n_assignments = ta_greedy_assign(mat, &assignment);
            result->iterations = 1;
            break;
    }

    /* Record assignments */
    for (int t = 0; t < n_tasks; t++) {
        if (assignment[t] >= 0 && assignment[t] < n_agents) {
            double util = ta_matrix_get(mat, t, assignment[t]);
            double cost = ta_distance_2d(tasks[t]->location.x, tasks[t]->location.y,
                                         agents[assignment[t]]->position.x,
                                         agents[assignment[t]]->position.y);
            ta_result_add(result, t, assignment[t], util, cost, strategy);
            ta_agent_assign_task(agents[assignment[t]], t, util);
            ta_task_update_status(tasks[t], TA_STATUS_ASSIGNED);
        } else {
            result->n_unassigned++;
        }
    }

    ta_matrix_free(mat);
    free(assignment);
}

/* ============================================================================
 * Geometry / Utility Helpers
 * ============================================================================ */

double ta_distance_2d(double x1, double y1, double x2, double y2) {
    double dx = x1 - x2;
    double dy = y1 - y2;
    return sqrt(dx * dx + dy * dy);
}

double ta_distance_3d(const TAPosition3D* a, const TAPosition3D* b) {
    if (!a || !b) return 0.0;
    double dx = a->x - b->x;
    double dy = a->y - b->y;
    double dz = a->z - b->z;
    return sqrt(dx * dx + dy * dy + dz * dz);
}

double ta_travel_time(double distance, double speed) {
    if (speed <= 0.0) return 1e9;
    return distance / speed;
}

double ta_energy_cost(double distance, double speed, double consumption) {
    if (speed <= 0.0) return 1e9;
    return (distance / speed) * consumption;
}

double ta_task_utility(const TAAgent* agent, const TATask* task,
                       double current_time) {
    if (!agent || !task) return 0.0;
    /* Utility = reward - travel_cost - deadline_penalty + capability_bonus */
    double dist = ta_distance_2d(agent->position.x, agent->position.y,
                                  task->location.x, task->location.y);
    double travel_time = ta_travel_time(dist, agent->speed);
    double travel_cost = ta_energy_cost(dist, agent->speed,
                                         agent->energy_consumption);
    (void)travel_time; /* Used for deadline-aware utility in extended models */
    double deadline_factor = ta_deadline_pressure(task, current_time);
    double cap_match = ta_capability_match_score(&agent->capabilities,
                                                  &task->requirements);
    double utility = task->reward * cap_match
                     - travel_cost
                     - task->penalty * deadline_factor;
    return utility > 0.0 ? utility : 0.0;
}

double ta_deadline_pressure(const TATask* task, double current_time) {
    if (!task) return 0.0;
    if (task->deadline > 1e8) return 0.0;
    double remaining = task->deadline - current_time;
    if (remaining <= 0.0) return 1.0;
    double required = task->duration;
    if (required <= 0.0) return 0.0;
    double ratio = required / remaining;
    return ratio > 1.0 ? 1.0 : ratio;
}

double ta_capability_match_score(const TACapabilitySet* agent_caps,
                                  const TACapabilitySet* task_reqs) {
    if (!agent_caps || !task_reqs) return 0.0;
    if (task_reqs->n_caps == 0) return 1.0;
    double total = 0.0;
    for (int r = 0; r < task_reqs->n_caps; r++) {
        double req_level = task_reqs->caps[r].level;
        double agent_level = ta_capset_get(agent_caps, task_reqs->caps[r].name);
        if (agent_level >= req_level)
            total += 1.0;
        else
            total += agent_level / req_level;
    }
    return total / task_reqs->n_caps;
}

double ta_exponential_decay(double x, double lambda) {
    return exp(-lambda * x);
}

double ta_sigmoid_utility(double x, double midpoint, double steepness) {
    return 1.0 / (1.0 + exp(-steepness * (x - midpoint)));
}
