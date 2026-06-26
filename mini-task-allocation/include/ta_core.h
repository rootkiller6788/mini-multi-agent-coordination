#ifndef TA_CORE_H
#define TA_CORE_H

#include <stdbool.h>
#include <stddef.h>

/* ============================================================================
 * Task Allocation Core Types and Utilities
 *
 * Based on the foundational works of:
 *   Gerkey & Matarić (Formal Analysis of Task Allocation in MRS, IJRR 2004)
 *   Koenig, Keskinocak, Tovey (Cooperative Task Allocation, AI Magazine 2006)
 *   Shamma (Cooperative Control of Distributed Multi-Agent Systems, 2007)
 *   Wooldridge (An Introduction to MultiAgent Systems, 2009)
 *   Dias et al. (Market-Based Multirobot Coordination: A Survey, 2006)
 * ============================================================================ */

/* --- Task Priority Levels --- */
typedef enum {
    TA_PRIORITY_LOW       = 0,
    TA_PRIORITY_NORMAL    = 1,
    TA_PRIORITY_HIGH      = 2,
    TA_PRIORITY_CRITICAL  = 3,
    TA_PRIORITY_EMERGENCY = 4
} TAPriority;

/* --- Task Status --- */
typedef enum {
    TA_STATUS_PENDING     = 0,
    TA_STATUS_ASSIGNED    = 1,
    TA_STATUS_IN_PROGRESS = 2,
    TA_STATUS_COMPLETED   = 3,
    TA_STATUS_FAILED      = 4,
    TA_STATUS_CANCELLED   = 5
} TATaskStatus;

/* --- Task Type --- */
typedef enum {
    TA_TYPE_SINGLE_AGENT  = 0,
    TA_TYPE_MULTI_AGENT   = 1,
    TA_TYPE_OPTIONAL      = 2,
    TA_TYPE_SEQUENTIAL    = 3,
    TA_TYPE_PARALLEL      = 4
} TATaskType;

/* --- Agent State --- */
typedef enum {
    TA_AGENT_IDLE         = 0,
    TA_AGENT_BUSY         = 1,
    TA_AGENT_OVERLOADED   = 2,
    TA_AGENT_UNAVAILABLE  = 3,
    TA_AGENT_RECHARGING   = 4
} TAAgentState;

/* --- Allocation Strategy --- */
typedef enum {
    TA_STRATEGY_GREEDY    = 0,
    TA_STRATEGY_OPTIMAL   = 1,
    TA_STRATEGY_AUCTION   = 2,
    TA_STRATEGY_CONSENSUS = 3,
    TA_STRATEGY_GENETIC   = 4,
    TA_STRATEGY_THRESHOLD = 5,
    TA_STRATEGY_COALITION = 6
} TAAllocationStrategy;

/* --- 2D Position --- */
typedef struct {
    double x;
    double y;
} TAPosition2D;

/* --- 3D Position --- */
typedef struct {
    double x;
    double y;
    double z;
} TAPosition3D;

/* --- Capability Vector --- */
typedef struct {
    char* name;
    double level;
} TACapability;

typedef struct {
    TACapability* caps;
    int n_caps;
    int capacity;
} TACapabilitySet;

/* --- Task Definition --- */
typedef struct {
    int id;
    char* name;
    TATaskType type;
    TAPriority priority;
    TATaskStatus status;
    double deadline;
    double duration;
    double reward;
    double penalty;
    TAPosition2D location;
    TACapabilitySet requirements;
    int* dependencies;
    int n_dependencies;
    int dependency_capacity;
    double arrival_time;
    double start_time;
    double completion_time;
} TATask;

/* --- Agent Definition --- */
typedef struct {
    int id;
    char* name;
    TAAgentState state;
    TAPosition2D position;
    double speed;
    double energy;
    double energy_capacity;
    double energy_consumption;
    TACapabilitySet capabilities;
    int* assigned_tasks;
    int n_assigned;
    int task_capacity;
    double* task_utilities;
    double total_utility;
    double busy_until;
} TAAgent;

/* --- Allocation Record --- */
typedef struct {
    int task_id;
    int agent_id;
    double utility;
    double cost;
    double timestamp;
    TAAllocationStrategy strategy;
    bool is_committed;
} TAAllocation;

/* --- Coalition --- */
typedef struct {
    int coalition_id;
    int* agent_ids;
    int n_agents;
    int agent_capacity;
    int task_id;
    double coalition_utility;
    double stability_metric;
} TACoalition;

/* --- System Configuration --- */
typedef struct {
    int n_tasks;
    int n_agents;
    int max_iterations;
    double time_step;
    double communication_range;
    bool allow_coalitions;
    bool allow_reallocation;
    bool allow_preemption;
    TAAllocationStrategy default_strategy;
} TASystemConfig;

/* --- Allocation Result --- */
typedef struct {
    TAAllocation* assignments;
    int n_assignments;
    int capacity;
    double total_utility;
    double total_cost;
    int n_unassigned;
    double computation_time;
    int iterations;
} TAAllocationResult;

/* --- Core API --- */

TATask*     ta_task_create(int id, const char* name, TATaskType type, TAPriority priority);
void        ta_task_free(TATask* task);
void        ta_task_set_deadline(TATask* task, double deadline);
void        ta_task_set_duration(TATask* task, double duration);
void        ta_task_set_location(TATask* task, double x, double y);
void        ta_task_set_reward(TATask* task, double reward, double penalty);
void        ta_task_add_requirement(TATask* task, const char* cap_name, double level);
void        ta_task_add_dependency(TATask* task, int depends_on_id);
bool        ta_task_check_requirements(const TATask* task, const TACapabilitySet* caps);
void        ta_task_update_status(TATask* task, TATaskStatus new_status);
void        ta_task_print(const TATask* task);

TAAgent*    ta_agent_create(int id, const char* name, double x, double y, double speed);
void        ta_agent_free(TAAgent* agent);
void        ta_agent_set_energy(TAAgent* agent, double energy, double consumption);
void        ta_agent_add_capability(TAAgent* agent, const char* cap_name, double level);
void        ta_agent_assign_task(TAAgent* agent, int task_id, double utility);
void        ta_agent_remove_task(TAAgent* agent, int task_id);
bool        ta_agent_can_accept(const TAAgent* agent, const TATask* task);
void        ta_agent_move_toward(TAAgent* agent, double target_x, double target_y, double dt);
void        ta_agent_print(const TAAgent* agent);

TACapabilitySet* ta_capset_create(void);
void        ta_capset_free(TACapabilitySet* caps);
void        ta_capset_add(TACapabilitySet* caps, const char* name, double level);
double      ta_capset_get(const TACapabilitySet* caps, const char* name);
bool        ta_capset_satisfies(const TACapabilitySet* available, const TACapabilitySet* required);
void        ta_capset_print(const TACapabilitySet* caps);

TACoalition* ta_coalition_create(int coalition_id, int task_id);
void        ta_coalition_free(TACoalition* coalition);
void        ta_coalition_add_agent(TACoalition* coalition, int agent_id);
bool        ta_coalition_contains(const TACoalition* coalition, int agent_id);
double      ta_coalition_utility_compute(TACoalition* coalition, TAAgent** agents, int n_agents);
void        ta_coalition_print(const TACoalition* coalition);

TASystemConfig ta_config_default(void);
void        ta_config_print(const TASystemConfig* config);

TAAllocationResult* ta_result_create(void);
void        ta_result_free(TAAllocationResult* result);
void        ta_result_add(TAAllocationResult* result, int task_id, int agent_id,
                          double utility, double cost, TAAllocationStrategy strategy);
void        ta_result_print(const TAAllocationResult* result);

void        ta_allocate_execute(TAAllocationResult* result, TATask** tasks, int n_tasks,
                                TAAgent** agents, int n_agents, const TASystemConfig* config);

/* --- Geometry / Utility Helpers --- */

double ta_distance_2d(double x1, double y1, double x2, double y2);
double ta_distance_3d(const TAPosition3D* a, const TAPosition3D* b);
double ta_travel_time(double distance, double speed);
double ta_energy_cost(double distance, double speed, double consumption);
double ta_task_utility(const TAAgent* agent, const TATask* task, double current_time);
double ta_deadline_pressure(const TATask* task, double current_time);
double ta_capability_match_score(const TACapabilitySet* agent_caps, const TACapabilitySet* task_reqs);
double ta_exponential_decay(double x, double lambda);
double ta_sigmoid_utility(double x, double midpoint, double steepness);

#endif /* TA_CORE_H */
