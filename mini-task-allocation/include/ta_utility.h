#ifndef TA_UTILITY_H
#define TA_UTILITY_H

#include "ta_core.h"

/* ============================================================================
 * Utility Functions for Task Allocation
 *
 * Covers:
 *   - Agent-task affinity metrics
 *   - Workload balancing
 *   - Spatial statistics
 *   - Performance metrics
 *   - Statistical/ML helpers used in allocation decisions
 * ============================================================================ */

/* --- Distribution of tasks and agents --- */
typedef struct {
    double mean_x;           /* Mean x position */
    double mean_y;           /* Mean y position */
    double var_x;            /* Variance in x */
    double var_y;            /* Variance in y */
    double covariance;       /* xy covariance */
    double spread_radius;    /* Average distance from centroid */
    int n_points;            /* Number of points */
} TASpatialStats;

/* --- Workload Metrics --- */
typedef struct {
    double* agent_loads;     /* load[a] = utilization of agent a */
    double mean_load;        /* Mean load across agents */
    double min_load;         /* Minimum load */
    double max_load;         /* Maximum load */
    double std_load;         /* Standard deviation of load */
    double gini_coefficient; /* Inequality measure (0=uniform, 1=max inequality) */
    double fairness_index;   /* Jain's fairness: (Σx)²/(n·Σx²) */
    int n_agents;
} TAWorkloadMetrics;

/* --- Allocation Performance Metrics --- */
typedef struct {
    double total_utility;
    double avg_utility_per_task;
    double avg_utility_per_agent;
    double assignment_rate;    /* Fraction of tasks assigned */
    double avg_response_time;  /* Time from arrival to assignment */
    double max_response_time;
    double communication_overhead; /* Messages exchanged */
    double energy_efficiency;  /* Utility per unit energy */
    double deadline_met_rate;  /* Fraction of tasks completed by deadline */
    double reallocation_rate;  /* Fraction of tasks reallocated */
    int n_tasks_total;
    int n_tasks_assigned;
    int n_tasks_completed;
    int n_tasks_failed;
} TAPerformanceMetrics;

/* ============================================================================
 * Spatial Analysis API
 * ============================================================================ */

TASpatialStats ta_spatial_compute(const TAPosition2D* points, int n);
void        ta_spatial_print(const TASpatialStats* stats);
double      ta_spatial_centroid_distance(const TASpatialStats* stats,
                                          double x, double y);
int*        ta_spatial_k_nearest(const TAPosition2D* points, int n,
                                  int query_idx, int k);

/* ============================================================================
 * Workload API
 * ============================================================================ */

TAWorkloadMetrics ta_workload_compute(const TAAgent** agents, int n_agents);
void        ta_workload_print(const TAWorkloadMetrics* wm);
double      ta_workload_variance(const TAWorkloadMetrics* wm);
int         ta_workload_least_loaded(const TAWorkloadMetrics* wm);
int         ta_workload_most_loaded(const TAWorkloadMetrics* wm);
void        ta_workload_balance_heuristic(TATask** tasks, int n_tasks,
                                          TAAgent** agents, int n_agents,
                                          TAAllocationResult* result);

/* ============================================================================
 * Performance Metrics API
 * ============================================================================ */

TAPerformanceMetrics ta_perf_create(void);
void        ta_perf_record_assignment(TAPerformanceMetrics* pm,
                                      double utility, double response_time);
void        ta_perf_record_completion(TAPerformanceMetrics* pm, bool success,
                                      bool on_time);
void        ta_perf_record_communication(TAPerformanceMetrics* pm, int messages);
void        ta_perf_record_energy(TAPerformanceMetrics* pm, double energy_used);
void        ta_perf_print(const TAPerformanceMetrics* pm);
double      ta_perf_overall_score(const TAPerformanceMetrics* pm,
                                  const double* weights);

/* ============================================================================
 * Statistical & Learning Helpers
 * ============================================================================ */

double      ta_mean(const double* data, int n);
double      ta_variance(const double* data, int n, double mean);
double      ta_stddev(const double* data, int n, double mean);
double      ta_median(double* data, int n);
void        ta_sort_double(double* data, int n);
double      ta_gini_coefficient(const double* data, int n);
double      ta_jain_fairness(const double* data, int n);
double      ta_entropy(const double* probs, int n);
double      ta_normal_pdf(double x, double mu, double sigma);
double      ta_uniform_random(double a, double b);
double      ta_euclidean_gradient_norm(const double* grad, int n);
void        ta_softmax(const double* scores, int n, double* out);
double      ta_weighted_sum(const double* values, const double* weights, int n);
int         ta_argmax(const double* values, int n);
int         ta_argmin(const double* values, int n);

/* ============================================================================
 * Time Windows and Scheduling Helpers
 * ============================================================================ */

bool        ta_time_window_check(double t, double t_min, double t_max);
double      ta_slack_time(const TATask* task, double current_time);
bool        ta_schedule_feasible(const TATask** tasks, int n,
                                 const int* ordering, int n_ordered);
int*        ta_earliest_deadline_first(TATask** tasks, int n);
double      ta_makespan(const TATask** tasks, int n, const int* ordering);

#endif /* TA_UTILITY_H */
