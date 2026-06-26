#include "ta_utility.h"
#include "ta_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <float.h>

#define PI 3.14159265358979323846

static double u_rand(void) { return (double)rand() / (double)RAND_MAX; }

/* ===== Spatial Analysis ===== */
/*
 * Compute spatial statistics for a set of 2D points: centroid, variance,
 * covariance, and spread radius. Useful for task/agent clustering analysis.
 *
 * Reference: Cressie (Statistics for Spatial Data, 1993).
 */

TASpatialStats ta_spatial_compute(const TAPosition2D* points, int n) {
  TASpatialStats stats;
  memset(&stats, 0, sizeof(stats));
  stats.n_points = n;
  if (n <= 0) return stats;
  double sx = 0, sy = 0;
  for (int i = 0; i < n; i++) { sx += points[i].x; sy += points[i].y; }
  stats.mean_x = sx / n;
  stats.mean_y = sy / n;
  double vx = 0, vy = 0, cv = 0;
  for (int i = 0; i < n; i++) {
    double dx = points[i].x - stats.mean_x;
    double dy = points[i].y - stats.mean_y;
    vx += dx * dx;
    vy += dy * dy;
    cv += dx * dy;
  }
  stats.var_x = vx / n;
  stats.var_y = vy / n;
  stats.covariance = cv / n;
  double sr_sum = 0;
  for (int i = 0; i < n; i++) {
    double dx = points[i].x - stats.mean_x;
    double dy = points[i].y - stats.mean_y;
    sr_sum += sqrt(dx * dx + dy * dy);
  }
  stats.spread_radius = sr_sum / n;
  return stats;
}

void ta_spatial_print(const TASpatialStats* stats) {
  if (!stats) return;
  printf("SpatialStats: n=%d mean=(%.2f,%.2f) var=(%.4f,%.4f) cov=%.4f radius=%.4f\n",
    stats->n_points, stats->mean_x, stats->mean_y,
    stats->var_x, stats->var_y, stats->covariance, stats->spread_radius);
}

double ta_spatial_centroid_distance(const TASpatialStats* stats, double x, double y) {
  if (!stats || stats->n_points <= 0) return 0.0;
  double dx = x - stats->mean_x;
  double dy = y - stats->mean_y;
  return sqrt(dx * dx + dy * dy);
}

int* ta_spatial_k_nearest(const TAPosition2D* points, int n, int query_idx, int k) {
  if (!points || query_idx < 0 || query_idx >= n || n <= 1 || k <= 0) return NULL;
  if (k > n - 1) k = n - 1;
  int* result = (int*)malloc(k * sizeof(int));
  if (!result) return NULL;
  double* dists = (double*)malloc(n * sizeof(double));
  if (!dists) { free(result); return NULL; }
  for (int i = 0; i < n; i++)
    dists[i] = (i == query_idx) ? DBL_MAX : ta_distance_2d(points[query_idx].x, points[query_idx].y, points[i].x, points[i].y);
  /* Selection sort for k smallest */
  for (int j = 0; j < k; j++) {
    double best_d = DBL_MAX;
    int best_i = -1;
    for (int i = 0; i < n; i++) {
      if (dists[i] < best_d) { best_d = dists[i]; best_i = i; }
    }
    result[j] = best_i;
    if (best_i >= 0) dists[best_i] = DBL_MAX;
  }
  free(dists);
  return result;
}

/* ===== Workload Metrics ===== */
/*
 * Computes agent workload distribution: per-agent load, mean, min, max,
 * standard deviation, Gini coefficient, and Jain's fairness index.
 *
 * Gini: (sum_i sum_j |x_i - x_j|) / (2 n^2 mean)
 * Jain fairness: (sum x)^2 / (n * sum x^2), range [1/n, 1]
 */

TAWorkloadMetrics ta_workload_compute(const TAAgent** agents, int n_agents) {
  TAWorkloadMetrics wm;
  memset(&wm, 0, sizeof(wm));
  wm.n_agents = n_agents;
  if (n_agents <= 0) return wm;
  wm.agent_loads = (double*)malloc(n_agents * sizeof(double));
  if (!wm.agent_loads) return wm;
  double sum_load = 0.0;
  wm.min_load = DBL_MAX;
  wm.max_load = -DBL_MAX;
  for (int i = 0; i < n_agents; i++) {
    double load = agents[i] ? (double)agents[i]->n_assigned / (double)(agents[i]->task_capacity > 0 ? agents[i]->task_capacity : 1) : 0.0;
    wm.agent_loads[i] = load;
    sum_load += load;
    if (load < wm.min_load) wm.min_load = load;
    if (load > wm.max_load) wm.max_load = load;
  }
  wm.mean_load = sum_load / n_agents;
  double ss = 0.0;
  for (int i = 0; i < n_agents; i++) { double d = wm.agent_loads[i] - wm.mean_load; ss += d * d; }
  wm.std_load = sqrt(ss / n_agents);
  /* Gini */
  double gini_sum = 0.0;
  for (int i = 0; i < n_agents; i++)
    for (int j = 0; j < n_agents; j++)
      gini_sum += fabs(wm.agent_loads[i] - wm.agent_loads[j]);
  wm.gini_coefficient = (wm.mean_load > 1e-15) ? gini_sum / (2.0 * n_agents * n_agents * wm.mean_load) : 0.0;
  /* Jain fairness */
  double sum_x = 0.0, sum_x2 = 0.0;
  for (int i = 0; i < n_agents; i++) { sum_x += wm.agent_loads[i]; sum_x2 += wm.agent_loads[i] * wm.agent_loads[i]; }
  wm.fairness_index = (sum_x2 > 1e-15) ? (sum_x * sum_x) / (n_agents * sum_x2) : 1.0;
  return wm;
}

void ta_workload_print(const TAWorkloadMetrics* wm) {
  if (!wm) return;
  printf("Workload: mean=%.4f min=%.4f max=%.4f std=%.4f gini=%.4f fairness=%.4f\n",
    wm->mean_load, wm->min_load, wm->max_load, wm->std_load,
    wm->gini_coefficient, wm->fairness_index);
}

double ta_workload_variance(const TAWorkloadMetrics* wm) {
  if (!wm) return 0.0;
  return wm->std_load * wm->std_load;
}

int ta_workload_least_loaded(const TAWorkloadMetrics* wm) {
  if (!wm || wm->n_agents <= 0) return -1;
  int best = 0;
  for (int i = 1; i < wm->n_agents; i++)
    if (wm->agent_loads[i] < wm->agent_loads[best]) best = i;
  return best;
}

int ta_workload_most_loaded(const TAWorkloadMetrics* wm) {
  if (!wm || wm->n_agents <= 0) return -1;
  int worst = 0;
  for (int i = 1; i < wm->n_agents; i++)
    if (wm->agent_loads[i] > wm->agent_loads[worst]) worst = i;
  return worst;
}

void ta_workload_balance_heuristic(TATask** tasks, int n_tasks, TAAgent** agents, int n_agents, TAAllocationResult* result) {
  if (!tasks || !agents || !result || n_tasks <= 0 || n_agents <= 0) return;
  for (int t = 0; t < n_tasks; t++) {
    if (!tasks[t] || tasks[t]->status != TA_STATUS_PENDING) continue;
    /* Find least-loaded agent that can accept the task */
    int best_a = -1;
    double best_load = DBL_MAX;
    for (int a = 0; a < n_agents; a++) {
      if (!ta_agent_can_accept(agents[a], tasks[t])) continue;
      double load = (double)agents[a]->n_assigned / (double)agents[a]->task_capacity;
      if (load < best_load) { best_load = load; best_a = a; }
    }
    if (best_a >= 0) {
      double utility = ta_task_utility(agents[best_a], tasks[t], 0.0);
      ta_result_add(result, t, best_a, utility, 0.0, TA_STRATEGY_GREEDY);
      ta_agent_assign_task(agents[best_a], t, utility);
      ta_task_update_status(tasks[t], TA_STATUS_ASSIGNED);
    } else {
      result->n_unassigned++;
    }
  }
}

/* ===== Performance Metrics ===== */

TAPerformanceMetrics ta_perf_create(void) {
  TAPerformanceMetrics pm;
  memset(&pm, 0, sizeof(pm));
  return pm;
}

void ta_perf_record_assignment(TAPerformanceMetrics* pm, double utility, double response_time) {
  if (!pm) return;
  pm->total_utility += utility;
  pm->n_tasks_assigned++;
  pm->n_tasks_total++;
  pm->assignment_rate = (double)pm->n_tasks_assigned / (double)pm->n_tasks_total;
  pm->avg_response_time = (pm->avg_response_time * (pm->n_tasks_assigned - 1) + response_time) / pm->n_tasks_assigned;
  if (response_time > pm->max_response_time) pm->max_response_time = response_time;
}

void ta_perf_record_completion(TAPerformanceMetrics* pm, bool success, bool on_time) {
  if (!pm) return;
  if (success) pm->n_tasks_completed++;
  else pm->n_tasks_failed++;
  if (on_time && success) pm->deadline_met_rate = (double)(pm->n_tasks_completed) / (double)(pm->n_tasks_total > 0 ? pm->n_tasks_total : 1);
}

void ta_perf_record_communication(TAPerformanceMetrics* pm, int messages) {
  if (!pm) return;
  pm->communication_overhead += (double)messages;
}

void ta_perf_record_energy(TAPerformanceMetrics* pm, double energy_used) {
  if (!pm) return;
  if (pm->total_utility > 0) pm->energy_efficiency = pm->total_utility / energy_used;
}

void ta_perf_print(const TAPerformanceMetrics* pm) {
  if (!pm) return;
  printf("=== Performance Metrics ===\n");
  printf("  total_utility=%.4f avg_util/task=%.4f avg_util/agent=%.4f\n",
    pm->total_utility,
    pm->n_tasks_total > 0 ? pm->total_utility / pm->n_tasks_total : 0.0,
    pm->avg_utility_per_agent);
  printf("  assignment_rate=%.4f avg_resp=%.4f max_resp=%.4f\n",
    pm->assignment_rate, pm->avg_response_time, pm->max_response_time);
  printf("  comm_overhead=%.0f energy_eff=%.4f deadline_met=%.4f realloc_rate=%.4f\n",
    pm->communication_overhead, pm->energy_efficiency,
    pm->deadline_met_rate, pm->reallocation_rate);
  printf("  completed=%d failed=%d assigned=%d/%d\n",
    pm->n_tasks_completed, pm->n_tasks_failed,
    pm->n_tasks_assigned, pm->n_tasks_total);
}

double ta_perf_overall_score(const TAPerformanceMetrics* pm, const double* weights) {
  if (!pm || !weights) return 0.0;
  /* Composite score from weighted metrics.
     weights[0]=utility, [1]=assignment_rate, [2]=deadline_met_rate,
     [3]=energy_eff, [4]=comm_overhead (negative weight) */
  double score = weights[0] * pm->total_utility
               + weights[1] * pm->assignment_rate * 100.0
               + weights[2] * pm->deadline_met_rate * 100.0
               + weights[3] * pm->energy_efficiency * 100.0
               - weights[4] * pm->communication_overhead * 0.01;
  return score;
}

/* ===== Statistical Helpers ===== */

double ta_mean(const double* data, int n) {
  if (!data || n <= 0) return 0.0;
  double s = 0.0;
  for (int i = 0; i < n; i++) s += data[i];
  return s / n;
}

double ta_variance(const double* data, int n, double mean) {
  if (!data || n <= 1) return 0.0;
  double s = 0.0;
  for (int i = 0; i < n; i++) { double d = data[i] - mean; s += d * d; }
  return s / n;
}

double ta_stddev(const double* data, int n, double mean) {
  return sqrt(ta_variance(data, n, mean));
}

double ta_median(double* data, int n) {
  if (!data || n <= 0) return 0.0;
  ta_sort_double(data, n);
  if (n % 2 == 1) return data[n / 2];
  return (data[n / 2 - 1] + data[n / 2]) / 2.0;
}

void ta_sort_double(double* data, int n) {
  if (!data || n <= 1) return;
  /* Insertion sort for small n, fallback to simple bubble */
  for (int i = 1; i < n; i++) {
    double key = data[i];
    int j = i - 1;
    while (j >= 0 && data[j] > key) { data[j + 1] = data[j]; j--; }
    data[j + 1] = key;
  }
}

double ta_gini_coefficient(const double* data, int n) {
  if (!data || n <= 0) return 0.0;
  double* sorted = (double*)malloc(n * sizeof(double));
  if (!sorted) return 0.0;
  memcpy(sorted, data, n * sizeof(double));
  ta_sort_double(sorted, n);
  double sum = 0.0;
  for (int i = 0; i < n; i++) sum += sorted[i];
  if (sum < 1e-15) { free(sorted); return 0.0; }
  double cum = 0.0, gini = 0.0;
  for (int i = 0; i < n; i++) {
    cum += sorted[i];
    gini += (double)(i + 1) / n - cum / sum;
  }
  gini = 2.0 * gini / n;
  free(sorted);
  return gini;
}

double ta_jain_fairness(const double* data, int n) {
  if (!data || n <= 0) return 1.0;
  double sum = 0.0, sum_sq = 0.0;
  for (int i = 0; i < n; i++) { sum += data[i]; sum_sq += data[i] * data[i]; }
  if (sum_sq < 1e-15) return 1.0;
  return (sum * sum) / (n * sum_sq);
}

double ta_entropy(const double* probs, int n) {
  if (!probs || n <= 0) return 0.0;
  double h = 0.0;
  for (int i = 0; i < n; i++)
    if (probs[i] > 1e-15) h -= probs[i] * log2(probs[i]);
  return h;
}

double ta_normal_pdf(double x, double mu, double sigma) {
  if (sigma <= 0.0) return 0.0;
  double z = (x - mu) / sigma;
  return exp(-0.5 * z * z) / (sigma * sqrt(2.0 * PI));
}

double ta_uniform_random(double a, double b) {
  return a + u_rand() * (b - a);
}

double ta_euclidean_gradient_norm(const double* grad, int n) {
  if (!grad || n <= 0) return 0.0;
  double s = 0.0;
  for (int i = 0; i < n; i++) s += grad[i] * grad[i];
  return sqrt(s);
}

void ta_softmax(const double* scores, int n, double* out) {
  if (!scores || !out || n <= 0) return;
  double max_s = scores[0];
  for (int i = 1; i < n; i++) if (scores[i] > max_s) max_s = scores[i];
  double sum = 0.0;
  for (int i = 0; i < n; i++) { out[i] = exp(scores[i] - max_s); sum += out[i]; }
  if (sum > 1e-15) for (int i = 0; i < n; i++) out[i] /= sum;
}

double ta_weighted_sum(const double* values, const double* weights, int n) {
  if (!values || !weights || n <= 0) return 0.0;
  double s = 0.0;
  for (int i = 0; i < n; i++) s += values[i] * weights[i];
  return s;
}

int ta_argmax(const double* values, int n) {
  if (!values || n <= 0) return -1;
  int best = 0;
  for (int i = 1; i < n; i++) if (values[i] > values[best]) best = i;
  return best;
}

int ta_argmin(const double* values, int n) {
  if (!values || n <= 0) return -1;
  int best = 0;
  for (int i = 1; i < n; i++) if (values[i] < values[best]) best = i;
  return best;
}

/* ===== Time Windows and Scheduling ===== */

bool ta_time_window_check(double t, double t_min, double t_max) {
  return t >= t_min && t <= t_max;
}

double ta_slack_time(const TATask* task, double current_time) {
  if (!task) return 0.0;
  double remaining = task->deadline - current_time;
  return remaining - task->duration;
}

bool ta_schedule_feasible(const TATask** tasks, int n, const int* ordering, int n_ordered) {
  if (!tasks || !ordering || n_ordered <= 0) return true;
  double current_time = 0.0;
  bool* done = (bool*)calloc(n, sizeof(bool));
  if (!done) return true;
  for (int i = 0; i < n_ordered; i++) {
    int t = ordering[i];
    if (t < 0 || t >= n || !tasks[t]) { free(done); return false; }
    if (done[t]) { free(done); return false; }
    done[t] = true;
    /* Check dependencies */
    for (int d = 0; d < tasks[t]->n_dependencies; d++) {
      int dep = tasks[t]->dependencies[d];
      if (dep >= 0 && dep < n && !done[dep]) { free(done); return false; }
    }
    current_time += tasks[t]->duration;
    if (current_time > tasks[t]->deadline) { free(done); return false; }
  }
  free(done);
  return true;
}

int* ta_earliest_deadline_first(TATask** tasks, int n) {
  if (!tasks || n <= 0) return NULL;
  int* ordering = (int*)malloc(n * sizeof(int));
  if (!ordering) return NULL;
  for (int i = 0; i < n; i++) ordering[i] = i;
  /* Sort by deadline ascending */
  for (int i = 0; i < n - 1; i++) {
    for (int j = i + 1; j < n; j++) {
      if (tasks[ordering[j]] && tasks[ordering[i]]) {
        if (tasks[ordering[j]]->deadline < tasks[ordering[i]]->deadline) {
          int tmp = ordering[i]; ordering[i] = ordering[j]; ordering[j] = tmp;
        }
      }
    }
  }
  return ordering;
}

double ta_makespan(const TATask** tasks, int n, const int* ordering) {
  if (!tasks || !ordering || n <= 0) return 0.0;
  double total = 0.0;
  for (int i = 0; i < n; i++) {
    int t = ordering[i];
    if (t >= 0 && t < n && tasks[t]) total += tasks[t]->duration;
  }
  return total;
}