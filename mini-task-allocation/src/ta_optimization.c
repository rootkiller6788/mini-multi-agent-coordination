#include "ta_optimization.h"
#include "ta_core.h"
#include "ta_assignment.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <float.h>

static double u_rand(void) { return (double)rand() / (double)RAND_MAX; }

/* ===== Constraint Set ===== */

TAConstraintSet* ta_constraint_set_create(void) {
  TAConstraintSet* cs = (TAConstraintSet*)calloc(1, sizeof(TAConstraintSet));
  return cs;
}

void ta_constraint_set_free(TAConstraintSet* cs) {
  if (!cs) return;
  free(cs->constraints);
  free(cs);
}

static void constraint_grow(TAConstraintSet* cs) {
  if (cs->n_constraints >= cs->capacity) {
    cs->capacity = (cs->capacity == 0) ? 8 : cs->capacity * 2;
    cs->constraints = (TAConstraint*)realloc(cs->constraints,
        cs->capacity * sizeof(TAConstraint));
  }
}

void ta_constraint_add_mutex(TAConstraintSet* cs, int ta, int tb) {
  if (!cs) return;
  constraint_grow(cs);
  TAConstraint* c = &cs->constraints[cs->n_constraints++];
  c->type = TA_CONSTRAINT_MUTUAL_EXCLUSION;
  c->task_a = ta; c->task_b = tb;
  c->agent_id = -1; c->param1 = 0.0; c->param2 = 0.0;
}

void ta_constraint_add_ordering(TAConstraintSet* cs, int before, int after) {
  if (!cs) return;
  constraint_grow(cs);
  TAConstraint* c = &cs->constraints[cs->n_constraints++];
  c->type = TA_CONSTRAINT_ORDERING;
  c->task_a = before; c->task_b = after;
  c->agent_id = -1; c->param1 = 0.0; c->param2 = 0.0;
}

void ta_constraint_add_time_window(TAConstraintSet* cs, int tid, double tmin, double tmax) {
  if (!cs) return;
  constraint_grow(cs);
  TAConstraint* c = &cs->constraints[cs->n_constraints++];
  c->type = TA_CONSTRAINT_TIME_WINDOW;
  c->task_a = tid; c->task_b = -1;
  c->agent_id = -1; c->param1 = tmin; c->param2 = tmax;
}

bool ta_constraint_check(const TAConstraintSet* cs, const int* assign, int n, TATask** tasks, int nt) {
  if (!cs || !assign) return true;
  for (int i = 0; i < cs->n_constraints; i++) {
    TAConstraint* c = &cs->constraints[i];
    if (c->type == TA_CONSTRAINT_MUTUAL_EXCLUSION) {
      if (c->task_a < n && c->task_b < n && assign[c->task_a] >= 0 && assign[c->task_b] >= 0 && assign[c->task_a] == assign[c->task_b])
        return false;
    } else if (c->type == TA_CONSTRAINT_ORDERING) {
      if (c->task_a < n && c->task_b < n && assign[c->task_a] >= 0 && assign[c->task_b] >= 0 && assign[c->task_a] > assign[c->task_b])
        return false;
    } else if (c->type == TA_CONSTRAINT_TIME_WINDOW) {
      if (c->task_a < nt && tasks && tasks[c->task_a]) {
        double tv = tasks[c->task_a]->arrival_time;
        if (tv < c->param1 || tv > c->param2) return false;
      }
    }
  }
  return true;
}

void ta_constraint_print(const TAConstraintSet* cs) {
  if (!cs) return;
  printf("ConstraintSet (%d constraints):\n", cs->n_constraints);
  for (int i = 0; i < cs->n_constraints; i++)
    printf("  [%d] type=%d A=%d B=%d\n", i, cs->constraints[i].type, cs->constraints[i].task_a, cs->constraints[i].task_b);
}

/* ===== Genetic Algorithm for Task Allocation ===== */
/*
 * Encoding: chromosome[t] = agent assigned to task t.
 * Fitness: total utility minus constraint penalties.
 * Selection: tournament selection (k=3).
 * Crossover: uniform crossover.
 * Mutation: random agent reassignment per locus.
 *
 * Reference: Holland (1975), Goldberg (1989).
 */

TAGAPopulation* ta_ga_create(int pop_size, int n_tasks, int n_agents, double mr, double cr) {
  TAGAPopulation* pop = (TAGAPopulation*)calloc(1, sizeof(TAGAPopulation));
  if (!pop) return NULL;
  pop->population_size = pop_size; pop->n_tasks = n_tasks;
  pop->n_agents = n_agents; pop->mutation_rate = mr; pop->crossover_rate = cr;
  pop->generations = 0; pop->current_gen = 0;
  pop->best_fitness = -DBL_MAX; pop->avg_fitness = 0.0;
  pop->individuals = (TAGAIndividual*)calloc(pop_size, sizeof(TAGAIndividual));
  if (!pop->individuals) { free(pop); return NULL; }
  for (int i = 0; i < pop_size; i++) {
    pop->individuals[i].chromosome = (int*)malloc(n_tasks * sizeof(int));
    pop->individuals[i].n_tasks = n_tasks;
    if (!pop->individuals[i].chromosome) {
      for (int j = 0; j < i; j++) free(pop->individuals[j].chromosome);
      free(pop->individuals); free(pop); return NULL;
    }
  }
  pop->best_ever.chromosome = (int*)malloc(n_tasks * sizeof(int));
  pop->best_ever.fitness = -DBL_MAX;
  pop->best_ever.n_tasks = n_tasks;
  pop->fitness_history = NULL; pop->history_len = 0;
  return pop;
}

void ta_ga_free(TAGAPopulation* pop) {
  if (!pop) return;
  for (int i = 0; i < pop->population_size; i++) free(pop->individuals[i].chromosome);
  free(pop->individuals); free(pop->best_ever.chromosome);
  free(pop->fitness_history); free(pop);
}

void ta_ga_initialize(TAGAPopulation* pop) {
  if (!pop) return;
  for (int i = 0; i < pop->population_size; i++)
    for (int t = 0; t < pop->n_tasks; t++)
      pop->individuals[i].chromosome[t] = rand() % pop->n_agents;
}

void ta_ga_evaluate(TAGAPopulation* pop, const TAAssignmentMatrix* cost, const TAConstraintSet* cs, TATask** tasks, int n_tasks) {
  if (!pop || !cost) return;
  double total = 0.0;
  for (int i = 0; i < pop->population_size; i++) {
    TAGAIndividual* ind = &pop->individuals[i];
    double fit = 0.0;
    for (int t = 0; t < pop->n_tasks; t++) {
      int ag = ind->chromosome[t];
      if (ag >= 0 && ag < cost->cols) {
        double v = ta_matrix_get(cost, t, ag);
        fit += cost->is_cost ? -v : v;
      }
    }
    if (cs && !ta_constraint_check(cs, ind->chromosome, pop->n_tasks, tasks, n_tasks))
      fit *= 0.1;
    ind->fitness = fit; total += fit;
    if (fit > pop->best_fitness) pop->best_fitness = fit;
    if (fit > pop->best_ever.fitness) {
      pop->best_ever.fitness = fit;
      memcpy(pop->best_ever.chromosome, ind->chromosome, pop->n_tasks * sizeof(int));
    }
  }
  pop->avg_fitness = total / pop->population_size;
  pop->fitness_history = (double*)realloc(pop->fitness_history, (pop->history_len + 1) * sizeof(double));
  pop->fitness_history[pop->history_len++] = pop->best_fitness;
}

void ta_ga_select_parents(const TAGAPopulation* pop, int* p1, int* p2) {
  if (!pop || !p1 || !p2) return;
  int k = 3, best1 = -1, best2 = -1;
  double f1 = -DBL_MAX, f2 = -DBL_MAX;
  for (int i = 0; i < k; i++) {
    int idx = rand() % pop->population_size;
    double f = pop->individuals[idx].fitness;
    if (f > f1) { f2 = f1; best2 = best1; f1 = f; best1 = idx; }
    else if (f > f2) { f2 = f; best2 = idx; }
  }
  *p1 = (best1 >= 0) ? best1 : 0;
  *p2 = (best2 >= 0 && best2 != *p1) ? best2 : (*p1 + 1) % pop->population_size;
}

void ta_ga_crossover(const TAGAIndividual* pa, const TAGAIndividual* pb, TAGAIndividual* ca, TAGAIndividual* cb) {
  if (!pa || !pb || !ca || !cb) return;
  int n = pa->n_tasks;
  for (int t = 0; t < n; t++) {
    if (u_rand() < 0.5) {
      ca->chromosome[t] = pa->chromosome[t];
      cb->chromosome[t] = pb->chromosome[t];
    } else {
      ca->chromosome[t] = pb->chromosome[t];
      cb->chromosome[t] = pa->chromosome[t];
    }
  }
}

void ta_ga_mutate(TAGAIndividual* ind, int n_agents, double mr) {
  if (!ind) return;
  for (int t = 0; t < ind->n_tasks; t++)
    if (u_rand() < mr) ind->chromosome[t] = rand() % n_agents;
}

void ta_ga_next_generation(TAGAPopulation* pop, const TAAssignmentMatrix* cost, const TAConstraintSet* cs, TATask** tasks, int n_tasks) {
  if (!pop) return;
  int n = pop->population_size;
  TAGAIndividual* np = (TAGAIndividual*)calloc(n, sizeof(TAGAIndividual));
  if (!np) return;
  for (int i = 0; i < n; i++) {
    np[i].chromosome = (int*)malloc(pop->n_tasks * sizeof(int));
    np[i].n_tasks = pop->n_tasks;
    if (!np[i].chromosome) { for (int j=0;j<i;j++) free(np[j].chromosome); free(np); return; }
  }
  memcpy(np[0].chromosome, pop->best_ever.chromosome, pop->n_tasks * sizeof(int));
  for (int i = 1; i < n; i += 2) {
    int p1, p2; ta_ga_select_parents(pop, &p1, &p2);
    if (u_rand() < pop->crossover_rate)
      ta_ga_crossover(&pop->individuals[p1], &pop->individuals[p2], &np[i], (i+1<n)?&np[i+1]:&np[i]);
    else {
      memcpy(np[i].chromosome, pop->individuals[p1].chromosome, pop->n_tasks * sizeof(int));
      if (i+1<n) memcpy(np[i+1].chromosome, pop->individuals[p2].chromosome, pop->n_tasks * sizeof(int));
    }
    ta_ga_mutate(&np[i], pop->n_agents, pop->mutation_rate);
    if (i+1<n) ta_ga_mutate(&np[i+1], pop->n_agents, pop->mutation_rate);
  }
  for (int i = 0; i < n; i++) free(pop->individuals[i].chromosome);
  free(pop->individuals); pop->individuals = np; pop->current_gen++;
  ta_ga_evaluate(pop, cost, cs, tasks, n_tasks);
}

void ta_ga_run(TAGAPopulation* pop, int gens, const TAAssignmentMatrix* cost, const TAConstraintSet* cs, TATask** tasks, int n_tasks) {
  if (!pop) return;
  ta_ga_initialize(pop); ta_ga_evaluate(pop, cost, cs, tasks, n_tasks);
  pop->generations = gens;
  for (int g = 0; g < gens; g++) ta_ga_next_generation(pop, cost, cs, tasks, n_tasks);
}

int* ta_ga_get_best(const TAGAPopulation* pop) {
  if (!pop) return NULL;
  int* out = (int*)malloc(pop->n_tasks * sizeof(int));
  if (!out) return NULL;
  memcpy(out, pop->best_ever.chromosome, pop->n_tasks * sizeof(int));
  return out;
}

double ta_ga_get_best_fitness(const TAGAPopulation* pop) { return pop ? pop->best_ever.fitness : 0.0; }

void ta_ga_print(const TAGAPopulation* pop) {
  if (!pop) return;
  printf("=== GA: gen=%d/%d pop=%d tasks=%d agents=%d ===\n",
    pop->current_gen, pop->generations, pop->population_size, pop->n_tasks, pop->n_agents);
  printf("  best=%.4f avg=%.4f mr=%.3f cr=%.3f\n",
    pop->best_fitness, pop->avg_fitness, pop->mutation_rate, pop->crossover_rate);
  printf("  best_chrom:");
  for (int t = 0; t < pop->n_tasks && t < 10; t++) printf(" %d", pop->best_ever.chromosome[t]);
  printf("\n");
}

/* ===== Simulated Annealing ===== */
/*
 * Metropolis-Hastings acceptance:
 *   P(accept new) = 1 if delta_E <= 0,  exp (-delta_E / T) otherwise.
 * Geometric cooling: T_{k+1} = alpha * T_k.
 * Reference: Kirkpatrick, Gelatt, Vecchi (Science 1983).
 */

TASAState* ta_sa_create(int nt, int na, double temp, double cool, double tmin, int ipt) {
  TASAState* s = (TASAState*)calloc(1, sizeof(TASAState));
  if (!s) return NULL;
  s->n_tasks = nt; s->n_agents = na;
  s->temperature = temp; s->initial_temp = temp;
  s->cooling_rate = cool; s->min_temperature = tmin;
  s->iterations_per_temp = ipt; s->total_iterations = 0;
  s->current_solution = (int*)malloc(nt * sizeof(int));
  s->best_solution = (int*)malloc(nt * sizeof(int));
  s->current_energy = DBL_MAX; s->best_energy = DBL_MAX;
  if (!s->current_solution || !s->best_solution) { ta_sa_free(s); return NULL; }
  return s;
}

void ta_sa_free(TASAState* s) {
  if (!s) return;
  free(s->current_solution); free(s->best_solution);
  free(s);
}

void ta_sa_initialize(TASAState* s) {
  if (!s) return;
  for (int t = 0; t < s->n_tasks; t++) {
    s->current_solution[t] = rand() % s->n_agents;
    s->best_solution[t] = s->current_solution[t];
  }
  s->temperature = s->initial_temp; s->total_iterations = 0;
}

double ta_sa_energy(const TASAState* s, const TAAssignmentMatrix* cost) {
  if (!s || !cost) return DBL_MAX;
  double e = 0.0;
  for (int t = 0; t < s->n_tasks; t++) {
    int a = s->current_solution[t];
    if (a >= 0 && a < cost->cols) e += ta_matrix_get(cost, t, a);
  }
  return e;
}

void ta_sa_neighbor(const TASAState* s, int* nb) {
  if (!s || !nb) return;
  memcpy(nb, s->current_solution, s->n_tasks * sizeof(int));
  int t = rand() % s->n_tasks;
  int na = rand() % s->n_agents;
  if (s->n_agents > 1) {
    int at = 0;
    while (na == s->current_solution[t] && at++ < 100)
      na = rand() % s->n_agents;
  }
  nb[t] = na;
}

bool ta_sa_accept(double de, double T) {
  if (de <= 0.0) return true;
  if (T < 1e-15) return false;
  return u_rand() < exp(-de / T);
}

void ta_sa_step(TASAState* s, const TAAssignmentMatrix* cost) {
  if (!s || !cost) return;
  for (int i = 0; i < s->iterations_per_temp; i++) {
    int* nb = (int*)malloc(s->n_tasks * sizeof(int));
    if (!nb) continue;
    ta_sa_neighbor(s, nb);
    double nb_e = 0.0;
    for (int t = 0; t < s->n_tasks; t++) nb_e += ta_matrix_get(cost, t, nb[t]);
    double de = nb_e - s->current_energy;
    if (ta_sa_accept(de, s->temperature)) {
      memcpy(s->current_solution, nb, s->n_tasks * sizeof(int));
      s->current_energy = nb_e;
      if (nb_e < s->best_energy) {
        s->best_energy = nb_e;
        memcpy(s->best_solution, nb, s->n_tasks * sizeof(int));
      }
    }
    free(nb); s->total_iterations++;
  }
  s->temperature *= s->cooling_rate;
  if (s->temperature < s->min_temperature) s->temperature = s->min_temperature;
}

void ta_sa_run(TASAState* s, const TAAssignmentMatrix* cost) {
  if (!s || !cost) return;
  ta_sa_initialize(s);
  s->current_energy = ta_sa_energy(s, cost);
  s->best_energy = s->current_energy;
  memcpy(s->best_solution, s->current_solution, s->n_tasks * sizeof(int));
  while (s->temperature > s->min_temperature) ta_sa_step(s, cost);
}

int* ta_sa_get_best(const TASAState* s) {
  if (!s) return NULL;
  int* out = (int*)malloc(s->n_tasks * sizeof(int));
  if (!out) return NULL;
  memcpy(out, s->best_solution, s->n_tasks * sizeof(int));
  return out;
}

void ta_sa_print(const TASAState* s) {
  if (!s) return;
  printf("=== SA: T=%.4f Ebest=%.4f iter=%d ===\n", s->temperature, s->best_energy, s->total_iterations);
}

/* ===== LP Relaxation (Frank-Wolfe) ===== */

TALPRelaxation* ta_lp_create(int n_tasks, int n_agents) {
  TALPRelaxation* lp = (TALPRelaxation*)calloc(1, sizeof(TALPRelaxation));
  if (!lp) return NULL;
  lp->n_tasks = n_tasks; lp->n_agents = n_agents;
  lp->objective = 0.0; lp->feasible = true; lp->iterations = 0;
  lp->x = (double**)malloc(n_tasks * sizeof(double*));
  if (!lp->x) { free(lp); return NULL; }
  for (int i = 0; i < n_tasks; i++) {
    lp->x[i] = (double*)calloc(n_agents, sizeof(double));
    if (!lp->x[i]) {
      for (int j = 0; j < i; j++) free(lp->x[j]);
      free(lp->x); free(lp); return NULL;
    }
  }
  return lp;
}

void ta_lp_free(TALPRelaxation* lp) {
  if (!lp) return;
  for (int i = 0; i < lp->n_tasks; i++) free(lp->x[i]);
  free(lp->x); free(lp);
}

void ta_lp_initialize(TALPRelaxation* lp) {
  if (!lp) return;
  for (int i = 0; i < lp->n_tasks; i++)
    for (int j = 0; j < lp->n_agents; j++)
      lp->x[i][j] = 1.0 / lp->n_agents;
  lp->iterations = 0;
}

void ta_lp_set_objective(TALPRelaxation* lp, const TAAssignmentMatrix* cost) {
  (void)lp; (void)cost;
}

void ta_lp_solve_frank_wolfe(TALPRelaxation* lp, const TAAssignmentMatrix* cost, int max_iter, double tolerance) {
  if (!lp || !cost) return;
  ta_lp_initialize(lp);
  for (int iter = 0; iter < max_iter; iter++) {
    lp->iterations = iter + 1;
    double** s = (double**)malloc(lp->n_tasks * sizeof(double*));
    if (!s) break;
    for (int i = 0; i < lp->n_tasks; i++) {
      s[i] = (double*)calloc(lp->n_agents, sizeof(double));
      if (!s[i]) { for (int k=0;k<i;k++) free(s[k]); free(s); return; }
      int best_j = 0; double best_c = ta_matrix_get(cost, i, 0);
      for (int j = 1; j < lp->n_agents; j++) {
        double c = ta_matrix_get(cost, i, j);
        if (c < best_c) { best_c = c; best_j = j; }
      }
      s[i][best_j] = 1.0;
    }
    double gamma = 2.0 / (iter + 2.0);
    double max_change = 0.0;
    for (int i = 0; i < lp->n_tasks; i++) {
      for (int j = 0; j < lp->n_agents; j++) {
        double old_x = lp->x[i][j];
        lp->x[i][j] = (1.0 - gamma) * old_x + gamma * s[i][j];
        double change = fabs(lp->x[i][j] - old_x);
        if (change > max_change) max_change = change;
      }
    }
    for (int i = 0; i < lp->n_tasks; i++) free(s[i]);
    free(s);
    if (max_change < tolerance) break;
  }
  lp->objective = ta_lp_objective_value(lp);
  lp->feasible = true;
}

double ta_lp_objective_value(const TALPRelaxation* lp) {
  if (!lp) return 0.0;
  double obj = 0.0;
  for (int i = 0; i < lp->n_tasks; i++) {
    double entropy = 0.0;
    for (int j = 0; j < lp->n_agents; j++)
      if (lp->x[i][j] > 1e-15) entropy -= lp->x[i][j] * log(lp->x[i][j]);
    obj += entropy;
  }
  return obj;
}

void ta_lp_round_solution(const TALPRelaxation* lp, int* assignment_out) {
  if (!lp || !assignment_out) return;
  for (int i = 0; i < lp->n_tasks; i++) {
    int best_j = 0; double best_p = lp->x[i][0];
    for (int j = 1; j < lp->n_agents; j++)
      if (lp->x[i][j] > best_p) { best_p = lp->x[i][j]; best_j = j; }
    assignment_out[i] = best_j;
  }
}

void ta_lp_print(const TALPRelaxation* lp) {
  if (!lp) return;
  printf("=== LP Relaxation: %d tasks x %d agents, iter=%d obj=%.4f ===\n",
    lp->n_tasks, lp->n_agents, lp->iterations, lp->objective);
  int ri = (lp->n_tasks < 5) ? lp->n_tasks : 5;
  int rj = (lp->n_agents < 5) ? lp->n_agents : 5;
  for (int i = 0; i < ri; i++) {
    printf("  T%d:", i);
    for (int j = 0; j < rj; j++) printf(" %.3f", lp->x[i][j]);
    printf("\n");
  }
}

/* ===== Pareto Front (NSGA-II) ===== */

TAParetoFront* ta_pareto_create(int n_objectives) {
  TAParetoFront* front = (TAParetoFront*)calloc(1, sizeof(TAParetoFront));
  if (!front) return NULL;
  front->solutions = NULL; front->n_solutions = 0;
  front->capacity = 0; front->n_objectives = n_objectives;
  return front;
}

void ta_pareto_free(TAParetoFront* front) {
  if (!front) return;
  for (int i = 0; i < front->n_solutions; i++) {
    free(front->solutions[i].assignment);
    free(front->solutions[i].objectives);
  }
  free(front->solutions); free(front);
}

void ta_pareto_add(TAParetoFront* front, const int* assignment, int n, const double* objectives) {
  if (!front || !assignment || !objectives) return;
  if (front->n_solutions >= front->capacity) {
    front->capacity = (front->capacity == 0) ? 16 : front->capacity * 2;
    front->solutions = (TAParetoSolution*)realloc(front->solutions,
      front->capacity * sizeof(TAParetoSolution));
  }
  TAParetoSolution* sol = &front->solutions[front->n_solutions];
  sol->assignment = (int*)malloc(n * sizeof(int));
  memcpy(sol->assignment, assignment, n * sizeof(int));
  sol->objectives = (double*)malloc(front->n_objectives * sizeof(double));
  memcpy(sol->objectives, objectives, front->n_objectives * sizeof(double));
  sol->n_objectives = front->n_objectives;
  sol->crowding_distance = 0.0; sol->rank = 0;
  front->n_solutions++;
}

void ta_pareto_non_dominated_sort(TAParetoFront* front) {
  if (!front || front->n_solutions == 0) return;
  int n = front->n_solutions, m = front->n_objectives;
  int* dominated_count = (int*)calloc(n, sizeof(int));
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      if (i == j) continue;
      bool j_better = true, j_strict = false;
      for (int o = 0; o < m; o++) {
        if (front->solutions[j].objectives[o] > front->solutions[i].objectives[o] + 1e-10) { j_better = false; break; }
        if (front->solutions[j].objectives[o] < front->solutions[i].objectives[o] - 1e-10) j_strict = true;
      }
      if (j_better && j_strict) dominated_count[i]++;
    }
  }
  int rank = 0, assigned = 0;
  int* current_front = (int*)malloc(n * sizeof(int));
  int cf_size = 0;
  for (int i = 0; i < n; i++) {
    if (dominated_count[i] == 0) { front->solutions[i].rank = 0; current_front[cf_size++] = i; assigned++; }
  }
  while (cf_size > 0 && assigned < n) {
    rank++;
    int* next_front = (int*)malloc(n * sizeof(int));
    int nf_size = 0;
    for (int fi = 0; fi < cf_size; fi++) {
      int p = current_front[fi];
      for (int q = 0; q < n; q++) {
        if (front->solutions[q].rank >= 0 && front->solutions[q].rank < rank) continue;
        if (dominated_count[q] <= 0) continue;
        bool p_better = true, p_strict = false;
        for (int o = 0; o < m; o++) {
          if (front->solutions[p].objectives[o] > front->solutions[q].objectives[o] + 1e-10) { p_better = false; break; }
          if (front->solutions[p].objectives[o] < front->solutions[q].objectives[o] - 1e-10) p_strict = true;
        }
        if (p_better && p_strict) { dominated_count[q]--; if (dominated_count[q] == 0) { front->solutions[q].rank = rank; next_front[nf_size++] = q; assigned++; } }
      }
    }
    free(current_front); current_front = next_front; cf_size = nf_size;
  }
  free(current_front); free(dominated_count);
}

void ta_pareto_crowding_distance(TAParetoFront* front) {
  if (!front || front->n_solutions <= 2) return;
  int n = front->n_solutions, m = front->n_objectives;
  for (int o = 0; o < m; o++) {
    int* indices = (int*)malloc(n * sizeof(int));
    for (int i = 0; i < n; i++) indices[i] = i;
    for (int i = 1; i < n; i++) { int key = indices[i]; int j = i - 1;
      while (j >= 0 && front->solutions[indices[j]].objectives[o] > front->solutions[key].objectives[o]) { indices[j + 1] = indices[j]; j--; }
      indices[j + 1] = key; }
    double obj_min = front->solutions[indices[0]].objectives[o];
    double obj_max = front->solutions[indices[n - 1]].objectives[o];
    double obj_range = (obj_max - obj_min > 1e-10) ? obj_max - obj_min : 1.0;
    front->solutions[indices[0]].crowding_distance = DBL_MAX;
    front->solutions[indices[n - 1]].crowding_distance = DBL_MAX;
    for (int i = 1; i < n - 1; i++) {
      double dist = (front->solutions[indices[i + 1]].objectives[o] - front->solutions[indices[i - 1]].objectives[o]) / obj_range;
      front->solutions[indices[i]].crowding_distance += dist;
    }
    free(indices);
  }
}

void ta_pareto_prune(TAParetoFront* front, int max_size) {
  if (!front || front->n_solutions <= max_size) return;
  for (int i = 0; i < front->n_solutions - 1; i++)
    for (int j = i + 1; j < front->n_solutions; j++) {
      bool sw = false;
      if (front->solutions[j].rank < front->solutions[i].rank) sw = true;
      else if (front->solutions[j].rank == front->solutions[i].rank && front->solutions[j].crowding_distance > front->solutions[i].crowding_distance) sw = true;
      if (sw) { TAParetoSolution tmp = front->solutions[i]; front->solutions[i] = front->solutions[j]; front->solutions[j] = tmp; }
    }
  for (int i = max_size; i < front->n_solutions; i++) { free(front->solutions[i].assignment); free(front->solutions[i].objectives); }
  front->n_solutions = max_size;
}

int ta_pareto_front_size(const TAParetoFront* front) {
  if (!front) return 0;
  int count = 0;
  for (int i = 0; i < front->n_solutions; i++) if (front->solutions[i].rank == 0) count++;
  return count;
}

void ta_pareto_print(const TAParetoFront* front) {
  if (!front) return;
  printf("=== Pareto Front: %d solutions, %d objectives ===\n", front->n_solutions, front->n_objectives);
  printf("  Pareto-optimal (rank=0): %d\n", ta_pareto_front_size(front));
  for (int i = 0; i < front->n_solutions && i < 10; i++) {
    printf("  S%d rank=%d cd=%.4f obj=[", i, front->solutions[i].rank, front->solutions[i].crowding_distance);
    for (int o = 0; o < front->n_objectives; o++) printf("%.2f%s", front->solutions[i].objectives[o], (o < front->n_objectives-1) ? ", " : "");
    printf("]\n");
  }
}