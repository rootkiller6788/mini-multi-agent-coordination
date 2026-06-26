#ifndef TA_OPTIMIZATION_H
#define TA_OPTIMIZATION_H

#include "ta_core.h"
#include "ta_assignment.h"

/* ============================================================================
 * Optimization-Based Task Allocation
 *
 * Based on:
 *   Gerkey & Matarić (A Formal Analysis of Task Allocation in MRS, 2004)
 *   Dias et al. (Market-Based Multirobot Coordination: A Survey, 2006)
 *   Korsah, Stentz, Dias (A Comprehensive Taxonomy for Multi-Robot
 *     Task Allocation, 2013)
 *   Nunes, Manner, Mitiche, Gini (A Taxonomy for Task Allocation
 *     Problems with Temporal and Ordering Constraints, 2017)
 * ============================================================================ */

/* --- Constraint Type --- */
typedef enum {
    TA_CONSTRAINT_MUTUAL_EXCLUSION = 0,  /* Tasks cannot share agent */
    TA_CONSTRAINT_SAME_AGENT       = 1,  /* Tasks must go to same agent */
    TA_CONSTRAINT_ORDERING         = 2,  /* Task A must precede task B */
    TA_CONSTRAINT_TIME_WINDOW      = 3,  /* Task has time window constraint */
    TA_CONSTRAINT_CAPACITY         = 4,  /* Agent capacity constraint */
    TA_CONSTRAINT_COALITION        = 5   /* Requires coalition formation */
} TAConstraintType;

/* --- Optimization Constraint --- */
typedef struct {
    TAConstraintType type;
    int task_a;
    int task_b;
    int agent_id;
    double param1;    /* Generic parameters for constraint */
    double param2;
} TAConstraint;

/* --- Constraint Set --- */
typedef struct {
    TAConstraint* constraints;
    int n_constraints;
    int capacity;
} TAConstraintSet;

/* --- Genetic Algorithm Individual --- */
typedef struct {
    int* chromosome;     /* chromosome[t] = agent assigned to task t */
    double fitness;
    int n_tasks;
} TAGAIndividual;

/* --- Genetic Algorithm Population --- */
typedef struct {
    TAGAIndividual* individuals;
    int population_size;
    int n_tasks;
    int n_agents;
    double mutation_rate;
    double crossover_rate;
    int generations;
    int current_gen;
    TAGAIndividual best_ever;
    double best_fitness;
    double avg_fitness;
    double* fitness_history;
    int history_len;
} TAGAPopulation;

/* --- Simulated Annealing State --- */
typedef struct {
    int* current_solution;
    int* best_solution;
    double current_energy;
    double best_energy;
    double temperature;
    double initial_temp;
    double cooling_rate;
    double min_temperature;
    int iterations_per_temp;
    int total_iterations;
    int n_tasks;
    int n_agents;
} TASAState;

/* --- MILP Relaxation State --- */
typedef struct {
    double** x;          /* x[i][j] = fractional assignment of task i to agent j */
    int n_tasks;
    int n_agents;
    double objective;
    bool feasible;
    int iterations;
} TALPRelaxation;

/* --- Multi-Objective Pareto Solution --- */
typedef struct {
    int* assignment;
    double* objectives;  /* Multiple objective values */
    int n_objectives;
    double crowding_distance;
    int rank;            /* Non-dominated sorting rank */
} TAParetoSolution;

/* --- Pareto Front --- */
typedef struct {
    TAParetoSolution* solutions;
    int n_solutions;
    int capacity;
    int n_objectives;
} TAParetoFront;

/* ============================================================================
 * Constraint API
 * ============================================================================ */

TAConstraintSet* ta_constraint_set_create(void);
void        ta_constraint_set_free(TAConstraintSet* cs);
void        ta_constraint_add_mutex(TAConstraintSet* cs, int task_a, int task_b);
void        ta_constraint_add_ordering(TAConstraintSet* cs, int before, int after);
void        ta_constraint_add_time_window(TAConstraintSet* cs, int task_id,
                                          double t_min, double t_max);
bool        ta_constraint_check(const TAConstraintSet* cs,
                                const int* assignment, int n,
                                TATask** tasks, int n_tasks);
void        ta_constraint_print(const TAConstraintSet* cs);

/* ============================================================================
 * Genetic Algorithm API
 * ============================================================================ */

TAGAPopulation* ta_ga_create(int pop_size, int n_tasks, int n_agents,
                              double mutation_rate, double crossover_rate);
void        ta_ga_free(TAGAPopulation* pop);
void        ta_ga_initialize(TAGAPopulation* pop);
void        ta_ga_evaluate(TAGAPopulation* pop, const TAAssignmentMatrix* cost_mat,
                           const TAConstraintSet* cs, TATask** tasks, int n_tasks);
void        ta_ga_select_parents(const TAGAPopulation* pop,
                                 int* parent1_out, int* parent2_out);
void        ta_ga_crossover(const TAGAIndividual* parent1,
                            const TAGAIndividual* parent2,
                            TAGAIndividual* child1, TAGAIndividual* child2);
void        ta_ga_mutate(TAGAIndividual* individual, int n_agents,
                         double mutation_rate);
void        ta_ga_next_generation(TAGAPopulation* pop,
                                  const TAAssignmentMatrix* cost_mat,
                                  const TAConstraintSet* cs,
                                  TATask** tasks, int n_tasks);
void        ta_ga_run(TAGAPopulation* pop, int generations,
                      const TAAssignmentMatrix* cost_mat,
                      const TAConstraintSet* cs,
                      TATask** tasks, int n_tasks);
int*        ta_ga_get_best(const TAGAPopulation* pop);
double      ta_ga_get_best_fitness(const TAGAPopulation* pop);
void        ta_ga_print(const TAGAPopulation* pop);

/* ============================================================================
 * Simulated Annealing API
 * ============================================================================ */

TASAState*  ta_sa_create(int n_tasks, int n_agents,
                          double temp, double cool, double t_min, int iter_per_temp);
void        ta_sa_free(TASAState* state);
void        ta_sa_initialize(TASAState* state);
double      ta_sa_energy(const TASAState* state, const TAAssignmentMatrix* cost_mat);
void        ta_sa_neighbor(const TASAState* state, int* neighbor_out);
bool        ta_sa_accept(double delta_energy, double temperature);
void        ta_sa_step(TASAState* state, const TAAssignmentMatrix* cost_mat);
void        ta_sa_run(TASAState* state, const TAAssignmentMatrix* cost_mat);
int*        ta_sa_get_best(const TASAState* state);
void        ta_sa_print(const TASAState* state);

/* ============================================================================
 * LP Relaxation API
 * ============================================================================ */

TALPRelaxation* ta_lp_create(int n_tasks, int n_agents);
void        ta_lp_free(TALPRelaxation* lp);
void        ta_lp_initialize(TALPRelaxation* lp);
void        ta_lp_set_objective(TALPRelaxation* lp, const TAAssignmentMatrix* cost);
void        ta_lp_solve_frank_wolfe(TALPRelaxation* lp, const TAAssignmentMatrix* cost,
                                    int max_iter, double tolerance);
double      ta_lp_objective_value(const TALPRelaxation* lp);
void        ta_lp_round_solution(const TALPRelaxation* lp, int* assignment_out);
void        ta_lp_print(const TALPRelaxation* lp);

/* ============================================================================
 * Multi-Objective Optimization API
 * ============================================================================ */

TAParetoFront* ta_pareto_create(int n_objectives);
void        ta_pareto_free(TAParetoFront* front);
void        ta_pareto_add(TAParetoFront* front, const int* assignment, int n,
                          const double* objectives);
void        ta_pareto_non_dominated_sort(TAParetoFront* front);
void        ta_pareto_crowding_distance(TAParetoFront* front);
void        ta_pareto_prune(TAParetoFront* front, int max_size);
int         ta_pareto_front_size(const TAParetoFront* front);
void        ta_pareto_print(const TAParetoFront* front);

#endif /* TA_OPTIMIZATION_H */
