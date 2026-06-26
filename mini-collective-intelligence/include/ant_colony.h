/*
 * ant_colony.h - Ant Colony Optimization (Dorigo, 1992)
 *
 * L5 Algorithm: Ant System and variants for traveling salesman
 * and other combinatorial optimization problems.
 *
 * L4 Theorem (Gutjahr, 2002): ACO converges to global optimum under
 * bounded pheromone conditions with probability approaching 1.
 *
 * L6 Canonical Problem: TSP (NP-hard, Karp 1972)
 *
 * Reference: Dorigo & Stutzle (2004) MIT Press
 * Courses: MIT 6.883, Stanford CS364A, Berkeley CS287, CMU 15-780,
 *          Cambridge Part II, Oxford Metaheuristics, ETH 263-4200
 */

#ifndef ANT_COLONY_H
#define ANT_COLONY_H

#include "collective_intelligence.h"

typedef enum {
    ACO_ANT_SYSTEM, ACO_ELITIST_AS, ACO_RANK_BASED,
    ACO_MAX_MIN, ACO_ANT_COLONY_SYSTEM
} ACOVariant;

/* TSP Instance */
typedef struct {
    double* x_coords;
    double* y_coords;
    double** distances;
    int     n_cities;
    char*   name;
    double  best_known_tour_length;
    int*    best_known_tour;
} TSPInstance;

/* ACO Ant (tour) */
typedef struct {
    int*    tour;
    double  tour_length;
    int     is_valid;
} ACOAnt;

/* ACO Configuration */
typedef struct {
    ACOVariant variant;
    int     n_ants;
    int     max_iterations;
    double  alpha, beta, rho, q0;
    double  tau0, tau_min, tau_max, xi;
    int     n_elite;
    int     use_local_search;
    double  tolerance;
} ACOConfig;

/* ACO State */
typedef struct {
    CIStigmergy*  stigmergy;
    ACOAnt*       ants;
    ACOAnt*       best_ant;
    ACOAnt*       restart_best;
    int           n_ants;
    double        avg_tour_length;
    double        std_tour_length;
    double*       convergence_history;
    int           history_len, history_cap;
    int           stagnation_count;
    int           restart_count;
    double        branch_factor;
} ACOState;

/* TSP API */
TSPInstance* tsp_create(const double* x, const double* y, int n, const char* name);
void tsp_compute_distances(TSPInstance* tsp);
double tsp_distance(const TSPInstance* tsp, int i, int j);
void tsp_print(const TSPInstance* tsp);
void tsp_free(TSPInstance* tsp);

/* ACO Configuration */
ACOConfig aco_config_default(ACOVariant variant);
int aco_config_validate(const ACOConfig* cfg);

/* ACO Algorithm */
ACOState* aco_state_create(const TSPInstance* tsp, const ACOConfig* cfg);
ACOAnt* aco_optimize(const TSPInstance* tsp, const ACOConfig* cfg);
void aco_construct_tour(ACOAnt* ant, CIStigmergy* stig,
    const TSPInstance* tsp, const ACOConfig* cfg);
void aco_transition_probabilities(const CIStigmergy* stig, const TSPInstance* tsp,
    int current, const int* visited, int visited_len,
    double* probs, int* candidates, int* n_candidates, const ACOConfig* cfg);
int aco_select_next(const double* probs, const int* candidates, int n_candidates);
int aco_select_next_acs(const double* probs, const int* candidates,
    int n_candidates, double q0);
void aco_local_pheromone_update(CIStigmergy* stig, int i, int j,
    const ACOConfig* cfg);
void aco_global_pheromone_update(ACOState* state, const ACOConfig* cfg);
void aco_mmas_pheromone_update(ACOState* state, const ACOConfig* cfg);
double aco_branching_factor(const CIStigmergy* stig, int n_nodes, double lambda);
double aco_tour_length(const int* tour, int n_cities, const TSPInstance* tsp);
int aco_validate_tour(const int* tour, int n_cities);
void aco_two_opt(ACOAnt* ant, const TSPInstance* tsp);
void aco_state_free(ACOState* state);
void aco_ant_free(ACOAnt* ant);

/* Convergence Analysis (L4) */
int aco_check_convergence_conditions(const ACOConfig* cfg);
double aco_estimate_convergence_rate(const double* history, int len);

/* Built-in TSP instances (L6) */
TSPInstance* tsp_create_random(int n, double max_coord, const char* name);
TSPInstance* tsp_create_eil51(void);
TSPInstance* tsp_create_berlin52(void);
TSPInstance* tsp_create_st70(void);
TSPInstance* tsp_create_pr76(void);
TSPInstance* tsp_create_kroA100(void);

#endif /* ANT_COLONY_H */
