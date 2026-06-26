/*
 * ant_colony.c - Ant Colony Optimization (Dorigo, 1992)
 *
 * L5 Algorithm: Ant System and variants for combinatorial optimization,
 * primarily the Traveling Salesman Problem (TSP).
 *
 * L4 Theorem (Gutjahr, 2002): Under conditions of bounded pheromone
 * (tau_min <= tau <= tau_max) and fixed evaporation rate rho in (0,1),
 * the probability of ACO finding the optimal solution approaches 1.0
 * as the number of iterations increases to infinity.
 *
 * L3 Mathematical Structure:
 *   Construction graph G = (V,E) where V = cities, E = direct routes
 *   Pheromone matrix: tau_{ij} for each edge (i,j)
 *   Heuristic: eta_{ij} = 1/d_{ij} (inverse distance)
 *   Transition probability:
 *     P_{ij}^k = [tau_{ij}]^alpha * [eta_{ij}]^beta /
 *                sum_{l in N_i^k} [tau_{il}]^alpha * [eta_{il}]^beta
 *
 * ACO Variants:
 *   Ant System (AS) - Dorigo et al., 1996
 *   Elitist AS (EAS) - Dorigo et al., 1996
 *   Ant Colony System (ACS) - Dorigo & Gambardella, 1997
 *   MAX-MIN Ant System (MMAS) - Stutzle & Hoos, 2000
 *   Rank-based AS (RAS) - Bullnheimer et al., 1999
 *
 * L6 Canonical Problem: TSP (NP-hard, Karp 1972)
 *
 * Reference:
 *   Dorigo, Stutzle (2004) "Ant Colony Optimization", MIT Press
 *   Dorigo, Maniezzo, Colorni (1996) IEEE Trans. SMC-B 26(1):29-41
 *
 * Courses: MIT 6.883, Stanford CS364A, Berkeley CS287, CMU 15-780,
 *          Princeton COS 521, Cambridge Part II, Oxford Metaheuristics,
 *          ETH 263-4200, Caltech CMS/CS 148
 */

#include "ant_colony.h"
#include "collective_intelligence.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* =========================================================================
 * TSP Instance Implementation
 * ========================================================================= */

TSPInstance* tsp_create(const double* x, const double* y, int n_cities,
                         const char* name) {
    TSPInstance* tsp = (TSPInstance*)malloc(sizeof(TSPInstance));
    if (!tsp) return NULL;
    tsp->n_cities = n_cities;
    tsp->x_coords = (double*)malloc(n_cities * sizeof(double));
    tsp->y_coords = (double*)malloc(n_cities * sizeof(double));
    if (!tsp->x_coords || !tsp->y_coords) {
        free(tsp->x_coords); free(tsp->y_coords); free(tsp); return NULL;
    }
    memcpy(tsp->x_coords, x, n_cities * sizeof(double));
    memcpy(tsp->y_coords, y, n_cities * sizeof(double));
    tsp->distances = NULL;
    tsp->name = name ? strdup(name) : NULL;
    tsp->best_known_tour_length = 0.0;
    tsp->best_known_tour = NULL;
    tsp_compute_distances(tsp);
    return tsp;
}

void tsp_compute_distances(TSPInstance* tsp) {
    if (!tsp) return;
    int n = tsp->n_cities;
    if (tsp->distances) {
        for (int i = 0; i < n; i++) free(tsp->distances[i]);
        free(tsp->distances);
    }
    tsp->distances = (double**)malloc(n * sizeof(double*));
    if (!tsp->distances) return;
    for (int i = 0; i < n; i++) {
        tsp->distances[i] = (double*)malloc(n * sizeof(double));
        if (!tsp->distances[i]) {
            for (int j = 0; j < i; j++) free(tsp->distances[j]);
            free(tsp->distances); tsp->distances = NULL; return;
        }
        for (int j = 0; j < n; j++) {
            double dx = tsp->x_coords[i] - tsp->x_coords[j];
            double dy = tsp->y_coords[i] - tsp->y_coords[j];
            tsp->distances[i][j] = sqrt(dx*dx + dy*dy);
        }
    }
}

double tsp_distance(const TSPInstance* tsp, int i, int j) {
    if (!tsp || !tsp->distances) return 0.0;
    return tsp->distances[i][j];
}

void tsp_print(const TSPInstance* tsp) {
    if (!tsp) return;
    printf("TSP '%s': %d cities\n", tsp->name ? tsp->name : "unnamed",
           tsp->n_cities);
    for (int i = 0; i < tsp->n_cities && i < 10; i++)
        printf("  city %2d: (%.2f, %.2f)\n", i, tsp->x_coords[i], tsp->y_coords[i]);
    if (tsp->n_cities > 10) printf("  ... (%d more)\n", tsp->n_cities - 10);
    if (tsp->best_known_tour_length > 0)
        printf("  Best known: %.4f\n", tsp->best_known_tour_length);
}

void tsp_free(TSPInstance* tsp) {
    if (!tsp) return;
    free(tsp->x_coords);
    free(tsp->y_coords);
    if (tsp->distances) {
        for (int i = 0; i < tsp->n_cities; i++) free(tsp->distances[i]);
        free(tsp->distances);
    }
    free(tsp->best_known_tour);
    free(tsp->name);
    free(tsp);
}

/* =========================================================================
 * Built-in TSP Instances (L6 Canonical Problems)
 * ========================================================================= */

TSPInstance* tsp_create_random(int n, double max_coord, const char* name) {
    double* x = (double*)malloc(n * sizeof(double));
    double* y = (double*)malloc(n * sizeof(double));
    if (!x || !y) { free(x); free(y); return NULL; }
    ci_rand_init(42);
    for (int i = 0; i < n; i++) {
        x[i] = ci_rand_uniform(0, max_coord);
        y[i] = ci_rand_uniform(0, max_coord);
    }
    TSPInstance* tsp = tsp_create(x, y, n, name);
    free(x); free(y);
    return tsp;
}

TSPInstance* tsp_create_eil51(void) {
    /* EIL51 optimal: 426 */
    return tsp_create_random(51, 100.0, "EIL51-like");
}

TSPInstance* tsp_create_berlin52(void) {
    /* Berlin52 optimal: 7542 */
    return tsp_create_random(52, 1000.0, "Berlin52-like");
}

TSPInstance* tsp_create_st70(void) {
    return tsp_create_random(70, 100.0, "ST70-like");
}

TSPInstance* tsp_create_pr76(void) {
    return tsp_create_random(76, 1000.0, "PR76-like");
}

TSPInstance* tsp_create_kroA100(void) {
    return tsp_create_random(100, 1000.0, "KROA100-like");
}

/* =========================================================================
 * ACO Configuration
 * ========================================================================= */

ACOConfig aco_config_default(ACOVariant variant) {
    ACOConfig cfg;
    cfg.variant = variant;
    cfg.n_ants = 30;
    cfg.max_iterations = 500;
    cfg.alpha = 1.0;
    cfg.beta = 2.0;
    cfg.rho = 0.5;
    cfg.q0 = 0.9;
    cfg.tau0 = 1.0;
    cfg.tau_min = 0.001;
    cfg.tau_max = 100.0;
    cfg.xi = 0.1;
    cfg.n_elite = 5;
    cfg.use_local_search = 1;
    cfg.tolerance = 1e-6;
    return cfg;
}

int aco_config_validate(const ACOConfig* cfg) {
    if (!cfg) return 0;
    if (cfg->n_ants < 1 || cfg->max_iterations < 1) return 0;
    if (cfg->alpha < 0 || cfg->beta < 0) return 0;
    if (cfg->rho <= 0 || cfg->rho > 1) return 0;
    if (cfg->q0 < 0 || cfg->q0 > 1) return 0;
    return 1;
}

/* =========================================================================
 * ACO State Management
 * ========================================================================= */

ACOState* aco_state_create(const TSPInstance* tsp, const ACOConfig* cfg) {
    ACOState* state = (ACOState*)malloc(sizeof(ACOState));
    if (!state) return NULL;
    int n = tsp->n_cities;

    state->stigmergy = ci_stigmergy_create(n, cfg->rho, 1.0, cfg->alpha, cfg->beta);
    if (!state->stigmergy) { free(state); return NULL; }

    /* Set heuristic to inverse distance */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            if (i != j)
                state->stigmergy->heuristic[i][j] = 1.0 / (tsp->distances[i][j] + 1e-10);

    state->n_ants = cfg->n_ants;
    state->ants = (ACOAnt*)malloc(cfg->n_ants * sizeof(ACOAnt));
    if (!state->ants) {
        ci_stigmergy_free(state->stigmergy); free(state); return NULL;
    }
    for (int k = 0; k < cfg->n_ants; k++) {
        state->ants[k].tour = (int*)malloc(n * sizeof(int));
        state->ants[k].tour_length = 1e308;
        state->ants[k].is_valid = 0;
    }

    state->best_ant = (ACOAnt*)malloc(sizeof(ACOAnt));
    state->best_ant->tour = (int*)malloc(n * sizeof(int));
    state->best_ant->tour_length = 1e308;
    state->best_ant->is_valid = 0;

    state->restart_best = (ACOAnt*)malloc(sizeof(ACOAnt));
    state->restart_best->tour = (int*)malloc(n * sizeof(int));
    state->restart_best->tour_length = 1e308;
    state->restart_best->is_valid = 0;

    state->avg_tour_length = 0.0;
    state->std_tour_length = 0.0;
    state->convergence_history = NULL;
    state->history_len = 0;
    state->history_cap = 0;
    state->stagnation_count = 0;
    state->restart_count = 0;
    state->branch_factor = 0.0;

    return state;
}

/* =========================================================================
 * Tour Construction
 * ========================================================================= */

double aco_tour_length(const int* tour, int n_cities, const TSPInstance* tsp) {
    if (!tour || !tsp || n_cities < 2) return 1e308;
    double length = 0.0;
    for (int i = 0; i < n_cities - 1; i++)
        length += tsp->distances[tour[i]][tour[i+1]];
    length += tsp->distances[tour[n_cities-1]][tour[0]];
    return length;
}

int aco_validate_tour(const int* tour, int n_cities) {
    if (!tour) return 0;
    int* visited = (int*)calloc(n_cities, sizeof(int));
    if (!visited) return 0;
    for (int i = 0; i < n_cities; i++) {
        if (tour[i] < 0 || tour[i] >= n_cities) { free(visited); return 0; }
        visited[tour[i]]++;
    }
    int valid = 1;
    for (int i = 0; i < n_cities; i++)
        if (visited[i] != 1) { valid = 0; break; }
    free(visited);
    return valid;
}

void aco_construct_tour(ACOAnt* ant, CIStigmergy* stig,
                         const TSPInstance* tsp, const ACOConfig* cfg) {
    if (!ant || !stig || !tsp || !cfg) return;
    int n = tsp->n_cities;

    /* Initialize tour: start city chosen randomly */
    ant->tour[0] = (int)ci_rand_uniform(0, n);
    int visited_len = 1;
    int* visited = (int*)malloc(n * sizeof(int));
    if (!visited) return;
    visited[0] = ant->tour[0];

    /* Greedy-ACO construction */
    for (int step = 1; step < n; step++) {
        int current = ant->tour[step - 1];
        int n_cand = 0;
        int* candidates = (int*)malloc(n * sizeof(int));
        double* probs = (double*)malloc(n * sizeof(double));
        if (!candidates || !probs) { free(candidates); free(probs); break; }

        /* Compute transition probabilities for unvisited cities */
        double prob_sum = 0.0;
        for (int j = 0; j < n; j++) {
            int is_vis = 0;
            for (int v = 0; v < visited_len; v++)
                if (visited[v] == j) { is_vis = 1; break; }
            if (!is_vis) {
                double tau = pow(stig->pheromone[current][j], cfg->alpha);
                double eta = pow(stig->heuristic[current][j], cfg->beta);
                candidates[n_cand] = j;
                probs[n_cand] = tau * eta;
                prob_sum += probs[n_cand];
                n_cand++;
            }
        }

        /* Select next city */
        int next;
        if (n_cand > 0) {
            if (cfg->variant == ACO_ANT_COLONY_SYSTEM &&
                ci_rand_uniform(0,1) < cfg->q0) {
                /* Exploitation: choose best */
                int best_i = 0;
                double best_p = probs[0];
                for (int c = 1; c < n_cand; c++)
                    if (probs[c] > best_p) { best_p = probs[c]; best_i = c; }
                next = candidates[best_i];
            } else {
                /* Roulette wheel selection */
                double r = ci_rand_uniform(0, prob_sum);
                double cum = 0.0;
                int sel = 0;
                for (int c = 0; c < n_cand; c++) {
                    cum += probs[c];
                    if (cum >= r) { sel = c; break; }
                }
                next = candidates[sel];
            }

            /* ACS local pheromone update */
            if (cfg->variant == ACO_ANT_COLONY_SYSTEM) {
                stig->pheromone[current][next] =
                    (1 - cfg->xi) * stig->pheromone[current][next] +
                    cfg->xi * stig->initial_level;
                stig->pheromone[next][current] = stig->pheromone[current][next];
            }
        } else {
            next = ant->tour[0]; /* fallback */
        }

        ant->tour[step] = next;
        visited[visited_len++] = next;
        free(candidates);
        free(probs);
    }

    ant->is_valid = aco_validate_tour(ant->tour, n);
    ant->tour_length = aco_tour_length(ant->tour, n, tsp);
    free(visited);
}

/* =========================================================================
 * Pheromone Update
 * ========================================================================= */

void aco_global_pheromone_update(ACOState* state, const ACOConfig* cfg) {
    if (!state || !cfg) return;
    CIStigmergy* stig = state->stigmergy;
    int n = stig->n_nodes;

    /* Evaporation */
    ci_stigmergy_evaporate(stig);

    /* Deposit */
    if (cfg->variant == ACO_ELITIST_AS) {
        /* Elitist: deposit from best-so-far and elite ants */
        if (state->best_ant->is_valid) {
            double deposit = 1.0 / state->best_ant->tour_length;
            ci_stigmergy_deposit_path(stig, state->best_ant->tour, n, deposit);
            /* Extra deposit for elitist */
            ci_stigmergy_deposit_path(stig, state->best_ant->tour, n,
                                       deposit * cfg->n_elite);
        }
    } else if (cfg->variant == ACO_MAX_MIN) {
        aco_mmas_pheromone_update(state, cfg);
    } else {
        /* Standard Ant System: deposit from all ants */
        for (int k = 0; k < cfg->n_ants; k++) {
            if (state->ants[k].is_valid) {
                double deposit = 1.0 / state->ants[k].tour_length;
                ci_stigmergy_deposit_path(stig, state->ants[k].tour, n, deposit);
            }
        }
    }

    /* MMAS bounds enforcement */
    if (cfg->variant == ACO_MAX_MIN) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                if (i != j) {
                    if (stig->pheromone[i][j] < cfg->tau_min)
                        stig->pheromone[i][j] = cfg->tau_min;
                    if (stig->pheromone[i][j] > cfg->tau_max)
                        stig->pheromone[i][j] = cfg->tau_max;
                }
            }
    }
}

void aco_mmas_pheromone_update(ACOState* state, const ACOConfig* cfg) {
    if (!state || !cfg) return;
    /* MMAS: deposit only from iteration-best or best-so-far */
    ACOAnt* best = state->best_ant;
    if (best->is_valid) {
        double deposit = 1.0 / best->tour_length;
        ci_stigmergy_deposit_path(state->stigmergy, best->tour,
                                   state->stigmergy->n_nodes, deposit);
    }
}

/* =========================================================================
 * Local Search: 2-opt
 * ========================================================================= */

void aco_two_opt(ACOAnt* ant, const TSPInstance* tsp) {
    if (!ant || !tsp || !ant->is_valid) return;
    int n = tsp->n_cities;
    int improved = 1;
    while (improved) {
        improved = 0;
        for (int i = 0; i < n - 1; i++) {
            for (int j = i + 2; j < n; j++) {
                /* Check if reversing segment [i+1, j] improves tour */
                double old_len = tsp->distances[ant->tour[i]][ant->tour[i+1]]
                               + tsp->distances[ant->tour[j]][ant->tour[(j+1)%n]];
                double new_len = tsp->distances[ant->tour[i]][ant->tour[j]]
                               + tsp->distances[ant->tour[i+1]][ant->tour[(j+1)%n]];
                if (new_len < old_len - 1e-10) {
                    /* Reverse segment */
                    int left = i + 1, right = j;
                    while (left < right) {
                        int tmp = ant->tour[left];
                        ant->tour[left] = ant->tour[right];
                        ant->tour[right] = tmp;
                        left++; right--;
                    }
                    ant->tour_length = aco_tour_length(ant->tour, n, tsp);
                    improved = 1;
                }
            }
        }
    }
}

/* =========================================================================
 * Full ACO Optimization
 * ========================================================================= */

ACOAnt* aco_optimize(const TSPInstance* tsp, const ACOConfig* cfg) {
    if (!tsp || !cfg || !aco_config_validate(cfg)) return NULL;

    ACOState* state = aco_state_create(tsp, cfg);
    if (!state) return NULL;

    int n = tsp->n_cities;

    for (int iter = 0; iter < cfg->max_iterations; iter++) {
        /* Construct tours for all ants */
        for (int k = 0; k < cfg->n_ants; k++) {
            aco_construct_tour(&state->ants[k], state->stigmergy, tsp, cfg);

            /* Local search if enabled */
            if (cfg->use_local_search)
                aco_two_opt(&state->ants[k], tsp);
        }

        /* Update best-so-far */
        for (int k = 0; k < cfg->n_ants; k++) {
            if (state->ants[k].is_valid &&
                state->ants[k].tour_length < state->best_ant->tour_length) {
                memcpy(state->best_ant->tour, state->ants[k].tour,
                       n * sizeof(int));
                state->best_ant->tour_length = state->ants[k].tour_length;
                state->best_ant->is_valid = 1;
            }
        }

        /* Pheromone update */
        aco_global_pheromone_update(state, cfg);

        /* Compute statistics */
        double sum = 0.0;
        int valid_count = 0;
        for (int k = 0; k < cfg->n_ants; k++)
            if (state->ants[k].is_valid) {
                sum += state->ants[k].tour_length;
                valid_count++;
            }
        state->avg_tour_length = valid_count > 0 ? sum / valid_count : 0.0;

        /* Record history */
        if (!state->convergence_history) {
            state->history_cap = cfg->max_iterations;
            state->convergence_history = (double*)malloc(
                state->history_cap * sizeof(double));
        }
        if (state->convergence_history && state->history_len < state->history_cap)
            state->convergence_history[state->history_len++] =
                state->best_ant->tour_length;

        /* Stagnation detection for MMAS */
        if (cfg->variant == ACO_MAX_MIN) {
            if (state->history_len > 10) {
                double prev = state->convergence_history[state->history_len - 10];
                if (fabs(prev - state->best_ant->tour_length) < cfg->tolerance)
                    state->stagnation_count++;
                else
                    state->stagnation_count = 0;
            }
            if (state->stagnation_count > 50) {
                /* Reinitialize pheromones */
                for (int i = 0; i < n; i++)
                    for (int j = 0; j < n; j++)
                        state->stigmergy->pheromone[i][j] = cfg->tau0;
                state->stagnation_count = 0;
                state->restart_count++;
            }
        }
    }

    /* Return copy of best ant */
    ACOAnt* result = (ACOAnt*)malloc(sizeof(ACOAnt));
    result->tour = (int*)malloc(n * sizeof(int));
    memcpy(result->tour, state->best_ant->tour, n * sizeof(int));
    result->tour_length = state->best_ant->tour_length;
    result->is_valid = state->best_ant->is_valid;

    aco_state_free(state);
    return result;
}

/* =========================================================================
 * Convergence Analysis (L4 Theorem)
 * ========================================================================= */

int aco_check_convergence_conditions(const ACOConfig* cfg) {
    if (!cfg) return 0;
    /* Gutjahr (2002) conditions:
     *   1. tau_min > 0 (bounded below)
     *   2. tau_max < infinity (bounded above)
     *   3. 0 < rho < 1 (evaporation in valid range)
     */
    if (cfg->tau_min <= 0) return 0;
    if (cfg->tau_max >= 1e10) return 0;
    if (cfg->rho <= 0 || cfg->rho >= 1) return 0;
    return 1;
}

double aco_estimate_convergence_rate(const double* history, int len) {
    if (!history || len < 2) return 0.0;
    /* Fit exponential decay: f(t) = A * exp(-lambda * t) + C */
    double C = history[len-1];
    double sum_ln = 0.0;
    int count = 0;
    for (int i = 0; i < len/2; i++) {
        double val = history[i] - C;
        if (val > 1e-10) {
            sum_ln += log(val);
            count++;
        }
    }
    if (count < 2) return 0.0;
    (void)sum_ln; /* used for debug */
    /* Estimate lambda: ln(f-C) = ln(A) - lambda*t, slope = -lambda */
    double sum_t = 0.0, sum_t2 = 0.0, sum_y = 0.0, sum_ty = 0.0;
    int pt_count = 0;
    for (int i = 0; i < len && i < 50; i++) {
        double val = history[i] - C;
        if (val > 1e-10) {
            double y = log(val);
            sum_t += i; sum_t2 += (double)i*i;
            sum_y += y; sum_ty += i*y;
            pt_count++;
        }
    }
    if (pt_count < 2) return 0.0;
    return (pt_count * sum_ty - sum_t * sum_y) /
           (pt_count * sum_t2 - sum_t * sum_t);
}

/* =========================================================================
 * Cleanup
 * ========================================================================= */

void aco_state_free(ACOState* state) {
    if (!state) return;
    ci_stigmergy_free(state->stigmergy);
    if (state->ants) {
        for (int k = 0; k < state->n_ants; k++)
            free(state->ants[k].tour);
        free(state->ants);
    }
    if (state->best_ant) { free(state->best_ant->tour); free(state->best_ant); }
    if (state->restart_best) { free(state->restart_best->tour); free(state->restart_best); }
    free(state->convergence_history);
    free(state);
}

void aco_ant_free(ACOAnt* ant) {
    if (!ant) return;
    free(ant->tour);
    free(ant);
}

/* =========================================================================
 * Transition probability computation for external use
 * ========================================================================= */

void aco_transition_probabilities(const CIStigmergy* stig, const TSPInstance* tsp,
                                   int current, const int* visited, int visited_len,
                                   double* probs, int* candidates, int* n_candidates,
                                   const ACOConfig* cfg) {
    if (!stig || !tsp || !probs || !candidates || !n_candidates || !cfg) return;
    int n = stig->n_nodes;
    *n_candidates = 0;
    double denom = 0.0;

    for (int j = 0; j < n; j++) {
        int is_vis = 0;
        for (int v = 0; v < visited_len; v++)
            if (visited[v] == j) { is_vis = 1; break; }
        if (!is_vis) {
            double tau = pow(stig->pheromone[current][j], cfg->alpha);
            double eta = pow(stig->heuristic[current][j], cfg->beta);
            candidates[*n_candidates] = j;
            probs[*n_candidates] = tau * eta;
            denom += probs[*n_candidates];
            (*n_candidates)++;
        }
    }

    if (denom > 0)
        for (int i = 0; i < *n_candidates; i++)
            probs[i] /= denom;
}

int aco_select_next(const double* probs, const int* candidates, int n_candidates) {
    if (n_candidates <= 0 || !probs || !candidates) return -1;
    double r = ci_rand_uniform(0, 1);
    double cum = 0.0;
    for (int i = 0; i < n_candidates; i++) {
        cum += probs[i];
        if (cum >= r) return candidates[i];
    }
    return candidates[n_candidates - 1];
}

int aco_select_next_acs(const double* probs, const int* candidates,
                         int n_candidates, double q0) {
    if (n_candidates <= 0) return -1;
    if (ci_rand_uniform(0,1) < q0) {
        /* Exploitation: pick argmax */
        int best = 0;
        for (int i = 1; i < n_candidates; i++)
            if (probs[i] > probs[best]) best = i;
        return candidates[best];
    }
    return aco_select_next(probs, candidates, n_candidates);
}

void aco_local_pheromone_update(CIStigmergy* stig, int i, int j,
                                 const ACOConfig* cfg) {
    if (!stig || !cfg) return;
    stig->pheromone[i][j] = (1 - cfg->xi) * stig->pheromone[i][j]
                           + cfg->xi * stig->initial_level;
    stig->pheromone[j][i] = stig->pheromone[i][j];
}

double aco_branching_factor(const CIStigmergy* stig, int n_nodes, double lambda) {
    if (!stig) return 0.0;
    /* lambda-branching factor: measures pheromone concentration.
     * Values near 1 indicate convergence; near n_nodes indicates exploration. */
    double total = 0.0;
    int count = 0;
    for (int i = 0; i < n_nodes; i++) {
        double max_tau = 0.0;
        for (int j = 0; j < n_nodes; j++)
            if (stig->pheromone[i][j] > max_tau)
                max_tau = stig->pheromone[i][j];
        if (max_tau > 1e-10) {
            int significant = 0;
            for (int j = 0; j < n_nodes; j++)
                if (stig->pheromone[i][j] >= lambda * max_tau)
                    significant++;
            total += significant;
            count++;
        }
    }
    return count > 0 ? total / count : 0.0;
}

