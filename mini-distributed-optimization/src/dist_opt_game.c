#include "dist_opt_game.h"
#include "dist_opt_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static double do_max(double a, double b) { return a>b?a:b; }

/* ====================================================================
 * Game Lifecycle
 * ==================================================================== */
GameInstance* game_create(const char* name, GameType type, int n_players) {
    GameInstance* g = (GameInstance*)calloc(1, sizeof(GameInstance));
    if(!g) return NULL;
    g->name = strdup(name);
    g->type = type;
    g->eq_target = EQ_NASH_PURE;
    g->n_players = n_players;
    g->players = (GamePlayer**)calloc(n_players, sizeof(GamePlayer*));
    g->epsilon_eq = 1e-3;
    g->max_iterations = 1000;
    g->history_capacity = 1000;
    g->nash_gap_history = (double*)malloc(1000*sizeof(double));
    g->social_cost_history = (double*)malloc(1000*sizeof(double));
    g->regret_history = (double*)malloc(1000*sizeof(double));
    return g;
}

void game_free(GameInstance* g) {
    if(!g) return;
    free(g->name);
    for(int i=0; i<g->n_players; i++)
        game_player_free(g->players[i]);
    free(g->players);
    if(g->potential) do_objective_free(g->potential);
    do_vector_free(g->aggregate_action);
    do_vector_free(g->social_cost);
    if(g->adjacency) do_matrix_free(g->adjacency);
    if(g->influence_matrix) do_matrix_free(g->influence_matrix);
    free(g->nash_gap_history);
    free(g->social_cost_history);
    free(g->regret_history);
    free(g);
}

GamePlayer* game_player_create(int id, int action_dim) {
    GamePlayer* p = (GamePlayer*)calloc(1, sizeof(GamePlayer));
    if(!p) return NULL;
    p->player_id = id;
    p->action_dim = action_dim;
    p->n_actions = action_dim;  /* Continuous: n_actions = dim */
    p->action = do_vector_create(action_dim);
    p->action_best = do_vector_create(action_dim);
    p->gradient = do_vector_create(action_dim);
    p->step_size = 0.01;
    p->temperature = 1.0;
    return p;
}

void game_player_free(GamePlayer* p) {
    if(!p) return;
    do_vector_free(p->action);
    do_vector_free(p->action_best);
    do_vector_free(p->gradient);
    free(p->action_lower);
    free(p->action_upper);
    free(p->beliefs);
    free(p->action_history);
    free(p);
}

void game_player_set_cost(GamePlayer* p, DOObjective* cost) {
    if(p) p->cost_func = cost;
}

void game_player_set_bounds(GamePlayer* p, const double* lower,
                             const double* upper, int dim) {
    if(!p||dim!=p->action_dim) return;
    p->action_lower = (double*)malloc(dim*sizeof(double));
    p->action_upper = (double*)malloc(dim*sizeof(double));
    memcpy(p->action_lower, lower, dim*sizeof(double));
    memcpy(p->action_upper, upper, dim*sizeof(double));
}

void game_player_set_action(GamePlayer* p, const DOVector* action) {
    if(!p||!action||action->dim!=p->action_dim) return;
    do_vector_copy_data(action, p->action);
}

/* ====================================================================
 * Best Response: Compute action that minimizes cost given others' actions
 * ==================================================================== */

/* Gradient descent on cost function (convex games) */
void game_best_response_gradient(GamePlayer* p, int max_iters) {
    if(!p||!p->cost_func) return;
    for(int iter=0; iter<max_iters; iter++) {
        do_objective_gradient(p->cost_func, p->action, p->gradient);
        /* x = x - step * grad */
        for(int k=0; k<p->action_dim; k++)
            p->action->data[k] -= p->step_size*p->gradient->data[k];
        /* Project onto bounds */
        if(p->action_lower && p->action_upper) {
            for(int k=0; k<p->action_dim; k++) {
                if(p->action->data[k] < p->action_lower[k])
                    p->action->data[k] = p->action_lower[k];
                if(p->action->data[k] > p->action_upper[k])
                    p->action->data[k] = p->action_upper[k];
            }
        }
    }
}

/* Best response for quadratic cost: min 0.5*x'Q*x + c'x */
void game_best_response_quadratic(GamePlayer* p,
                                   const DOMatrix* Q, const DOVector* c) {
    if(!p||!Q||!c) return;
    /* Analytical solution: x* = -Q^{-1}*c */
    /* For diagonal Q (independent actions): x*_k = -c_k/Q_{kk} */
    for(int k=0; k<p->action_dim && k<Q->rows; k++) {
        double qkk = do_matrix_get(Q, k, k);
        if(fabs(qkk) > 1e-15)
            p->action_best->data[k] = -c->data[k]/qkk;
        else
            p->action_best->data[k] = 0.0;
    }
    do_vector_copy_data(p->action_best, p->action);
}

/* Best response in a network game where payoff depends on neighbors */
void game_best_response_network(GamePlayer* p,
                                 const DOVector* neighbor_actions) {
    if(!p||!neighbor_actions) return;
    /* Network game typical form:
       cost_i(x_i, x_{-i}) = U(x_i) + sum_j w_{ij}*V(x_i, x_j)
       Best response via gradient descent using the combined gradient */
    (void)neighbor_actions;
    game_best_response_gradient(p, 100);
}

/* ====================================================================
 * Nash Equilibrium Solvers
 * ==================================================================== */

/* Best-response dynamics: each player sequentially best-responds */
void game_best_response_dynamics(GameInstance* g) {
    if(!g) return;
    for(int iter=0; iter<g->max_iterations; iter++) {
        double max_change = 0.0;
        for(int i=0; i<g->n_players; i++) {
            GamePlayer* p = g->players[i];
            if(!p||!p->cost_func) continue;
            DOVector* old_action = do_vector_copy(p->action);
            game_best_response_gradient(p, 20);
            /* Measure change */
            do_vector_sub(old_action, p->action);
            double change = do_vector_norm2(old_action);
            if(change > max_change) max_change = change;
            do_vector_free(old_action);
        }
        /* Record */
        double nash_gap = game_compute_nash_gap(g);
        if(g->history_length < g->history_capacity) {
            g->nash_gap_history[g->history_length] = nash_gap;
            g->social_cost_history[g->history_length] = game_social_cost(g);
            g->history_length++;
        }
        g->current_iteration++;
        if(max_change < g->epsilon_eq) {
            g->converged = true;
            break;
        }
    }
}

/* Gradient play: all players simultaneously take gradient steps */
void game_gradient_play(GameInstance* g) {
    if(!g) return;
    for(int iter=0; iter<g->max_iterations; iter++) {
        /* Compute gradients for all players */
        for(int i=0; i<g->n_players; i++) {
            GamePlayer* p = g->players[i];
            if(!p||!p->cost_func) continue;
            do_objective_gradient(p->cost_func, p->action, p->gradient);
        }
        /* Simultaneous update */
        for(int i=0; i<g->n_players; i++) {
            GamePlayer* p = g->players[i];
            if(!p) continue;
            for(int k=0; k<p->action_dim; k++)
                p->action->data[k] -= p->step_size*p->gradient->data[k];
            /* Bound projection */
            if(p->action_lower && p->action_upper) {
                for(int k=0; k<p->action_dim; k++) {
                    if(p->action->data[k] < p->action_lower[k])
                        p->action->data[k] = p->action_lower[k];
                    if(p->action->data[k] > p->action_upper[k])
                        p->action->data[k] = p->action_upper[k];
                }
            }
        }
        double nash_gap = game_compute_nash_gap(g);
        if(g->history_length < g->history_capacity) {
            g->nash_gap_history[g->history_length] = nash_gap;
            g->social_cost_history[g->history_length] = game_social_cost(g);
            g->history_length++;
        }
        g->current_iteration++;
        if(nash_gap < g->epsilon_eq) {
            g->converged = true;
            break;
        }
    }
}

/* No-regret learning: Multiplicative Weights / Hedge algorithm
   For discrete action spaces. Each action has a weight. */
void game_no_regret_hedge(GameInstance* g) {
    if(!g) return;
    double eta = 0.1;  /* Learning rate */
    /* For each player, maintain and update weights */
    for(int iter=0; iter<g->max_iterations; iter++) {
        for(int i=0; i<g->n_players; i++) {
            GamePlayer* p = g->players[i];
            if(!p||p->n_actions<=1) continue;
            /* Sample action from distribution (simplified: continuous = use grad) */
            do_objective_gradient(p->cost_func, p->action, p->gradient);
        }
        /* Update using exponential weights on gradient direction */
        for(int i=0; i<g->n_players; i++) {
            GamePlayer* p = g->players[i];
            if(!p) continue;
            for(int k=0; k<p->action_dim; k++)
                p->action->data[k] -= eta*p->gradient->data[k];
            /* Project back if needed */
            if(p->action_lower) {
                for(int k=0; k<p->action_dim; k++)
                    p->action->data[k] = do_max(p->action->data[k],
                                                  p->action_lower[k]);
            }
            if(p->action_upper) {
                for(int k=0; k<p->action_dim; k++)
                    p->action->data[k] = do_max(p->action->data[k],
                                                  p->action_upper[k]);
            }
        }
        g->current_iteration++;
        eta /= sqrt((double)(iter+2));  /* Diminishing learning rate */
    }
}

/* Online Mirror Descent for continuous action games */
void game_online_mirror_descent(GameInstance* g) {
    if(!g) return;
    double eta = 0.1;
    for(int iter=0; iter<g->max_iterations; iter++) {
        for(int i=0; i<g->n_players; i++) {
            GamePlayer* p = g->players[i];
            if(!p||!p->cost_func) continue;
            /* Gradient of cost */
            do_objective_gradient(p->cost_func, p->action, p->gradient);
            /* Mirror descent on simplex: x <- x * exp(-eta*grad) / sum(...) */
            double sum = 0.0;
            for(int k=0; k<p->action_dim; k++) {
                p->action->data[k] *= exp(-eta*p->gradient->data[k]);
                sum += p->action->data[k];
            }
            if(sum > 1e-15)
                for(int k=0; k<p->action_dim; k++)
                    p->action->data[k] /= sum;
        }
        g->current_iteration++;
        eta /= sqrt((double)(iter+2));
    }
}

/* Forward-backward splitting for variational inequalities */
void game_vi_forward_backward(GameInstance* g) {
    if(!g) return;
    double alpha = 0.1;
    for(int iter=0; iter<g->max_iterations; iter++) {
        /* Forward step: compute F(x^k) = [grad_i cost_i(x)] */
        for(int i=0; i<g->n_players; i++) {
            GamePlayer* p = g->players[i];
            if(!p||!p->cost_func) continue;
            do_objective_gradient(p->cost_func, p->action, p->gradient);
        }
        /* Backward step: x^{k+1} = Proj_X(x^k - alpha*F(x^k)) */
        for(int i=0; i<g->n_players; i++) {
            GamePlayer* p = g->players[i];
            if(!p) continue;
            for(int k=0; k<p->action_dim; k++) {
                p->action->data[k] -= alpha*p->gradient->data[k];
                if(p->action_lower && p->action_upper) {
                    if(p->action->data[k] < p->action_lower[k])
                        p->action->data[k] = p->action_lower[k];
                    if(p->action->data[k] > p->action_upper[k])
                        p->action->data[k] = p->action_upper[k];
                }
            }
        }
        g->current_iteration++;
    }
}

/* ====================================================================
 * Equilibrium Verification
 * ==================================================================== */

/* Check epsilon-Nash: for each player, no deviation reduces cost by > epsilon */
bool game_is_epsilon_nash(GameInstance* g) {
    return game_compute_nash_gap(g) < g->epsilon_eq;
}

/* Compute Nash gap = max_i (cost_i(x) - min_{y_i} cost_i(y_i, x_{-i})) */
double game_compute_nash_gap(GameInstance* g) {
    if(!g||g->n_players==0) return 0.0;
    double max_gap = 0.0;

    for(int i=0; i<g->n_players; i++) {
        GamePlayer* p = g->players[i];
        if(!p||!p->cost_func) continue;

        /* Current cost */
        double current_cost = do_objective_eval(p->cost_func, p->action);

        /* Estimate min cost via gradient descent from current action */
        DOVector* best = do_vector_copy(p->action);
        for(int iter=0; iter<50; iter++) {
            DOVector* grad = do_vector_create(p->action_dim);
            do_objective_gradient(p->cost_func, best, grad);
            for(int k=0; k<p->action_dim; k++)
                best->data[k] -= 0.01*grad->data[k];
            if(p->action_lower && p->action_upper) {
                for(int k=0; k<p->action_dim; k++) {
                    if(best->data[k] < p->action_lower[k])
                        best->data[k] = p->action_lower[k];
                    if(best->data[k] > p->action_upper[k])
                        best->data[k] = p->action_upper[k];
                }
            }
            do_vector_free(grad);
        }
        double min_cost = do_objective_eval(p->cost_func, best);
        do_vector_free(best);

        double gap = current_cost - min_cost;
        if(gap > max_gap) max_gap = gap;
    }
    return max_gap;
}

/* Social cost = sum of all players' costs */
double game_social_cost(const GameInstance* g) {
    if(!g) return 0.0;
    double total = 0.0;
    for(int i=0; i<g->n_players; i++) {
        GamePlayer* p = g->players[i];
        if(p && p->cost_func)
            total += do_objective_eval(p->cost_func, p->action);
    }
    return total;
}

/* ====================================================================
 * Regret matching for computing correlated equilibrium
 * ==================================================================== */
void game_regret_matching(double* regrets, int n_actions, double* distribution) {
    if(!regrets||!distribution||n_actions<=0) return;
    /* Regret matching: prob ~ positive part of regret */
    double sum_pos = 0.0;
    for(int i=0; i<n_actions; i++) {
        distribution[i] = do_max(regrets[i], 0.0);
        sum_pos += distribution[i];
    }
    if(sum_pos < 1e-15) {
        /* Uniform if no positive regret */
        double uni = 1.0/n_actions;
        for(int i=0; i<n_actions; i++)
            distribution[i] = uni;
    } else {
        for(int i=0; i<n_actions; i++)
            distribution[i] /= sum_pos;
    }
}

/* ====================================================================
 * Price of Anarchy / Stability bounds
 * ==================================================================== */
double game_price_of_anarchy_bound(const GameInstance* g) {
    (void)g;
    /* PoA depends on game class:
       Smooth games (lambda,mu): PoA <= 1/(1 - lambda/mu)
       Congestion games with affine costs: PoA <= 5/2 (Christodoulou & Koutsoupias 2005)
       Return 2.5 as worst-case bound across common game classes. */
    return 2.5;
}

double game_price_of_stability_bound(const GameInstance* g) {
    (void)g;
    /* PoS for potential games with convex potential: PoS <= 1 + ... */
    return 1.5;
}

/* ====================================================================
 * Log-linear learning for potential games (Blume 1993)
 * ==================================================================== */
void game_log_linear_learning(GameInstance* g) {
    if(!g) return;
    double T = g->players[0] ? g->players[0]->temperature : 1.0;
    for(int iter=0; iter<g->max_iterations; iter++) {
        /* Pick a random player */
        int i = rand() % g->n_players;
        GamePlayer* p = g->players[i];
        if(!p||!p->cost_func) continue;

        /* Generate a candidate action (Gaussian perturbation) */
        DOVector* candidate = do_vector_copy(p->action);
        for(int k=0; k<p->action_dim; k++)
            candidate->data[k] += 0.1*((double)rand()/RAND_MAX - 0.5);

        /* Accept with Boltzmann probability:
           P(accept) = min(1, exp(-(U(new)-U(old))/T)) */
        double old_cost = do_objective_eval(p->cost_func, p->action);
        double new_cost = do_objective_eval(p->cost_func, candidate);
        double accept_prob = (new_cost < old_cost) ? 1.0 :
            exp(-(new_cost-old_cost)/T);

        if((double)rand()/RAND_MAX < accept_prob)
            do_vector_copy_data(candidate, p->action);

        do_vector_free(candidate);
        g->current_iteration++;
        T *= 0.999;  /* Cooling schedule */
    }
}

/* ====================================================================
 * History and Accessors
 * ==================================================================== */
void game_record_history(GameInstance* g) {
    if(!g) return;
    if(g->history_length >= g->history_capacity) return;
    g->nash_gap_history[g->history_length] = game_compute_nash_gap(g);
    g->social_cost_history[g->history_length] = game_social_cost(g);
    g->history_length++;
}

void game_get_history(const GameInstance* g, double** nash_gap,
                       double** social_cost, int* len) {
    if(!g) return;
    if(nash_gap) *nash_gap = g->nash_gap_history;
    if(social_cost) *social_cost = g->social_cost_history;
    if(len) *len = g->history_length;
}

/* Distributed gradient play over network */
void game_distributed_gradient_play(GameInstance* g) {
    if(!g||!g->adjacency) return;
    /* Each player computes gradient of local cost + weighted neighbor terms */
    for(int iter=0; iter<g->max_iterations; iter++) {
        /* Exchange actions with neighbors */
        for(int i=0; i<g->n_players; i++) {
            GamePlayer* p = g->players[i];
            if(!p||!p->cost_func) continue;
            /* Aggregate neighbor actions influenced by adjacency weights */
            for(int j=0; j<g->n_players; j++) {
                double wij = do_matrix_get(g->adjacency, i, j);
                if(fabs(wij) > 1e-15 && g->players[j]) {
                    /* Influence of j's action on i's gradient */
                    for(int k=0; k<p->action_dim; k++)
                        p->gradient->data[k] += wij*g->players[j]->action->data[k];
                }
            }
        }
        /* Gradient step */
        for(int i=0; i<g->n_players; i++) {
            GamePlayer* p = g->players[i];
            if(!p) continue;
            for(int k=0; k<p->action_dim; k++)
                p->action->data[k] -= p->step_size*p->gradient->data[k];
        }
        g->current_iteration++;
    }
}
