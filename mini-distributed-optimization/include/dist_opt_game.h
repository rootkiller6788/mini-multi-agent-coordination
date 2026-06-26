#ifndef DIST_OPT_GAME_H
#define DIST_OPT_GAME_H

#include "dist_opt_core.h"

/* ============================================================================
 * Game-Theoretic Distributed Optimization
 *
 * Multi-agent optimization viewed through the lens of game theory:
 * each agent is a player seeking to minimize its own cost, with
 * equilibrium concepts characterizing stable collective outcomes.
 *
 * Key references:
 *   Fudenberg & Tirole (1991) - Game Theory
 *   Basar & Olsder (1999) - Dynamic Noncooperative Game Theory
 *   Monderer & Shapley (1996) - Potential Games
 *   Li & Marden (2013) - Designing Games for Distributed Optimization
 *   Nisan, Roughgarden, Tardos, Vazirani (2007) - Algorithmic Game Theory
 *   Facchinei & Pang (2003) - Finite-Dimensional Variational Inequalities
 * ============================================================================ */

/* --- Game Types --- */

typedef enum {
    GAME_POTENTIAL,           /* Potential game: exists potential function */
    GAME_CONVEX,              /* Convex game: payoffs are convex in own action */
    GAME_AGGREGATIVE,         /* Aggregative game: payoff depends on aggregate */
    GAME_NETWORK,             /* Network game: payoff from graph neighbors */
    GAME_BAYESIAN,            /* Incomplete information (Bayesian game) */
    GAME_STOCHASTIC,          /* Stochastic game (Markov game) */
    GAME_MEAN_FIELD           /* Mean-field game (infinite population limit) */
} GameType;

/* --- Equilibrium Concepts --- */

typedef enum {
    EQ_NASH_PURE,             /* Pure-strategy Nash equilibrium */
    EQ_NASH_MIXED,            /* Mixed-strategy Nash equilibrium */
    EQ_CORRELATED,            /* Correlated equilibrium */
    EQ_COARSE_CORRELATED,     /* Coarse correlated equilibrium */
    EQ_STACKELBERG,           /* Stackelberg (leader-follower) equilibrium */
    EQ_WARDROP,               /* Wardrop equilibrium (non-atomic routing) */
    EQ_EPSILON_NASH,          /* Approximate (epsilon-) Nash equilibrium */
    EQ_VARIATIONAL            /* Variational equilibrium (VI formulation) */
} EquilibriumType;

/* --- Player Representation --- */

typedef struct {
    int player_id;
    int n_actions;            /* Number of pure actions (discrete) */
    int action_dim;           /* Dimension of continuous action space */

    /* Continuous action */
    DOVector* action;         /* Current action */
    DOVector* action_best;    /* Best response action */
    DOVector* gradient;       /* Gradient of cost w.r.t. action */

    /* Cost function (player wants to minimize this) */
    DOObjective* cost_func;

    /* Action constraints */
    double* action_lower;
    double* action_upper;

    /* Beliefs about others (for Bayesian games) */
    double* beliefs;

    /* Regret tracking */
    double cumulative_cost;
    double regret;
    double* action_history;
    int history_len;

    /* Learning state */
    double step_size;
    double temperature;       /* For smooth fictitious play */
} GamePlayer;

/* --- Game Instance --- */

typedef struct {
    char* name;
    GameType type;
    EquilibriumType eq_target;

    int n_players;
    int total_action_dim;

    GamePlayer** players;

    /* Potential function (for potential games) */
    DOObjective* potential;

    /* Aggregate statistics */
    DOVector* aggregate_action;
    DOVector* social_cost;

    /* Network structure (for network games) */
    DOMatrix* adjacency;
    DOMatrix* influence_matrix;

    /* Convergence tracking */
    double* nash_gap_history;
    double* social_cost_history;
    double* regret_history;
    int history_length;
    int history_capacity;

    double epsilon_eq;        /* Epsilon-Nash tolerance */
    int max_iterations;
    int current_iteration;
    bool converged;
} GameInstance;

/* --- Create / Destroy --- */

GameInstance* game_create(const char* name, GameType type, int n_players);
void          game_free(GameInstance* game);

GamePlayer*   game_player_create(int id, int action_dim);
void          game_player_free(GamePlayer* player);

/* --- Player Setup --- */

void game_player_set_cost(GamePlayer* player, DOObjective* cost);
void game_player_set_bounds(GamePlayer* player, const double* lower,
                             const double* upper, int dim);
void game_player_set_action(GamePlayer* player, const DOVector* action);

/* --- Best Response Computation --- */

/* Compute best response for convex games (gradient descent on cost) */
void game_best_response_gradient(GamePlayer* player, int max_iters);

/* Compute best response analytically for quadratic costs */
void game_best_response_quadratic(GamePlayer* player,
                                   const DOMatrix* Q, const DOVector* c);

/* Compute best response for a network game */
void game_best_response_network(GamePlayer* player,
                                 const DOVector* neighbor_actions);

/* --- Nash Equilibrium Solvers --- */

/* Best-response dynamics for potential games (converges to Nash) */
void game_best_response_dynamics(GameInstance* game);

/* Fictitious play: play best response to empirical distribution */
void game_fictitious_play(GameInstance* game);

/* Gradient play: simultaneous gradient descent (Rosen 1965) */
void game_gradient_play(GameInstance* game);

/* No-regret learning: multiplicative weights / Hedge */
void game_no_regret_hedge(GameInstance* game);

/* Online mirror descent for continuous action games */
void game_online_mirror_descent(GameInstance* game);

/* Variational inequality approach (forward-backward splitting) */
void game_vi_forward_backward(GameInstance* game);

/* --- Equilibrium Verification --- */

/* Check if current strategy profile is an epsilon-Nash equilibrium */
bool game_is_epsilon_nash(GameInstance* game);

/* Compute Nash gap: max_i{ cost_i - min_{a_i} cost_i(a_i, a_{-i}) } */
double game_compute_nash_gap(GameInstance* game);

/* Compute exploitability in zero-sum games */
double game_exploitability(const GameInstance* game);

/* Verify variational inequality condition */
bool game_verify_vi(const GameInstance* game, double tol);

/* --- Social Welfare and Efficiency --- */

double game_social_cost(const GameInstance* game);
double game_price_of_anarchy_bound(const GameInstance* game);
double game_price_of_stability_bound(const GameInstance* game);

/* --- Accessors --- */

void game_record_history(GameInstance* game);
void game_get_history(const GameInstance* game, double** nash_gap,
                       double** social_cost, int* len);

/* --- Utility: Mixed Strategy Operations --- */

void   game_sample_mixed(const double* distribution, int n_actions,
                          int* sampled_action);
double game_expected_payoff(const double* distribution,
                             const double* payoffs, int n_actions);
void   game_regret_matching(double* regrets, int n_actions,
                             double* distribution);

/* --- Distributed Learning in Games --- */

/* Distributed fictitious play over network */
void game_distributed_fictitious_play(GameInstance* game);

/* Distributed gradient play with consensus */
void game_distributed_gradient_play(GameInstance* game);

/* Log-linear learning (Blume 1993) for potential games */
void game_log_linear_learning(GameInstance* game);

#endif /* DIST_OPT_GAME_H */
