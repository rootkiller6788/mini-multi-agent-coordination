#ifndef DIST_OPT_ADMM_H
#define DIST_OPT_ADMM_H

#include "dist_opt_core.h"

/* ============================================================================
 * Distributed ADMM (Alternating Direction Method of Multipliers)
 *
 * ADMM decomposes a global optimization problem into local subproblems
 * solved by each agent, coordinated through a consensus constraint.
 *
 * Core references:
 *   Boyd, Parikh, Chu, Peleato, Eckstein (2011) - Distributed Optimization
 *     and Statistical Learning via the ADMM
 *   Bertsekas & Tsitsiklis (1989) - Parallel and Distributed Computation
 *   Gabay & Mercier (1976) - A Dual Algorithm for the Solution of Nonlinear
 *     Variational Problems
 *   Glowinski & Marroco (1975) - Sur l'approximation par elements finis
 *     et la resolution par penalisation-dualite
 *   Shi, Ling, Yuan, Wu, Yin (2014) - On the Linear Convergence of the
 *     ADMM in Decentralized Consensus Optimization
 *   Mota, Xavier, Aguiar, Puschel (2013) - D-ADMM: A Communication-Efficient
 *     Distributed Algorithm
 * ============================================================================ */

/* --- ADMM Variants --- */

typedef enum {
    ADMM_CONSENSUS,           /* Standard consensus ADMM */
    ADMM_SHARING,             /* Sharing problem ADMM */
    ADMM_CENTRALIZED,         /* Centralized master-worker ADMM */
    ADMM_DISTRIBUTED_CONSENSUS, /* Fully decentralized consensus ADMM */
    ADMM_ASYNC,               /* Asynchronous ADMM */
    ADMM_STOCHASTIC,          /* Stochastic ADMM (online/stochastic subproblem) */
    ADMM_PROXIMAL,            /* Proximal ADMM with additional regularization */
    ADMM_LINEARIZED,          /* Linearized ADMM for separable objectives */
    ADMM_OVERLAPPING,         /* Overlapping group ADMM */
    ADMM_MONOTONE_OPERATOR    /* ADMM as monotone operator splitting */
} ADMMVariant;

/* --- ADMM State per Agent --- */

typedef struct {
    int agent_id;

    /* Primal variables */
    DOVector* x;              /* Local primal variable */
    DOVector* x_prev;
    DOVector* z;              /* Consensus variable (global) */
    DOVector* z_prev;

    /* Dual variable (scaled) */
    DOVector* u;              /* Scaled dual variable u = y/rho */

    /* Local gradient and objective components */
    DOVector* grad_local;
    DOVector* grad_augmented;
    double local_obj_val;
    double augmented_obj_val;

    /* Proximal term for local step */
    double prox_weight;

    /* Convergence metrics */
    double primal_residual;
    double dual_residual;
    double rho_local;
} ADMMAgentState;

/* --- ADMM Global State --- */

typedef struct {
    DOProblem* problem;
    ADMMVariant variant;

    /* Agent states */
    ADMMAgentState** agents;
    int n_agents;
    int n_vars;

    /* Penalty parameter */
    double rho;               /* Base penalty parameter */
    double* rho_per_agent;    /* Per-agent adaptive penalty */
    double rho_min;
    double rho_max;

    /* Relaxation parameter (over-relaxation: 1.0-1.8) */
    double alpha_relax;

    /* Convergence tolerances */
    double abs_tol;
    double rel_tol;
    double max_primal_residual;
    double max_dual_residual;

    /* Iteration tracking */
    int max_iterations;
    int current_iteration;
    bool converged;

    /* History */
    double* primal_residual_history;
    double* dual_residual_history;
    double* objective_history;
    int history_length;
    int history_capacity;

    /* Communication matrix */
    DOMatrix* communication_weights;
} ADMMState;

/* --- Create / Destroy --- */

ADMMState* admm_create(DOProblem* problem, ADMMVariant variant);
void       admm_free(ADMMState* as);
void       admm_reset(ADMMState* as);

/* --- Core ADMM Iterations --- */

/* Standard consensus ADMM update (x-minimization step) */
void admm_update_x(ADMMState* as, int agent_id);

/* Standard consensus ADMM update (z-minimization / averaging step) */
void admm_update_z(ADMMState* as, int agent_id);

/* Standard consensus ADMM update (dual update / price adjustment) */
void admm_update_u(ADMMState* as, int agent_id);

/* Full consensus ADMM iteration for all agents */
void admm_step_consensus(ADMMState* as);

/* Decentralized ADMM (no central coordinator, pairwise communication) */
void admm_step_decentralized(ADMMState* as);

/* Sharing ADMM (resource allocation with separable objective) */
void admm_step_sharing(ADMMState* as);

/* Proximal ADMM (with quadratic regularization on x-update) */
void admm_step_proximal(ADMMState* as);

/* Linearized ADMM (avoid solving subproblem by linearizing) */
void admm_step_linearized(ADMMState* as);

/* --- Run to Convergence --- */

int  admm_run(ADMMState* as);

/* --- Adaptive Penalty Parameter --- */

void admm_adapt_rho(ADMMState* as);
void admm_adapt_rho_per_agent(ADMMState* as);

/* --- Residual Computation --- */

void   admm_compute_residuals(ADMMState* as);
double admm_get_primal_residual(const ADMMState* as);
double admm_get_dual_residual(const ADMMState* as);
bool   admm_check_convergence(ADMMState* as);

/* --- Accessors --- */

DOVector* admm_get_x(const ADMMState* as, int agent);
DOVector* admm_get_z(const ADMMState* as, int agent);
DOVector* admm_get_u(const ADMMState* as, int agent);
double    admm_get_objective(const ADMMState* as);
void      admm_get_history(const ADMMState* as, double** primal,
                            double** dual, double** obj, int* len);

/* --- ADMM for Specific Problem Classes --- */

/* ADMM for distributed LASSO (L1-regularized least squares) */
void admm_lasso_x_update(ADMMState* as, int agent_id, double lambda);

/* ADMM for distributed SVM (hinge loss) */
void admm_svm_x_update(ADMMState* as, int agent_id, double C_param);

/* ADMM for distributed logistic regression */
void admm_logistic_x_update(ADMMState* as, int agent_id);

/* ADMM for distributed quadratic programming */
void admm_qp_x_update(ADMMState* as, int agent_id);

/* --- Warm Start and Continuation --- */

void admm_warm_start(ADMMState* as, const DOVector** initial_x);
void admm_continuation(ADMMState* as, double rho_initial, double rho_final,
                        int stages);

#endif /* DIST_OPT_ADMM_H */
