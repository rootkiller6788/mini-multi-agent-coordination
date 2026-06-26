#ifndef DIST_OPT_GRADIENT_H
#define DIST_OPT_GRADIENT_H

#include "dist_opt_core.h"

/* ============================================================================
 * Distributed Gradient Methods
 *
 * Extend gradient-based optimization to multi-agent settings where each
 * agent holds a local objective and communicates with neighbors.
 *
 * Key references:
 *   Nedic & Ozdaglar (2009) - Distributed Subgradient Methods
 *   Jakovetic, Xavier, Moura (2014) - Fast Distributed Gradient Methods
 *   Qu & Li (2018) - Accelerated Distributed Nesterov Gradient Descent
 *   Yuan, Ling, Yin (2016) - On the Convergence of Decentralized Gradient
 *     Descent (DGD)
 *   Li, Scaman, Bubeck, Lee, Massoulie (2017) - Optimal Decentralized
 *     Optimization (DADAO)
 * ============================================================================ */

/* --- Gradient Method Variants --- */

typedef enum {
    GRAD_DGD_FIXED,           /* DGD with fixed step size */
    GRAD_DGD_DIMINISHING,     /* DGD with diminishing step (Nedic-Ozdaglar) */
    GRAD_EXTRA,               /* EXTRA: Exact first-order algorithm */
    GRAD_DIGING,              /* Gradient tracking with inexact gradient */
    GRAD_NESTEROV,            /* Distributed Nesterov accelerated gradient */
    GRAD_HEAVY_BALL,          /* Heavy-ball momentum distributed gradient */
    GRAD_STOCHASTIC,          /* Stochastic gradient (SGD) */
    GRAD_VARIANCE_REDUCED,    /* SVRG/SAGA style variance reduction */
    GRAD_PROJECTED,           /* Projected gradient for constrained problems */
    GRAD_PROXIMAL             /* Proximal gradient for non-smooth terms */
} GradientMethod;

/* --- Gradient State --- */

typedef struct {
    DOProblem* problem;
    GradientMethod method;

    /* Current iterate for each agent */
    DOVector** x;
    DOVector** x_prev;        /* Previous iterate (momentum methods) */
    DOVector** gradient;      /* Local gradient cache */
    DOVector** y_tracker;     /* Gradient tracking variable (EXTRA/DIGing) */
    DOVector** dual_var;      /* Dual variables (primal-dual methods) */

    /* Step sizes */
    double* step_sizes;       /* Per-agent step sizes */
    double base_step_size;
    int step_size_rule;       /* 0=fixed, 1=sqrt, 2=1/k, 3=Nesterov */

    /* Momentum */
    double beta;              /* Momentum coefficient */
    double beta1;             /* Adam-style beta1 */
    double beta2;             /* Adam-style beta2 */

    /* Convergence tracking */
    double* loss_history;
    double* grad_norm_history;
    double* consensus_error_history;
    int* iteration_count;
    int history_length;
    int max_iterations;
    int current_iteration;

    double tolerance;
    bool converged;
} GradientState;

/* --- Create / Destroy --- */

GradientState* gradient_create(DOProblem* problem, GradientMethod method);
void           gradient_free(GradientState* gs);

/* --- Algorithm Execution --- */

/* One step of distributed gradient descent */
void gradient_step_dgd(GradientState* gs);

/* One step of distributed gradient descent with diminishing step size */
void gradient_step_dgd_diminishing(GradientState* gs);

/* One step of EXTRA algorithm (exact convergence with fixed step) */
void gradient_step_extra(GradientState* gs);

/* One step of DIGing (gradient tracking with fixed step size) */
void gradient_step_diging(GradientState* gs);

/* One step of distributed Nesterov accelerated gradient */
void gradient_step_nesterov(GradientState* gs);

/* One step of distributed heavy-ball method */
void gradient_step_heavy_ball(GradientState* gs);

/* One step of distributed projected gradient */
void gradient_step_projected(GradientState* gs);

/* One step of distributed proximal gradient (ISTA style) */
void gradient_step_proximal(GradientState* gs);

/* Run gradient method to convergence */
int  gradient_run(GradientState* gs);

/* --- Step Size Rules --- */

double gradient_step_size_fixed(double alpha0, int k);
double gradient_step_size_sqrt(double alpha0, int k);
double gradient_step_size_diminishing(double alpha0, int k);
double gradient_step_size_nesterov_rule(double L, double mu, int k);
double gradient_step_size_polyak(const DOVector* grad, double fx,
                                  double f_star, int k);

/* --- Gradient Computation --- */

void gradient_compute_local(GradientState* gs, int agent_id);
void gradient_compute_all(GradientState* gs);
double gradient_consensus_error(const GradientState* gs);
double gradient_max_norm(const GradientState* gs);

/* --- Accessors --- */

DOVector* gradient_get_x(const GradientState* gs, int agent);
DOVector* gradient_get_gradient(const GradientState* gs, int agent);
double    gradient_get_loss(const GradientState* gs, int agent);
void      gradient_get_history(const GradientState* gs,
                                double** loss, double** grad, int* len);

/* --- Advanced: Stochastic Distributed Gradient --- */

void gradient_step_sgd(GradientState* gs, int batch_size);
void gradient_step_sgd_momentum(GradientState* gs, int batch_size);
void gradient_step_svrg(GradientState* gs, int batch_size);

/* --- Advanced: Adaptive Methods --- */

void gradient_step_adam(GradientState* gs);
void gradient_step_adagrad(GradientState* gs);

/* --- Warm Restart --- */

void gradient_restart(GradientState* gs);
void gradient_cosine_restart(GradientState* gs, int period);

#endif /* DIST_OPT_GRADIENT_H */
