#ifndef DIST_OPT_CORE_H
#define DIST_OPT_CORE_H

#include <stdbool.h>
#include <stddef.h>

/* ============================================================================
 * Distributed Optimization Core Types and Primitives
 *
 * Foundational references:
 *   Bertsekas & Tsitsiklis - Parallel and Distributed Computation (1989)
 *   Boyd, Parikh, Chu, Peleato, Eckstein - Distributed Optimization and
 *     Statistical Learning via ADMM (2011)
 *   Nedic & Ozdaglar - Distributed Subgradient Methods for Multi-Agent
 *     Optimization (2009)
 *   Shi, Ling, Wu, Yin - EXTRA: An Exact First-Order Algorithm for
 *     Decentralized Consensus Optimization (2015)
 *   Tsitsiklis - Problems in Decentralized Decision Making (1989)
 *   Jakovetic, Xavier, Moura - Fast Distributed Gradient Methods (2014)
 *   Scaman, Bach, Bubeck, Lee, Massoulie - Optimal Algorithms for
 *     Decentralized Optimization (2017)
 * ============================================================================ */

/* --- Objective Function Types --- */

typedef enum {
    DO_FUNC_LINEAR,
    DO_FUNC_QUADRATIC,
    DO_FUNC_LOGISTIC,
    DO_FUNC_HUBER,
    DO_FUNC_L1,
    DO_FUNC_L2_SQUARED,
    DO_FUNC_ENTROPY,
    DO_FUNC_HINGE,
    DO_FUNC_ELASTIC_NET,
    DO_FUNC_CUSTOM
} DOFunctionType;

/* --- Problem Structure Types --- */

typedef enum {
    DO_PROBLEM_UNCONSTRAINED,
    DO_PROBLEM_BOX_CONSTRAINED,
    DO_PROBLEM_EQUALITY_CONSTRAINED,
    DO_PROBLEM_GENERAL_CONSTRAINED
} DOProblemClass;

typedef enum {
    DO_CONSENSUS_MEAN,
    DO_CONSENSUS_MAX,
    DO_CONSENSUS_MIN,
    DO_CONSENSUS_MEDIAN,
    DO_CONSENSUS_WEIGHTED
} DOConsensusType;

/* --- Algorithm Family --- */

typedef enum {
    DO_ALG_DGD,
    DO_ALG_SUBGRADIENT,
    DO_ALG_ADMM,
    DO_ALG_PRIMAL_DUAL,
    DO_ALG_EXTRA,
    DO_ALG_DIGING,
    DO_ALG_PUSH_SUM,
    DO_ALG_DUAL_AVERAGING,
    DO_ALG_PROXIMAL,
    DO_ALG_BLOCK_COORDINATE
} DOAlgorithmType;

/* --- Numeric Vector --- */

typedef struct {
    double* data;
    int dim;
} DOVector;

/* --- Numeric Matrix (row-major storage) --- */

typedef struct {
    double* data;
    int rows;
    int cols;
    int ld;
} DOMatrix;

/* --- Forward declarations --- */

typedef struct DOAgent DOAgent;
typedef struct DOProblem DOProblem;

/* --- Callback function types --- */

typedef double (*DOObjectiveFunc)(const DOVector* x, void* params);
typedef void   (*DOGradientFunc)(const DOVector* x, DOVector* grad, void* params);
typedef void   (*DOProximalFunc)(const DOVector* v, double rho, DOVector* out, void* params);

/* --- Objective Function Descriptor --- */

typedef struct {
    DOFunctionType type;
    DOObjectiveFunc eval;
    DOGradientFunc gradient;
    DOProximalFunc proximal;
    void* params;
    int n_variables;
    int n_local;
    bool is_strongly_convex;
    double mu_strong_convexity;
    bool is_lipschitz_gradient;
    double L_lipschitz;
} DOObjective;

/* --- Quadratic Objective Parameters --- */

typedef struct {
    DOMatrix* P;
    DOVector* q;
    double r;
} DOQuadraticParams;

/* --- Logistic Regression Parameters --- */

typedef struct {
    DOMatrix* X;
    double* y;
    int m_samples;
    int d_features;
    double lambda;
} DOLogisticParams;

/* --- Box Constraint Parameters --- */

typedef struct {
    double* lower;
    double* upper;
    int n;
} DOBoxConstraints;

/* --- Distributed Optimization Agent --- */

struct DOAgent {
    int agent_id;
    int n_peers;
    int* peer_ids;
    double* peer_weights;

    DOObjective* local_obj;

    DOVector* x;
    DOVector* x_prev;
    DOVector* gradient;
    DOVector* dual_var;

    double* aux_buffer;
    DOVector* y_tracker;
    double step_size;
    double momentum;

    double local_loss;
    double consensus_error;
    int iterations;

    double grad_norm;
    double primal_residual;
    double dual_residual;
};

/* --- Distributed Optimization Problem --- */

struct DOProblem {
    char* name;
    DOProblemClass problem_class;
    DOAlgorithmType algorithm;
    DOConsensusType consensus_type;

    int n_global;
    int n_agents;
    int max_iterations;

    double tol_primal;
    double tol_dual;
    double tol_gradient;

    DOAgent** agents;
    int agent_capacity;

    DOObjective* global_obj;

    DOBoxConstraints* box_constraints;
    DOMatrix* A_eq;
    DOVector* b_eq;

    DOMatrix* adjacency;
    DOMatrix* laplacian;
    DOMatrix* metropolis_weights;

    double base_step_size;
    double admm_rho;
    double momentum_beta;
    double consensus_weight;

    double* loss_history;
    double* consensus_history;
    double* grad_norm_history;
    int history_length;
    int history_capacity;
};

/* --- Communication Event --- */

typedef struct {
    int from_agent;
    int to_agent;
    int iteration;
    double* data;
    int data_dim;
} DOCommunication;

/* --- Core API: Memory Management --- */

DOProblem* do_problem_create(const char* name, int n_global, int n_agents);
void       do_problem_free(DOProblem* prob);

DOAgent*   do_agent_create(int id, int n_vars);
void       do_agent_free(DOAgent* agent);
void       do_agent_reset(DOAgent* agent);

/* --- Core API: Vector Operations --- */

DOVector*  do_vector_create(int dim);
DOVector*  do_vector_copy(const DOVector* src);
void       do_vector_free(DOVector* v);
void       do_vector_zero(DOVector* v);
void       do_vector_fill(DOVector* v, double val);
void       do_vector_scale(DOVector* v, double alpha);
void       do_vector_add(DOVector* a, const DOVector* b);
void       do_vector_sub(DOVector* a, const DOVector* b);
void       do_vector_axpy(double alpha, const DOVector* x, DOVector* y);
double     do_vector_dot(const DOVector* a, const DOVector* b);
double     do_vector_norm2(const DOVector* v);
double     do_vector_norm1(const DOVector* v);
double     do_vector_norm_inf(const DOVector* v);
double     do_vector_max(const DOVector* v);
double     do_vector_min(const DOVector* v);
int        do_vector_argmax(const DOVector* v);
int        do_vector_argmin(const DOVector* v);
void       do_vector_print(const DOVector* v, const char* label);
void       do_vector_clip(DOVector* v, double lower, double upper);
void       do_vector_soft_threshold(DOVector* v, double lambda);
void       do_vector_copy_data(const DOVector* src, DOVector* dst);

/* --- Core API: Matrix Operations --- */

DOMatrix*  do_matrix_create(int rows, int cols);
DOMatrix*  do_matrix_identity(int n);
DOMatrix*  do_matrix_copy(const DOMatrix* src);
void       do_matrix_free(DOMatrix* m);
void       do_matrix_set(DOMatrix* m, int i, int j, double val);
double     do_matrix_get(const DOMatrix* m, int i, int j);
void       do_matrix_mul_vec(const DOMatrix* A, const DOVector* x, DOVector* y);
void       do_matrix_transpose_mul_vec(const DOMatrix* A, const DOVector* x,
                                        DOVector* y);
void       do_matrix_add(DOMatrix* A, const DOMatrix* B);
void       do_matrix_scale(DOMatrix* A, double alpha);
double     do_matrix_norm_fro(const DOMatrix* A);
void       do_matrix_print(const DOMatrix* A, const char* label);
void       do_matrix_extract_diag(const DOMatrix* A, DOVector* diag);
void       do_matrix_set_diag(DOMatrix* A, const DOVector* diag);
void       do_matrix_diag_from_vec(const DOVector* v, DOMatrix* D);

/* --- Core API: Objective Functions --- */

DOObjective* do_objective_create(DOFunctionType type, int n_vars, void* params);
void         do_objective_free(DOObjective* obj);
double       do_objective_eval(const DOObjective* obj, const DOVector* x);
void         do_objective_gradient(const DOObjective* obj, const DOVector* x,
                                    DOVector* grad);
void         do_objective_proximal(const DOObjective* obj, const DOVector* v,
                                    double rho, DOVector* out);

DOObjective* do_objective_quadratic(const DOVector* q, const DOMatrix* P,
                                     double r, int n);
DOObjective* do_objective_logistic(const DOMatrix* X, const double* y,
                                    int m, int d, double lambda);
DOObjective* do_objective_l1(double lambda, int n);
DOObjective* do_objective_huber(double delta, int n);
DOObjective* do_objective_elastic_net(double alpha, double lambda, int n);

/* --- Core API: Problem Setup --- */

void do_problem_add_agent(DOProblem* prob, DOAgent* agent);
void do_problem_set_box_constraints(DOProblem* prob, double* lower,
                                     double* upper, int n);
void do_problem_set_adjacency(DOProblem* prob, const DOMatrix* adj);
void do_problem_set_step_size(DOProblem* prob, double alpha);
void do_problem_set_admm_rho(DOProblem* prob, double rho);
void do_problem_set_momentum(DOProblem* prob, double beta);

/* --- Core API: Initialization --- */

void do_problem_init_uniform(DOProblem* prob, double lower, double upper);
void do_problem_init_zeros(DOProblem* prob);
void do_problem_init_gaussian(DOProblem* prob, double mean, double std);

/* --- Core API: History Recording --- */

void do_problem_record_history(DOProblem* prob);
void do_problem_get_history(const DOProblem* prob, double** loss,
                             double** consensus, int* length);

/* --- Utility Functions --- */

double do_sigmoid(double x);
double do_logistic_loss(double y, double wx);
double do_huber_loss(double r, double delta);
double do_soft_threshold_scalar(double x, double lambda);
double do_proj_l1_ball(double* v, int n, double radius);
void   do_proj_l2_ball(const double* v, int n, double radius, double* out);
void   do_proj_simplex(double* v, int n);

#endif /* DIST_OPT_CORE_H */
