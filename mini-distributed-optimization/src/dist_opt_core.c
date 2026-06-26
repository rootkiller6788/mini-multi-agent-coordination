#include "dist_opt_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DO_HISTORY_DEFAULT 1000
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- Internal helpers ---- */
static double urand(void) { return (double)rand()/(double)RAND_MAX; }
static double gauss_rand(void) {
    double u1=urand(), u2=urand();
    return sqrt(-2.0*log(u1+1e-15))*cos(2.0*M_PI*u2);
}

/* ===== DOProblem ===== */
DOProblem* do_problem_create(const char* name, int n_global, int n_agents) {
    DOProblem* prob = (DOProblem*)calloc(1, sizeof(DOProblem));
    if(!prob) return NULL;
    prob->name = strdup(name);
    prob->n_global = n_global;
    prob->n_agents = 0;
    prob->max_iterations = 10000;
    prob->algorithm = DO_ALG_DGD;
    prob->consensus_type = DO_CONSENSUS_MEAN;
    prob->problem_class = DO_PROBLEM_UNCONSTRAINED;
    prob->tol_primal = 1e-4;
    prob->tol_dual = 1e-4;
    prob->tol_gradient = 1e-6;
    prob->base_step_size = 0.01;
    prob->admm_rho = 1.0;
    prob->momentum_beta = 0.0;
    prob->consensus_weight = 0.5;
    prob->agent_capacity = n_agents;
    prob->agents = (DOAgent**)calloc(n_agents, sizeof(DOAgent*));
    prob->history_capacity = DO_HISTORY_DEFAULT;
    prob->history_length = 0;
    prob->loss_history = (double*)malloc(DO_HISTORY_DEFAULT*sizeof(double));
    prob->consensus_history = (double*)malloc(DO_HISTORY_DEFAULT*sizeof(double));
    prob->grad_norm_history = (double*)malloc(DO_HISTORY_DEFAULT*sizeof(double));
    return prob;
}

void do_problem_free(DOProblem* prob) {
    if(!prob) return;
    free(prob->name);
    if(prob->agents) {
        for(int i=0; i<prob->n_agents; i++)
            if(prob->agents[i]) do_agent_free(prob->agents[i]);
        free(prob->agents);
    }
    if(prob->global_obj) do_objective_free(prob->global_obj);
    if(prob->box_constraints) {
        free(prob->box_constraints->lower);
        free(prob->box_constraints->upper);
        free(prob->box_constraints);
    }
    if(prob->A_eq) do_matrix_free(prob->A_eq);
    if(prob->b_eq) do_vector_free(prob->b_eq);
    if(prob->adjacency) do_matrix_free(prob->adjacency);
    if(prob->laplacian) do_matrix_free(prob->laplacian);
    if(prob->metropolis_weights) do_matrix_free(prob->metropolis_weights);
    free(prob->loss_history);
    free(prob->consensus_history);
    free(prob->grad_norm_history);
    free(prob);
}

void do_problem_add_agent(DOProblem* prob, DOAgent* agent) {
    if(!prob||!agent) return;
    if(prob->n_agents >= prob->agent_capacity) {
        int new_cap = prob->agent_capacity*2;
        prob->agents = (DOAgent**)realloc(prob->agents, new_cap*sizeof(DOAgent*));
        prob->agent_capacity = new_cap;
    }
    prob->agents[prob->n_agents++] = agent;
}

void do_problem_set_box_constraints(DOProblem* prob, double* lower,
                                     double* upper, int n) {
    if(!prob) return;
    if(!prob->box_constraints)
        prob->box_constraints = (DOBoxConstraints*)malloc(sizeof(DOBoxConstraints));
    prob->box_constraints->lower = (double*)malloc(n*sizeof(double));
    prob->box_constraints->upper = (double*)malloc(n*sizeof(double));
    prob->box_constraints->n = n;
    memcpy(prob->box_constraints->lower, lower, n*sizeof(double));
    memcpy(prob->box_constraints->upper, upper, n*sizeof(double));
    prob->problem_class = DO_PROBLEM_BOX_CONSTRAINED;
}

void do_problem_set_adjacency(DOProblem* prob, const DOMatrix* adj) {
    if(!prob||!adj) return;
    if(prob->adjacency) do_matrix_free(prob->adjacency);
    prob->adjacency = do_matrix_copy(adj);
}

void do_problem_set_step_size(DOProblem* prob, double alpha) {
    if(prob) prob->base_step_size = alpha;
}
void do_problem_set_admm_rho(DOProblem* prob, double rho) {
    if(prob) prob->admm_rho = rho;
}
void do_problem_set_momentum(DOProblem* prob, double beta) {
    if(prob) prob->momentum_beta = beta;
}

/* ===== DOAgent ===== */
DOAgent* do_agent_create(int id, int n_vars) {
    DOAgent* a = (DOAgent*)calloc(1, sizeof(DOAgent));
    if(!a) return NULL;
    a->agent_id = id;
    a->x = do_vector_create(n_vars);
    a->x_prev = do_vector_create(n_vars);
    a->gradient = do_vector_create(n_vars);
    a->dual_var = do_vector_create(n_vars);
    a->step_size = 0.01;
    return a;
}

void do_agent_free(DOAgent* a) {
    if(!a) return;
    free(a->peer_ids);
    free(a->peer_weights);
    do_vector_free(a->x);
    do_vector_free(a->x_prev);
    do_vector_free(a->gradient);
    do_vector_free(a->dual_var);
    free(a->aux_buffer);
    do_vector_free(a->y_tracker);
    free(a);
}

void do_agent_reset(DOAgent* a) {
    if(!a) return;
    do_vector_zero(a->x);
    do_vector_zero(a->x_prev);
    do_vector_zero(a->gradient);
    do_vector_zero(a->dual_var);
    if(a->y_tracker) do_vector_zero(a->y_tracker);
    a->local_loss = 0.0;
    a->consensus_error = 0.0;
    a->iterations = 0;
    a->grad_norm = 0.0;
}

/* ===== Initialization ===== */
void do_problem_init_uniform(DOProblem* prob, double lower, double upper) {
    if(!prob) return;
    double range = upper - lower;
    for(int i=0; i<prob->n_agents; i++) {
        if(!prob->agents[i]||!prob->agents[i]->x) continue;
        for(int j=0; j<prob->agents[i]->x->dim; j++)
            prob->agents[i]->x->data[j] = lower + urand()*range;
    }
}
void do_problem_init_zeros(DOProblem* prob) {
    if(!prob) return;
    for(int i=0; i<prob->n_agents; i++)
        if(prob->agents[i]&&prob->agents[i]->x)
            do_vector_zero(prob->agents[i]->x);
}
void do_problem_init_gaussian(DOProblem* prob, double mean, double std) {
    if(!prob) return;
    for(int i=0; i<prob->n_agents; i++) {
        if(!prob->agents[i]||!prob->agents[i]->x) continue;
        for(int j=0; j<prob->agents[i]->x->dim; j++)
            prob->agents[i]->x->data[j] = mean + std*gauss_rand();
    }
}

/* ===== History ===== */
void do_problem_record_history(DOProblem* prob) {
    if(!prob) return;
    if(prob->history_length >= prob->history_capacity) {
        int nc = prob->history_capacity*2;
        prob->loss_history = (double*)realloc(prob->loss_history, nc*sizeof(double));
        prob->consensus_history = (double*)realloc(prob->consensus_history, nc*sizeof(double));
        prob->grad_norm_history = (double*)realloc(prob->grad_norm_history, nc*sizeof(double));
        prob->history_capacity = nc;
    }
    double tl = 0.0;
    for(int i=0; i<prob->n_agents; i++)
        if(prob->agents[i]) tl += prob->agents[i]->local_loss;
    prob->loss_history[prob->history_length] = tl;
    double ce = 0.0;
    if(prob->n_agents > 1) {
        int cnt = 0;
        for(int i=0; i<prob->n_agents; i++) {
            for(int j=i+1; j<prob->n_agents; j++) {
                if(prob->agents[i]&&prob->agents[j]&&
                   prob->agents[i]->x&&prob->agents[j]->x) {
                    DOVector* diff = do_vector_copy(prob->agents[i]->x);
                    do_vector_sub(diff, prob->agents[j]->x);
                    ce += do_vector_norm2(diff);
                    do_vector_free(diff);
                    cnt++;
                }
            }
        }
        if(cnt>0) ce /= cnt;
    }
    prob->consensus_history[prob->history_length] = ce;
    double mg = 0.0;
    for(int i=0; i<prob->n_agents; i++) {
        if(prob->agents[i]&&prob->agents[i]->gradient) {
            double gn = do_vector_norm2(prob->agents[i]->gradient);
            if(gn>mg) mg = gn;
        }
    }
    prob->grad_norm_history[prob->history_length] = mg;
    prob->history_length++;
}

void do_problem_get_history(const DOProblem* prob, double** loss,
                             double** consensus, int* length) {
    if(!prob) return;
    if(loss) *loss = prob->loss_history;
    if(consensus) *consensus = prob->consensus_history;
    if(length) *length = prob->history_length;
}
