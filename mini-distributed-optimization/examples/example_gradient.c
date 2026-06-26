#include "dist_opt_core.h"
#include "dist_opt_consensus.h"
#include "dist_opt_gradient.h"
#include "dist_opt_topology.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Distributed Least Squares via DGD ===\n\n");

    int n_agents = 5;
    int n_vars = 3;
    int samples_per_agent = 20;

    double x_true[3] = {2.0, -1.0, 0.5};

    DOMatrix** A_local = (DOMatrix**)malloc(n_agents*sizeof(DOMatrix*));
    DOVector** b_local = (DOVector**)malloc(n_agents*sizeof(DOVector*));

    printf("Generating private data for %d agents...\n", n_agents);
    for(int i=0; i<n_agents; i++) {
        A_local[i] = do_matrix_create(samples_per_agent, n_vars);
        b_local[i] = do_vector_create(samples_per_agent);
        for(int s=0; s<samples_per_agent; s++) {
            for(int f=0; f<n_vars; f++)
                do_matrix_set(A_local[i], s, f,
                    2.0*((double)rand()/RAND_MAX - 0.5));
            double b_val = 0.0;
            for(int f=0; f<n_vars; f++)
                b_val += do_matrix_get(A_local[i], s, f)*x_true[f];
            b_val += 0.1*((double)rand()/RAND_MAX - 0.5);
            b_local[i]->data[s] = b_val;
        }
    }
    printf("True parameters: [%.2f, %.2f, %.2f]\n\n", x_true[0], x_true[1], x_true[2]);

    printf("Setting up distributed optimization...\n");
    DOProblem* prob = do_problem_create("least_squares", n_vars, n_agents);

    for(int i=0; i<n_agents; i++) {
        DOAgent* agent = do_agent_create(i, n_vars);
        DOVector* qi = do_vector_create(n_vars);
        DOMatrix* Pi = do_matrix_create(n_vars, n_vars);

        for(int r=0; r<n_vars; r++) {
            double q_val = 0.0;
            for(int s=0; s<samples_per_agent; s++) {
                double air = do_matrix_get(A_local[i], s, r);
                q_val -= air*b_local[i]->data[s];
                for(int c=0; c<n_vars; c++)
                    do_matrix_set(Pi, r, c,
                        do_matrix_get(Pi,r,c) + air*do_matrix_get(A_local[i], s, c));
            }
            qi->data[r] = q_val;
        }
        double ri = 0.5*do_vector_dot(b_local[i], b_local[i]);

        agent->local_obj = do_objective_quadratic(qi, Pi, ri, n_vars);
        agent->x->data[0] = 2.0*((double)rand()/RAND_MAX-0.5);
        agent->x->data[1] = 2.0*((double)rand()/RAND_MAX-0.5);
        agent->x->data[2] = 2.0*((double)rand()/RAND_MAX-0.5);

        do_problem_add_agent(prob, agent);
    }

    DOMatrix* adj = topology_cycle(n_agents);
    prob->adjacency = adj;
    prob->metropolis_weights = topology_metropolis_weights(adj);
    prob->base_step_size = 0.01;

    printf("\nRunning Distributed Gradient Descent...\n");
    GradientState* gs = gradient_create(prob, GRAD_DGD_FIXED);
    gs->max_iterations = 1000;

    double initial_loss = 0.0;
    for(int i=0; i<n_agents; i++)
        initial_loss += do_objective_eval(prob->agents[i]->local_obj, gs->x[i]);
    printf("Initial loss: %.6f\n", initial_loss);

    for(int iter=0; iter<gs->max_iterations; iter++) {
        gradient_step_dgd(gs);
        if(iter % 100 == 0 || iter == gs->max_iterations-1) {
            double loss = 0.0, ce = gradient_consensus_error(gs);
            for(int i=0; i<n_agents; i++)
                loss += do_objective_eval(prob->agents[i]->local_obj, gs->x[i]);
            printf("  Iter %4d: loss=%.6f, consensus_err=%.6e\n", iter, loss, ce);
        }
    }

    printf("\nFinal parameter estimates:\n");
    for(int i=0; i<n_agents; i++) {
        printf("  Agent %d: [%.4f, %.4f, %.4f]\n", i,
               gs->x[i]->data[0], gs->x[i]->data[1], gs->x[i]->data[2]);
    }
    double x_avg[3] = {0,0,0};
    for(int i=0; i<n_agents; i++)
        for(int f=0; f<3; f++)
            x_avg[f] += gs->x[i]->data[f];
    for(int f=0; f<3; f++) x_avg[f] /= n_agents;

    printf("\nAverage estimate: [%.4f, %.4f, %.4f]\n", x_avg[0], x_avg[1], x_avg[2]);
    printf("True parameters:  [%.4f, %.4f, %.4f]\n", x_true[0], x_true[1], x_true[2]);
    double err = sqrt(pow(x_avg[0]-x_true[0],2)+pow(x_avg[1]-x_true[1],2)+pow(x_avg[2]-x_true[2],2));
    printf("Estimation error (L2): %.6f\n", err);

    gradient_free(gs);
    do_problem_free(prob);
    for(int i=0; i<n_agents; i++) {
        do_matrix_free(A_local[i]);
        do_vector_free(b_local[i]);
    }
    free(A_local);
    free(b_local);

    printf("\nExample complete.\n");
    return 0;
}
