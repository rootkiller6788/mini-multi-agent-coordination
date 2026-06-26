#include "dist_opt_core.h"
#include "dist_opt_admm.h"
#include "dist_opt_topology.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Distributed LASSO via Consensus ADMM ===\n\n");

    int n_agents = 4;
    int n_features = 5;
    int samples_per_agent = 15;

    double x_true[5] = {3.0, 0.0, 0.0, -2.0, 0.0};
    double lambda = 1.0;

    printf("True sparse parameters: [");
    for(int f=0; f<n_features; f++) printf("%.1f%s", x_true[f], f<n_features-1?", ":"");
    printf("]\n\n");

    DOMatrix** A_local = (DOMatrix**)malloc(n_agents*sizeof(DOMatrix*));
    DOVector** b_local = (DOVector**)malloc(n_agents*sizeof(DOVector*));

    for(int i=0; i<n_agents; i++) {
        A_local[i] = do_matrix_create(samples_per_agent, n_features);
        b_local[i] = do_vector_create(samples_per_agent);
        for(int s=0; s<samples_per_agent; s++) {
            for(int f=0; f<n_features; f++)
                do_matrix_set(A_local[i], s, f,
                    2.0*((double)rand()/RAND_MAX - 0.5));
            double bv = 0.0;
            for(int f=0; f<n_features; f++)
                bv += do_matrix_get(A_local[i], s, f)*x_true[f];
            bv += 0.05*((double)rand()/RAND_MAX - 0.5);
            b_local[i]->data[s] = bv;
        }
    }
    printf("Generated %d private datasets (%d samples each)\n",
           n_agents, samples_per_agent);

    printf("\nSetting up distributed LASSO via ADMM...\n");
    DOProblem* prob = do_problem_create("lasso_admm", n_features, n_agents);
    prob->admm_rho = 1.5;

    for(int i=0; i<n_agents; i++) {
        DOAgent* agent = do_agent_create(i, n_features);
        DOVector* qi = do_vector_create(n_features);
        DOMatrix* Pi = do_matrix_create(n_features, n_features);

        for(int r=0; r<n_features; r++) {
            double qv = 0.0;
            for(int s=0; s<samples_per_agent; s++) {
                double air = do_matrix_get(A_local[i], s, r);
                qv -= air*b_local[i]->data[s];
                for(int c=0; c<n_features; c++)
                    do_matrix_set(Pi, r, c,
                        do_matrix_get(Pi,r,c) + air*do_matrix_get(A_local[i], s, c));
            }
            qi->data[r] = qv;
        }
        double ri = 0.5*do_vector_dot(b_local[i], b_local[i]);
        agent->local_obj = do_objective_quadratic(qi, Pi, ri, n_features);

        for(int f=0; f<n_features; f++)
            agent->x->data[f] = ((double)rand()/RAND_MAX - 0.5);
        do_problem_add_agent(prob, agent);
    }

    DOMatrix* adj = topology_complete(n_agents);
    prob->metropolis_weights = topology_metropolis_weights(adj);
    do_matrix_free(adj);

    printf("\nRunning Consensus ADMM (max 200 iterations)...\n");
    ADMMState* as = admm_create(prob, ADMM_CONSENSUS);
    as->max_iterations = 200;

    for(int iter=0; iter<as->max_iterations; iter++) {
        for(int i=0; i<n_agents; i++) {
            ADMMAgentState* ag = as->agents[i];
            double rho = ag->rho_local;
            DOVector* v = do_vector_copy(ag->z);
            do_vector_sub(v, ag->u);

            if(prob->agents[i] && prob->agents[i]->local_obj)
                do_objective_proximal(prob->agents[i]->local_obj, v, rho, ag->x);
            else
                do_vector_copy_data(v, ag->x);

            double lambda_local = lambda/n_agents;
            for(int f=0; f<n_features; f++)
                ag->x->data[f] = do_soft_threshold_scalar(ag->x->data[f],
                    lambda_local/rho);
            do_vector_free(v);
        }
        admm_update_z(as, 0);
        for(int i=0; i<n_agents; i++)
            admm_update_u(as, i);
        as->current_iteration++;

        if(iter % 20 == 0 || iter == as->max_iterations-1) {
            admm_compute_residuals(as);
            double obj = 0.0;
            for(int i=0; i<n_agents; i++)
                if(prob->agents[i] && prob->agents[i]->local_obj)
                    obj += do_objective_eval(prob->agents[i]->local_obj,
                                              as->agents[i]->x);
            printf("  Iter %3d: primal_res=%.5e dual_res=%.5e obj=%.4f\n",
                   iter, as->max_primal_residual, as->max_dual_residual, obj);
        }
    }

    printf("\nFinal parameter estimates:\n");
    printf("Feature: ");
    for(int f=0; f<n_features; f++) printf("  f%-4d", f);
    printf("\nTrue:    ");
    for(int f=0; f<n_features; f++) printf(" %5.1f ", x_true[f]);

    double x_avg[5] = {0};
    for(int i=0; i<n_agents; i++)
        for(int f=0; f<n_features; f++)
            x_avg[f] += as->agents[i]->x->data[f];
    for(int f=0; f<n_features; f++) x_avg[f] /= n_agents;

    printf("\nEst avg: ");
    for(int f=0; f<n_features; f++) printf(" %5.2f ", x_avg[f]);
    printf("\n\nSupport recovery:\n");
    int correct = 0;
    for(int f=0; f<n_features; f++) {
        int true_active = (fabs(x_true[f]) > 0.01);
        int recovered_active = (fabs(x_avg[f]) > 0.1);
        printf("  f%d: true=%s recovered=%s %s\n", f,
               true_active?"active":"zero",
               recovered_active?"active":"zero",
               (true_active==recovered_active)?"CORRECT":"WRONG");
        if(true_active == recovered_active) correct++;
    }
    printf("Support recovery: %d/%d correct\n", correct, n_features);

    admm_free(as);
    do_problem_free(prob);
    for(int i=0; i<n_agents; i++) {
        do_matrix_free(A_local[i]);
        do_vector_free(b_local[i]);
    }
    free(A_local); free(b_local);

    printf("\nExample complete.\n");
    return 0;
}
