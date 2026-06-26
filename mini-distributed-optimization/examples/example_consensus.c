#include "dist_opt_core.h"
#include "dist_opt_consensus.h"
#include "dist_opt_topology.h"
#include <stdio.h>
#include <stdlib.h>

/* Example: Distributed Average Consensus on a Random Geometric Graph
 *
 * 10 agents/sensors in a random geometric network need to agree on the
 * average temperature reading. Each sensor has a slightly different
 * measurement due to noise. Consensus protocol converges all sensors
 * to the average value.
 *
 * This demonstrates:
 * - Network topology generation (random geometric graph)
 * - Metropolis-Hastings weight design
 * - Linear average consensus convergence
 * - Spectral gap analysis
 */
int main(void) {
    int n_agents = 10;
    int dim = 1;
    printf("=== Distributed Average Consensus Example ===\n\n");

    /* 1. Generate network topology: random geometric graph */
    printf("Generating random geometric graph with %d nodes...\n", n_agents);
    DOMatrix* adj = topology_random_geometric(n_agents, 0.5, 12345);
    GraphMetrics* metrics = topology_compute_metrics(adj);
    topology_print_metrics(metrics);
    printf("\n");

    /* 2. Build Metropolis-Hastings mixing matrix */
    DOMatrix* W = topology_metropolis_weights(adj);
    double rate = consensus_convergence_rate(W);
    printf("Mixing matrix convergence rate: %.6f\n", rate);
    int est_iter = consensus_convergence_time(W, 1e-6);
    printf("Estimated iterations to 1e-6 tolerance: %d\n\n", est_iter);

    /* 3. Initialize consensus state with sensor readings */
    ConsensusState* cs = consensus_create(n_agents, dim, CS_AVERAGE_LINEAR);
    cs->W = W;
    cs->tolerance = 1e-6;

    double true_avg = 0.0;
    printf("Sensor initial readings:\n");
    for(int i=0; i<n_agents; i++) {
        /* Simulated temperature readings: 20 + noise + sensor bias */
        double reading = 20.0 + 2.0*((double)rand()/RAND_MAX - 0.5) + 0.5*(i%3);
        cs->agent_states[i]->data[0] = reading;
        true_avg += reading;
        printf("  Sensor %2d: %.3f C\n", i, reading);
    }
    true_avg /= n_agents;
    printf("  True average: %.3f C\n\n", true_avg);

    /* 4. Run consensus */
    printf("Running consensus...\n");
    for(int iter=0; iter<200 && !cs->converged; iter++) {
        consensus_step_average(cs);
        if(iter % 40 == 0 || cs->converged) {
            double dis = consensus_get_disagreement(cs);
            printf("  Iter %3d: disagreement = %.6f\n", iter, dis);
        }
    }

    /* 5. Results */
    printf("\nFinal consensus values:\n");
    double max_err = 0.0;
    for(int i=0; i<n_agents; i++) {
        double val = cs->agent_states[i]->data[0];
        double err = fabs(val - true_avg);
        if(err > max_err) max_err = err;
        printf("  Sensor %2d: %.6f C (error: %.6f)\n", i, val, err);
    }
    printf("\nMax error from true average: %.6f\n", max_err);
    printf("Final disagreement: %.6e\n", consensus_get_disagreement(cs));
    printf("Iterations: %d\n\n", cs->iterations_elapsed);

    /* 6. Compare with theoretical bound */
    double spectral_gap = consensus_convergence_rate(W);
    double theoretical_bound = sqrt((double)n_agents)*pow(1.0-spectral_gap, cs->iterations_elapsed);
    printf("Spectral gap: %.6f\n", spectral_gap);
    printf("Theoretical error bound: %.6e\n", theoretical_bound);

    /* Cleanup */
    consensus_free(cs);
    do_matrix_free(adj);
    topology_free_metrics(metrics);
    /* Note: W is owned by cs, already freed */

    printf("\nExample complete.\n");
    return 0;
}
