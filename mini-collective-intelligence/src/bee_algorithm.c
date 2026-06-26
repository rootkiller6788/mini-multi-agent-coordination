/*
 * bee_algorithm.c - Bees Algorithm (Pham et al., 2006)
 *
 * L5 Algorithm: Mimics honey bee foraging behavior. Scout bees search
 * randomly; elite bees perform intensive local search around best sites;
 * recruited bees search near other good sites.
 *
 * Algorithm structure:
 *   1. Initialize n scout bees randomly in search space
 *   2. Evaluate fitness of all scouts
 *   3. Select m best sites (e elite, m-e other)
 *   4. Recruit nep bees around each elite site (neighborhood search)
 *   5. Recruit nsp bees around each other selected site
 *   6. Select fittest bee from each patch
 *   7. Remaining bees (n-m) search randomly (global exploration)
 *   8. Shrink neighborhood size
 *   9. Repeat until convergence
 *
 * Reference:
 *   Pham, Ghanbarzadeh, Koc et al. (2006) "The Bees Algorithm",
 *     Technical Note, Cardiff University
 *   Pham, Castellani (2009) "The Bees Algorithm", J Mechanical Eng Science
 *
 * Courses: MIT 6.883, Berkeley CS287, CMU 15-494, Cambridge Eng. Part IIB,
 *          ETH 263-5800
 */

#include "swarm_optimization.h"
#include "collective_intelligence.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* =========================================================================
 * Bee Configuration
 * ========================================================================= */

BeeConfig bee_config_default(void) {
    BeeConfig cfg;
    cfg.n_scouts = 40;
    cfg.n_selected = 10;
    cfg.n_elite = 3;
    cfg.n_elite_bees = 10;
    cfg.n_other_bees = 5;
    cfg.neighborhood_init = 1.0;
    cfg.neighborhood_shrink = 0.95;
    cfg.max_iterations = 500;
    cfg.tolerance = 1e-6;
    return cfg;
}

/* =========================================================================
 * Local Search: generate a bee in the neighborhood of a site
 * ========================================================================= */

static void bee_local_search(CIAgent* bee, const double* center,
                              double radius, double lower, double upper) {
    if (!bee || !center) return;
    for (int d = 0; d < bee->dimension; d++) {
        double noise = ci_rand_gaussian(0.0, radius);
        bee->position[d] = center[d] + noise;
        /* Clamp to bounds */
        if (bee->position[d] < lower) bee->position[d] = lower;
        if (bee->position[d] > upper) bee->position[d] = upper;
    }
}

/* =========================================================================
 * Full Bees Algorithm
 * ========================================================================= */

double bee_optimize(CISwarm* swarm, FitnessFunction f,
                    const BeeConfig* cfg, double lower, double upper) {
    if (!swarm || !f || !cfg) return 1e308;

    int n = cfg->n_scouts;
    int m = cfg->n_selected;
    int e = cfg->n_elite;
    double ngh = cfg->neighborhood_init;

    /* Validate configuration against swarm size */
    if (m > n) m = n;
    if (e > m) e = m;

    /* Initialize all scouts randomly */
    ci_swarm_random_init(swarm, lower, upper);
    ci_swarm_evaluate(swarm, f);
    ci_swarm_update_global_best(swarm);

    /* Structure to track which agents are site centers */
    int* site_indices = (int*)malloc(m * sizeof(int));
    int* agent_rank = (int*)malloc(n * sizeof(int));
    if (!site_indices || !agent_rank) {
        free(site_indices); free(agent_rank); return swarm->global_best_fitness;
    }

    for (int iter = 0; iter < cfg->max_iterations; iter++) {
        /* Rank agents by fitness (simple insertion sort of indices) */
        for (int i = 0; i < n; i++) agent_rank[i] = i;
        for (int i = 0; i < n-1; i++)
            for (int j = i+1; j < n; j++)
                if (swarm->agents[agent_rank[j]].fitness <
                    swarm->agents[agent_rank[i]].fitness) {
                    int tmp = agent_rank[i];
                    agent_rank[i] = agent_rank[j];
                    agent_rank[j] = tmp;
                }

        /* Select m best sites */
        for (int i = 0; i < m; i++)
            site_indices[i] = agent_rank[i];

        int agent_idx = 0;

        /* Elite sites: intensive local search */
        for (int s = 0; s < e && s < m; s++) {
            int center_idx = site_indices[s];
            for (int b = 0; b < cfg->n_elite_bees && agent_idx < n; b++, agent_idx++) {
                bee_local_search(&swarm->agents[agent_idx],
                    swarm->agents[center_idx].position, ngh, lower, upper);
                ci_agent_evaluate(&swarm->agents[agent_idx], f);
            }
        }

        /* Other selected sites: moderate local search */
        for (int s = e; s < m; s++) {
            int center_idx = site_indices[s];
            for (int b = 0; b < cfg->n_other_bees && agent_idx < n; b++, agent_idx++) {
                bee_local_search(&swarm->agents[agent_idx],
                    swarm->agents[center_idx].position, ngh * 2.0, lower, upper);
                ci_agent_evaluate(&swarm->agents[agent_idx], f);
            }
        }

        /* Remaining agents: global random search (exploration) */
        for (; agent_idx < n; agent_idx++) {
            ci_agent_random_init(&swarm->agents[agent_idx], lower, upper);
            ci_agent_evaluate(&swarm->agents[agent_idx], f);
        }

        /* Shrink neighborhood */
        ngh *= cfg->neighborhood_shrink;
        if (ngh < 1e-8) ngh = 1e-8;

        /* Update global best */
        ci_swarm_update_global_best(swarm);

        /* Check convergence */
        if (ngh < cfg->tolerance) break;
    }

    free(site_indices);
    free(agent_rank);
    return swarm->global_best_fitness;
}

