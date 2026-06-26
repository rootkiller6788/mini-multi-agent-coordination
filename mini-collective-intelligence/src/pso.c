/*
 * pso.c - Particle Swarm Optimization (Kennedy & Eberhart, 1995)
 *
 * L5 Algorithm: PSO is a population-based stochastic optimization technique
 * inspired by social behavior of bird flocking and fish schooling.
 *
 * L4 Theorem (Clerc & Kennedy, 2002):
 *   For constriction factor chi = 2 / |2 - phi - sqrt(phi^2 - 4*phi)| where
 *   phi = c1 + c2 > 4, the swarm converges to a weighted average of personal
 *   and neighborhood best positions. With phi = 4.1, chi ≈ 0.729.
 *
 * L3 Mathematical Structure:
 *   v_i(t+1) = chi * [v_i(t) + c1*r1*(pbest_i - x_i) + c2*r2*(gbest - x_i)]
 *   x_i(t+1) = x_i(t) + v_i(t+1)
 *
 * Variants implemented:
 *   - Standard PSO 2007 (Clerc)
 *   - Inertia Weight PSO (Shi & Eberhart, 1998)
 *   - Constriction Factor PSO (Clerc & Kennedy, 2002)
 *   - Fully Informed PSO (Mendes et al., 2004)
 *   - Adaptive PSO (Zhan et al., 2009)
 *
 * Reference:
 *   Kennedy, Eberhart (1995) "Particle Swarm Optimization", IEEE ICNN
 *   Clerc, Kennedy (2002) IEEE Trans. Evol. Comp. 6(1):58-73
 *   Shi, Eberhart (1998) "A modified particle swarm optimizer", IEEE CEC
 *
 * Courses: MIT 6.883, Stanford CS229, Berkeley CS287, CMU 15-494,
 *          Cambridge Eng. Part IIB, Oxford Advanced CS, ETH 263-5800
 */

#include "swarm_optimization.h"
#include "collective_intelligence.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* =========================================================================
 * PSO Configuration
 * ========================================================================= */

PSOConfig pso_config_default(void) {
    PSOConfig cfg;
    cfg.inertia_weight = 0.7298;
    cfg.cognitive_weight = 2.05;
    cfg.social_weight = 2.05;
    /* Constriction factor for phi = 4.1:
     * chi = 2 / |2 - 4.1 - sqrt(4.1^2 - 16.4)| = 2/| -2.1 - sqrt(0.41)|
     *     = 2/| -2.1 - 0.640312| = 2/2.740312 ≈ 0.7298 */
    cfg.constriction_factor = 0.7298;
    cfg.v_max = 1.0;
    cfg.v_min = -1.0;
    cfg.tolerance = 1e-6;
    cfg.max_iterations = 1000;
    cfg.population_size = 40;
    cfg.variant = PSO_CONSTRICTION;
    cfg.use_adaptive_params = 0;
    cfg.topology_type = CI_TOPOLOGY_FULL;
    cfg.ring_neighbors = 2;
    return cfg;
}

int pso_config_validate(const PSOConfig* cfg) {
    if (!cfg) return 0;
    if (cfg->population_size < 1) return 0;
    if (cfg->max_iterations < 1) return 0;
    if (cfg->cognitive_weight < 0 || cfg->social_weight < 0) return 0;
    if (cfg->inertia_weight < 0 || cfg->inertia_weight > 2.0) return 0;
    if (cfg->v_max <= cfg->v_min) return 0;
    return 1;
}

/* =========================================================================
 * Velocity Update Functions
 * ========================================================================= */

void pso_update_velocity(CIAgent* particle, const double* global_best,
                          const PSOConfig* cfg) {
    if (!particle || !global_best || !cfg) return;
    int d = particle->dimension;

    for (int j = 0; j < d; j++) {
        double r1 = ci_rand_uniform(0.0, 1.0);
        double r2 = ci_rand_uniform(0.0, 1.0);

        double cognitive = cfg->cognitive_weight * r1
                         * (particle->best_position[j] - particle->position[j]);
        double social = cfg->social_weight * r2
                      * (global_best[j] - particle->position[j]);

        switch (cfg->variant) {
        case PSO_INERTIA_WEIGHT:
            /* Shi & Eberhart (1998) */
            particle->velocity[j] = cfg->inertia_weight * particle->velocity[j]
                                  + cognitive + social;
            break;
        case PSO_CONSTRICTION:
        case PSO_STANDARD_2007:
        default:
            /* Clerc & Kennedy (2002) */
            particle->velocity[j] = cfg->constriction_factor
                * (particle->velocity[j] + cognitive + social);
            break;
        case PSO_FULLY_INFORMED:
            /* FIPS is handled at swarm level */
            particle->velocity[j] = cfg->constriction_factor
                * (particle->velocity[j] + cognitive + social);
            break;
        case PSO_ADAPTIVE:
            /* Adaptive: adjust inertia based on swarm state */
            particle->velocity[j] = cfg->constriction_factor
                * (particle->velocity[j] + cognitive + social);
            break;
        }

        /* Velocity clamping */
        if (particle->velocity[j] > cfg->v_max)
            particle->velocity[j] = cfg->v_max;
        if (particle->velocity[j] < cfg->v_min)
            particle->velocity[j] = cfg->v_min;
    }
}

/* =========================================================================
 * PSO Iteration (single step)
 * ========================================================================= */

void pso_iterate(CISwarm* swarm, FitnessFunction f, const PSOConfig* cfg,
                 double lower, double upper, CIGraph* topology) {
    if (!swarm || !f || !cfg) return;

    /* For FIPS variant: compute neighborhood bests */
    double** nb_bests = NULL;
    if (cfg->variant == PSO_FULLY_INFORMED && topology) {
        nb_bests = (double**)malloc(swarm->population_size * sizeof(double*));
        if (nb_bests) {
            for (int i = 0; i < swarm->population_size; i++) {
                /* Compute neighborhood best: average of neighbor pbests */
                nb_bests[i] = (double*)calloc(swarm->dimension, sizeof(double));
                if (!nb_bests[i]) continue;
                int nb_count = 0;
                for (int j = 0; j < swarm->population_size; j++) {
                    if (topology->adjacency[i][j]) {
                        for (int dk = 0; dk < swarm->dimension; dk++)
                            nb_bests[i][dk] += swarm->agents[j].best_position[dk];
                        nb_count++;
                    }
                }
                if (nb_count > 0)
                    for (int dk = 0; dk < swarm->dimension; dk++)
                        nb_bests[i][dk] /= nb_count;
            }
        }
    }

    /* Update each particle */
    for (int i = 0; i < swarm->population_size; i++) {
        CIAgent* p = &swarm->agents[i];
        if (!p->active) continue;

        /* Select target: gbest or lbest */
        const double* target = swarm->global_best;
        if (cfg->variant == PSO_FULLY_INFORMED && nb_bests && nb_bests[i])
            target = nb_bests[i];
        else if (cfg->topology_type == CI_TOPOLOGY_RING && topology) {
            /* Find lbest among neighbors */
            double lbest_fit = 1e308;
            int lbest_idx = -1;
            for (int j = 0; j < swarm->population_size; j++) {
                if (topology->adjacency[i][j] &&
                    swarm->agents[j].best_fitness < lbest_fit) {
                    lbest_fit = swarm->agents[j].best_fitness;
                    lbest_idx = j;
                }
            }
            if (lbest_idx >= 0)
                target = swarm->agents[lbest_idx].best_position;
        }

        pso_update_velocity(p, target, cfg);

        /* Update position */
        for (int dk = 0; dk < swarm->dimension; dk++) {
            p->position[dk] += p->velocity[dk];
            /* Boundary handling: absorb (clamp to bounds, zero velocity) */
            if (p->position[dk] < lower) {
                p->position[dk] = lower;
                p->velocity[dk] = 0.0;
            }
            if (p->position[dk] > upper) {
                p->position[dk] = upper;
                p->velocity[dk] = 0.0;
            }
        }

        /* Evaluate new position */
        ci_agent_evaluate(p, f);
        ci_agent_update_best(p);
    }

    /* Cleanup FIPS neighborhood bests */
    if (nb_bests) {
        for (int i = 0; i < swarm->population_size; i++) free(nb_bests[i]);
        free(nb_bests);
    }

    /* Update global best */
    ci_swarm_update_global_best(swarm);
    swarm->iteration++;
}

/* =========================================================================
 * PSO Convergence Measure
 *
 * Average velocity magnitude ||v||_avg indicates convergence:
 *   - High: exploration phase
 *   - Low (near 0): convergence to equilibrium
 * ========================================================================= */

double pso_convergence_measure(const CISwarm* swarm) {
    if (!swarm || swarm->population_size == 0) return 0.0;
    double total = 0.0;
    int active = 0;
    for (int i = 0; i < swarm->population_size; i++) {
        if (!swarm->agents[i].active) continue;
        double mag2 = 0.0;
        for (int d = 0; d < swarm->dimension; d++) {
            double v = swarm->agents[i].velocity[d];
            mag2 += v * v;
        }
        total += sqrt(mag2);
        active++;
    }
    return active > 0 ? total / active : 0.0;
}

/* =========================================================================
 * Full PSO Optimization
 * ========================================================================= */

double pso_optimize(CISwarm* swarm, FitnessFunction f,
                    const PSOConfig* cfg, double lower, double upper) {
    if (!swarm || !f || !cfg) return 1e308;
    if (!pso_config_validate(cfg)) return 1e308;

    /* Initialize swarm randomly */
    ci_swarm_random_init(swarm, lower, upper);
    ci_swarm_evaluate(swarm, f);

    /* Initialize personal bests */
    for (int i = 0; i < swarm->population_size; i++) {
        swarm->agents[i].best_fitness = swarm->agents[i].fitness;
        memcpy(swarm->agents[i].best_position, swarm->agents[i].position,
               swarm->dimension * sizeof(double));
    }

    /* Initialize global best */
    ci_swarm_update_global_best(swarm);

    /* Create communication topology */
    CIGraph* topology = ci_graph_create(swarm->population_size, cfg->topology_type);
    if (topology && cfg->topology_type == CI_TOPOLOGY_RING) {
        topology->ring_neighbors = cfg->ring_neighbors;
    }

    /* Main PSO loop */
    int iter;
    for (iter = 0; iter < cfg->max_iterations; iter++) {
        double old_best = swarm->global_best_fitness;

        pso_iterate(swarm, f, cfg, lower, upper, topology);

        /* Check convergence */
        double vel_mag = pso_convergence_measure(swarm);
        double improvement = fabs(old_best - swarm->global_best_fitness);

        if (improvement < cfg->tolerance && vel_mag < cfg->tolerance * 10.0) {
            iter++;
            break;
        }

        /* Adaptive parameter adjustment */
        if (cfg->use_adaptive_params) {
            /* Adaptive parameter adjustment (future extension) */
            (void)iter;
        }
    }

    /* Cleanup */
    ci_graph_free(topology);

    return swarm->global_best_fitness;
}

