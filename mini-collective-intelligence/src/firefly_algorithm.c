/*
 * firefly_algorithm.c - Firefly Algorithm (Yang, 2008)
 *
 * L5 Algorithm: Based on the flashing behavior of fireflies.
 * Three idealized rules:
 *   1. All fireflies are unisex (any can attract any other)
 *   2. Attractiveness is proportional to brightness; both decrease with distance
 *   3. Brightness is determined by the objective function
 *
 * L3 Mathematical Structure:
 *   Attractiveness: beta(r) = beta0 * exp(-gamma * r^2)
 *   Movement of i toward brighter j:
 *     x_i(t+1) = x_i(t) + beta0*exp(-gamma*r_ij^2)*(x_j - x_i) + alpha*epsilon_i
 *   where epsilon_i is drawn from N(0,1) or Levy distribution.
 *
 * Key parameters:
 *   - beta0: attractiveness at r=0 (typically 1.0)
 *   - gamma: absorption coefficient (controls visibility range)
 *     gamma -> 0: all fireflies visible (random search)
 *     gamma -> inf: no attraction (random walk)
 *   - alpha: randomization strength (decreases over time)
 *
 * Reference:
 *   Yang (2008) "Nature-Inspired Metaheuristic Algorithms", Luniver Press
 *   Yang (2010) "Firefly Algorithm, Stochastic Test Functions and Design
 *     Optimization", Int. J. Bio-Inspired Computation 2(2):78-84
 *
 * Courses: MIT 6.883, Stanford CS229, Berkeley CS287, Oxford Advanced CS,
 *          ETH 263-5800, Cambridge Eng. Part IIB
 */

#include "swarm_optimization.h"
#include "collective_intelligence.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* =========================================================================
 * Configuration
 * ========================================================================= */

FireflyConfig firefly_config_default(void) {
    FireflyConfig cfg;
    cfg.beta0 = 1.0;
    cfg.gamma = 1.0;
    cfg.alpha = 0.2;
    cfg.alpha_decay = 0.98;
    cfg.delta = 0.05;
    cfg.max_iterations = 500;
    cfg.population_size = 25;
    cfg.tolerance = 1e-6;
    cfg.use_levy_flight = 0;
    return cfg;
}

/* =========================================================================
 * Levy Flight Step (Mantegna algorithm)
 *
 * For Cuckoo Search and Levy-flight variants of Firefly Algorithm.
 * Levy distribution has heavy tails: P(L > s) ~ s^{-lambda}
 * ========================================================================= */

double ci_levy_step(double lambda) {
    /* Mantegna algorithm: generate Levy-distributed step */
    double sigma_u = pow(tgamma(1.0 + lambda) * sin(CI_PI * lambda / 2.0) /
        (tgamma((1.0 + lambda) / 2.0) * lambda *
         pow(2.0, (lambda - 1.0) / 2.0)), 1.0 / lambda);
    double u = ci_rand_gaussian(0.0, sigma_u);
    double v = ci_rand_gaussian(0.0, 1.0);
    return u / pow(fabs(v), 1.0 / lambda);
}

/* =========================================================================
 * Distance Computation
 * ========================================================================= */

double** firefly_pairwise_distances(const CISwarm* swarm) {
    if (!swarm) return NULL;
    int n = swarm->population_size;
    double** dist = (double**)malloc(n * sizeof(double*));
    if (!dist) return NULL;
    for (int i = 0; i < n; i++) {
        dist[i] = (double*)malloc(n * sizeof(double));
        if (!dist[i]) {
            for (int j = 0; j < i; j++) free(dist[j]);
            free(dist); return NULL;
        }
        for (int j = 0; j < n; j++) {
            double d2 = 0.0;
            for (int k = 0; k < swarm->dimension; k++) {
                double diff = swarm->agents[i].position[k]
                            - swarm->agents[j].position[k];
                d2 += diff * diff;
            }
            dist[i][j] = sqrt(d2);
        }
    }
    return dist;
}

/* =========================================================================
 * Move Firefly i Toward Brighter Firefly j
 * ========================================================================= */

void firefly_move_toward(CIAgent* firefly_i, const CIAgent* firefly_j,
                          const FireflyConfig* cfg, double lower, double upper) {
    if (!firefly_i || !firefly_j || !cfg) return;

    double r2 = 0.0;
    for (int d = 0; d < firefly_i->dimension; d++) {
        double diff = firefly_i->position[d] - firefly_j->position[d];
        r2 += diff * diff;
    }
    (void)sqrt(r2); /* Euclidean distance available in r2 form */
    double beta = cfg->beta0 * exp(-cfg->gamma * r2);

    for (int d = 0; d < firefly_i->dimension; d++) {
        /* Attraction toward brighter firefly */
        double attraction = beta * (firefly_j->position[d] - firefly_i->position[d]);

        /* Randomization */
        double random_step;
        if (cfg->use_levy_flight) {
            random_step = cfg->alpha * ci_levy_step(1.5);
        } else {
            random_step = cfg->alpha * ci_rand_gaussian(0.0, 1.0);
        }

        firefly_i->position[d] += attraction + random_step;

        /* Bound handling */
        if (firefly_i->position[d] < lower) firefly_i->position[d] = lower;
        if (firefly_i->position[d] > upper) firefly_i->position[d] = upper;
    }
}

/* =========================================================================
 * Full Firefly Algorithm
 * ========================================================================= */

double firefly_optimize(CISwarm* swarm, FitnessFunction f,
                         const FireflyConfig* cfg, double lower, double upper) {
    if (!swarm || !f || !cfg) return 1e308;

    int n = swarm->population_size;
    double alpha = cfg->alpha;

    /* Initialize population */
    ci_swarm_random_init(swarm, lower, upper);
    ci_swarm_evaluate(swarm, f);
    ci_swarm_update_global_best(swarm);

    for (int iter = 0; iter < cfg->max_iterations; iter++) {
        double old_best = swarm->global_best_fitness;

        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                /* If j is brighter than i, move i toward j */
                if (swarm->agents[j].fitness < swarm->agents[i].fitness) {
                    firefly_move_toward(&swarm->agents[i], &swarm->agents[j],
                                         cfg, lower, upper);
                    ci_agent_evaluate(&swarm->agents[i], f);
                }
            }
        }

        /* Reduce alpha (cooling schedule) */
        alpha *= cfg->alpha_decay;
        if (alpha < 1e-8) alpha = 1e-8;

        /* Update global best */
        ci_swarm_update_global_best(swarm);

        /* Convergence check */
        if (fabs(old_best - swarm->global_best_fitness) < cfg->tolerance)
            break;
    }

    return swarm->global_best_fitness;
}

