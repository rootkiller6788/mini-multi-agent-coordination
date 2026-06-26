/*
 * swarm_optimization.h — Swarm-Based Optimization Algorithms
 *
 * L5 Algorithms/Methods:
 *   Particle Swarm Optimization (Kennedy & Eberhart, 1995)
 *   Bee Algorithm (Pham et al., 2006)
 *   Firefly Algorithm (Yang, 2008)
 *   Grey Wolf Optimizer (Mirjalili et al., 2014)
 *   Cuckoo Search (Yang & Deb, 2009)
 *
 * L4 Fundamental Laws:
 *   Clerc & Kennedy (2002) PSO convergence condition:
 *     χ = 2 / |2 - φ - sqrt(φ² - 4φ)| where φ = c1 + c2 > 4
 *     guarantees swarm convergence to weighted average of personal and
 *     neighborhood bests.
 *
 * L3 Mathematical Structures:
 *   Agent state space: position x_i ∈ ℝ^d, velocity v_i ∈ ℝ^d
 *   PSO velocity update:
 *     v_i(t+1) = χ[v_i(t) + c1*r1*(pbest_i - x_i(t)) + c2*r2*(gbest - x_i(t))]
 *   Firefly attractiveness: β(r) = β₀ * e^(-γ*r²)
 *   Lévy flight (cuckoo): step size from Lévy distribution with heavy tails
 *
 * Reference:
 *   Kennedy, Eberhart (1995) "Particle Swarm Optimization", IEEE ICNN
 *   Yang (2010) "Nature-Inspired Metaheuristic Algorithms", Luniver Press
 *   Clerc, Kennedy (2002) "The particle swarm—explosion, stability, and
 *     convergence in a multidimensional complex space", IEEE TEVC
 *
 * Courses: MIT 6.883, Stanford CS229, Berkeley CS287, CMU 15-494,
 *          Cambridge Engineering Part IIB, Oxford Advanced CS,
 *          ETH 263-5800, Caltech CMS/CS 139
 */

#ifndef SWARM_OPTIMIZATION_H
#define SWARM_OPTIMIZATION_H

#include "collective_intelligence.h"

/* =========================================================================
 * PSO Variants Enumeration
 * ========================================================================= */

typedef enum {
    PSO_STANDARD_2007,
    PSO_INERTIA_WEIGHT,
    PSO_CONSTRICTION,
    PSO_FULLY_INFORMED,
    PSO_QUANTUM,
    PSO_ADAPTIVE
} PSOVariant;

/* =========================================================================
 * PSO Configuration
 * ========================================================================= */

typedef struct {
    double  inertia_weight;
    double  cognitive_weight;
    double  social_weight;
    double  constriction_factor;
    double  v_max;
    double  v_min;
    double  tolerance;
    int     max_iterations;
    int     population_size;
    PSOVariant variant;
    int     use_adaptive_params;
    int     topology_type;
    int     ring_neighbors;
} PSOConfig;

/* =========================================================================
 * PSO Algorithm API
 * ========================================================================= */

PSOConfig pso_config_default(void);
int pso_config_validate(const PSOConfig* cfg);
double pso_optimize(CISwarm* swarm, FitnessFunction f,
                    const PSOConfig* cfg, double lower, double upper);
void pso_iterate(CISwarm* swarm, FitnessFunction f, const PSOConfig* cfg,
                 double lower, double upper, CIGraph* topology);
void pso_update_velocity(CIAgent* particle, const double* global_best,
                          const PSOConfig* cfg);
double pso_convergence_measure(const CISwarm* swarm);

/* =========================================================================
 * Bee Algorithm (Pham et al., 2006)
 * ========================================================================= */

typedef struct {
    int     n_scouts;
    int     n_selected;
    int     n_elite;
    int     n_elite_bees;
    int     n_other_bees;
    double  neighborhood_init;
    double  neighborhood_shrink;
    int     max_iterations;
    double  tolerance;
} BeeConfig;

BeeConfig bee_config_default(void);
double bee_optimize(CISwarm* swarm, FitnessFunction f,
                    const BeeConfig* cfg, double lower, double upper);

/* =========================================================================
 * Firefly Algorithm (Yang, 2008)
 * ========================================================================= */

typedef struct {
    double  beta0;
    double  gamma;
    double  alpha;
    double  alpha_decay;
    double  delta;
    int     max_iterations;
    int     population_size;
    double  tolerance;
    int     use_levy_flight;
} FireflyConfig;

FireflyConfig firefly_config_default(void);
double firefly_optimize(CISwarm* swarm, FitnessFunction f,
                         const FireflyConfig* cfg, double lower, double upper);
void firefly_move_toward(CIAgent* firefly_i, const CIAgent* firefly_j,
                          const FireflyConfig* cfg, double lower, double upper);
double** firefly_pairwise_distances(const CISwarm* swarm);

/* =========================================================================
 * Grey Wolf Optimizer (Mirjalili et al., 2014)
 * ========================================================================= */

typedef struct {
    int     population_size;
    int     max_iterations;
    double  tolerance;
    double  a_initial;
    double  a_final;
} GWOConfig;

GWOConfig gwo_config_default(void);
double gwo_optimize(CISwarm* swarm, FitnessFunction f,
                    const GWOConfig* cfg, double lower, double upper);

/* =========================================================================
 * Cuckoo Search (Yang & Deb, 2009)
 * ========================================================================= */

typedef struct {
    int     n_nests;
    int     max_iterations;
    double  pa;
    double  alpha;
    double  lambda;
    double  tolerance;
} CuckooConfig;

CuckooConfig cuckoo_config_default(void);
double cuckoo_optimize(CISwarm* swarm, FitnessFunction f,
                        const CuckooConfig* cfg, double lower, double upper);
double ci_levy_step(double lambda);

/* =========================================================================
 * Benchmark Fitness Functions (L6 Canonical Problems)
 * ========================================================================= */

double ci_benchmark_sphere(const double* x, int dim);
double ci_benchmark_rastrigin(const double* x, int dim);
double ci_benchmark_rosenbrock(const double* x, int dim);
double ci_benchmark_ackley(const double* x, int dim);
double ci_benchmark_griewank(const double* x, int dim);
double ci_benchmark_schwefel(const double* x, int dim);
double ci_benchmark_michalewicz(const double* x, int dim);
double ci_benchmark_levy_n13(const double* x, int dim);
FitnessFunction ci_benchmark_get(const char* name);
double ci_benchmark_global_minimum(const char* name);

#endif /* SWARM_OPTIMIZATION_H */
