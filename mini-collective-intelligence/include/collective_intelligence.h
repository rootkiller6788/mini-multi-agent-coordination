/*
 * collective_intelligence.h — Core Definitions for Collective Intelligence
 *
 * L1 Definitions:
 *   Collective Intelligence: the shared intelligence that emerges from the
 *   collaboration, collective efforts, and competition of many individuals.
 *
 *   Swarm Intelligence: a form of collective intelligence based on
 *   decentralized, self-organized systems, typically populations of simple
 *   agents interacting locally with one another and with their environment.
 *
 *   Stigmergy: a mechanism of indirect coordination between agents through
 *   the environment — agents leave traces that influence subsequent actions.
 *
 *   Agent: an autonomous entity that observes its environment through sensors
 *   and acts upon that environment through effectors.
 *
 *   Multi-Agent System (MAS): a system composed of multiple interacting
 *   intelligent agents within an environment.
 *
 * L2 Core Concepts:
 *   Emergence: the arising of novel and coherent structures, patterns, and
 *   properties during the process of self-organization in complex systems.
 *
 *   Self-Organization: a process where some form of global order arises out
 *   of local interactions between the components of an initially disordered
 *   system, without external central control.
 *
 *   Wisdom of Crowds (Surowiecki, 2004): under the right conditions, groups
 *   can be remarkably intelligent — often smarter than the smartest person.
 *   Conditions: diversity, independence, decentralization, aggregation.
 *
 *   Information Cascade: when individuals make decisions sequentially, with
 *   later agents observing earlier actions and inferring private information,
 *   potentially ignoring their own signals.
 *
 * L3 Mathematical Structures:
 *   Agent state space, fitness landscape, communication graph
 *
 * Reference:
 *   Bonabeau, Dorigo, Theraulaz (1999) "Swarm Intelligence"
 *   Kennedy, Eberhart (2001) "Swarm Intelligence"
 *   Surowiecki (2004) "The Wisdom of Crowds"
 *   Wooldridge (2009) "An Introduction to MultiAgent Systems"
 *
 * Courses: MIT 6.883 (Advanced Multi-Agent Systems), Stanford CS223A (Robotics),
 *          Berkeley CS287 (Advanced Robotics), CMU 15-494 (Cognitive Robotics),
 *          Cambridge Part II Complex Systems, Princeton COS 597A,
 *          Oxford Multi-Agent Systems, ETH 263-5800 (Swarm Intelligence)
 */

#ifndef COLLECTIVE_INTELLIGENCE_H
#define COLLECTIVE_INTELLIGENCE_H

#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
#include <stdio.h>

/* =========================================================================
 * Fundamental Constants
 * ========================================================================= */

#define CI_PI        3.14159265358979323846
#define CI_E         2.71828182845904523536
#define CI_GOLDEN    1.61803398874989484820

/* Default swarm sizes */
#define CI_DEFAULT_POPULATION   50
#define CI_DEFAULT_MAX_ITER     1000
#define CI_DEFAULT_TOLERANCE    1e-6

/* =========================================================================
 * L1: Agent Definition
 * ========================================================================= */

/*
 * Agent: the fundamental unit of a collective intelligence system.
 * Each agent has a state (position in solution space), a velocity
 * (direction and magnitude of change), and a fitness (quality of
 * current solution).
 *
 * The agent is the atomic building block of swarm intelligence.
 * Simple agents with simple rules can produce complex collective behavior.
 */
typedef struct {
    double* position;       /* position vector in solution space, dim d */
    double* velocity;       /* velocity vector, dim d */
    double* best_position;  /* personal best position found, dim d */
    double  fitness;        /* current fitness value */
    double  best_fitness;   /* personal best fitness value */
    int     dimension;      /* dimensionality of search space */
    int     id;             /* unique agent identifier */
    int     active;         /* 1 = actively participating, 0 = inactive */
} CIAgent;

/* =========================================================================
 * L1: Swarm / Population Definition
 * ========================================================================= */

/*
 * Swarm: a collection of agents that interact locally to produce
 * global intelligent behavior. The swarm is the primary unit of
 * collective intelligence.
 *
 * Key property: the swarm's collective behavior is more than the
 * sum of individual agent behaviors (superadditivity).
 */
typedef struct {
    CIAgent*    agents;          /* array of agents */
    int         population_size; /* number of agents */
    int         dimension;       /* problem dimensionality */
    double*     global_best;     /* global best position found */
    double      global_best_fitness;
    double*     fitness_history; /* fitness tracking over iterations */
    int         history_len;
    int         history_cap;
    int         iteration;
    char*       name;            /* swarm identifier */
} CISwarm;

/* =========================================================================
 * L1: Environment Definition
 * ========================================================================= */

/*
 * Environment: the shared workspace in which agents operate.
 * In stigmergic systems, agents modify the environment, and the
 * environment in turn guides agent behavior (feedback loop).
 */
typedef struct {
    double*     field;           /* environmental field values */
    int         field_size;      /* discretized field size */
    double      decay_rate;      /* rate at which traces evaporate */
    double      diffusion_rate;  /* spatial diffusion of traces */
    double      lower_bound;     /* search space lower bound */
    double      upper_bound;     /* search space upper bound */
    int         dimension;
} CIEnvironment;

/* =========================================================================
 * L2: Fitness Landscape
 * ========================================================================= */

/*
 * Fitness Landscape (Wright, 1932): a mapping from agent configuration
 * space to fitness values. The landscape metaphor is central to
 * understanding swarm optimization behavior.
 *
 * Key properties:
 *   - Ruggedness: number and distribution of local optima
 *   - Deceptiveness: whether gradient leads to global optimum
 *   - Neutrality: extent of flat regions
 *   - Separability: whether dimensions can be optimized independently
 */
typedef double (*FitnessFunction)(const double* position, int dimension);

typedef struct {
    FitnessFunction f;         /* objective function to optimize */
    int             dimension; /* problem dimensionality */
    double          lower;     /* search bound lower */
    double          upper;     /* search bound upper */
    int             evaluations; /* number of function evaluations */
    char*           name;      /* benchmark function name */
} CIFitnessLandscape;

/* =========================================================================
 * L2: Communication Topology
 * ========================================================================= */

/*
 * Communication topology determines which agents can share information.
 * Different topologies produce qualitatively different collective behavior.
 *
 * Topology types:
 *   - FULL (gbest): all-to-all, fast convergence, risk of premature
 *   - RING (lbest): each agent connects to k neighbors, exploration
 *   - VON_NEUMANN: 2D grid, balanced exploration/exploitation
 *   - RANDOM: Erdős-Rényi random graph
 *   - SCALE_FREE: Barabási-Albert, hub-based
 *   - SMALL_WORLD: Watts-Strogatz, high clustering + short path
 */
typedef enum {
    CI_TOPOLOGY_FULL,
    CI_TOPOLOGY_RING,
    CI_TOPOLOGY_VON_NEUMANN,
    CI_TOPOLOGY_RANDOM,
    CI_TOPOLOGY_SCALE_FREE,
    CI_TOPOLOGY_SMALL_WORLD,
    CI_TOPOLOGY_CUSTOM
} CITopologyType;

typedef struct {
    int**           adjacency;      /* adjacency matrix */
    double**        weights;        /* edge weights (for weighted consensus) */
    int             size;           /* number of nodes (agents) */
    CITopologyType  type;
    int             ring_neighbors; /* for RING topology */
    double          rewire_prob;    /* for SMALL_WORLD */
    int             is_directed;
    int             is_connected;   /* graph connectivity flag */
} CIGraph;

/* =========================================================================
 * L2: Information Cascade Model
 * ========================================================================= */

/*
 * Information Cascade (Bikhchandani, Hirshleifer, Welch 1992):
 * A sequence of agents each makes a binary decision. Each agent
 * observes a private signal and the public history of previous
 * decisions. An information cascade occurs when agents rationally
 * ignore their private signal and follow the crowd.
 *
 * Key result: cascades can be wrong (reverse cascades) and are
 * fragile — a small amount of public information can overturn them.
 */
typedef struct {
    int*    private_signals;    /* private signal for each agent */
    int*    public_decisions;   /* observed public decisions */
    int     n_agents;
    double  signal_accuracy;    /* Pr(signal=correct) */
    int     cascade_started;    /* iteration where cascade began */
    int     cascade_correct;    /* whether the cascade is correct */
    int     n_follow_crowd;     /* number of agents who followed crowd */
    int     n_ignore_signal;    /* number who ignored private signal */
} CIInformationCascade;

/* =========================================================================
 * L2: Wisdom of Crowds Model
 * ========================================================================= */

/*
 * Wisdom of Crowds conditions (Surowiecki 2004):
 *   1. Diversity of opinion: each person has private information
 *   2. Independence: opinions not determined by those around them
 *   3. Decentralization: people draw on local knowledge
 *   4. Aggregation: mechanism to turn private judgments into collective
 *
 * Mathematical foundation: if individual estimates xi are independent
 * unbiased estimates of truth μ with variance σ², then the crowd
 * average x̄ = (1/n)Σxi has E[x̄] = μ and Var(x̄) = σ²/n.
 */
typedef struct {
    double*     individual_estimates;
    double*     individual_confidences;
    int         n_individuals;
    double      true_value;         /* ground truth (if known) */
    double      crowd_average;      /* simple mean */
    double      weighted_average;   /* confidence-weighted mean */
    double      median_estimate;    /* robust aggregation */
    double      crowd_error;        /* |crowd_average - true_value| */
    double      avg_individual_error;
    double      diversity_index;    /* Shannon entropy of estimates */
} CIWisdomOfCrowds;

/* =========================================================================
 * L2: Stigmergy Model
 * ========================================================================= */

/*
 * Stigmergy (Grasse, 1959): indirect coordination through environment.
 *
 * Two types:
 *   - Quantitative stigmergy: magnitude of trace matters (pheromone concentration)
 *   - Qualitative stigmergy: type/pattern of trace matters (sematectonic)
 *
 * The stigmergy model captures how agents deposit and respond to
 * environmental markers, enabling coordination without direct communication.
 */
typedef struct {
    double**    pheromone;      /* pheromone matrix (n x n for graph problems) */
    int         n_nodes;        /* number of nodes in the problem graph */
    double      evaporation;    /* evaporation rate ρ ∈ (0, 1) */
    double      deposit_amount; /* amount deposited per agent per step */
    double      initial_level;  /* initial pheromone level */
    double      alpha;          /* pheromone influence weight */
    double      beta;           /* heuristic influence weight */
    double**    heuristic;      /* heuristic information matrix */
} CIStigmergy;

/* =========================================================================
 * L1: Collective Intelligence Metrics
 * ========================================================================= */

/*
 * Collective Intelligence Factor (Woolley et al., 2010):
 *   c = average member intelligence × collective synergy factor
 *
 * Empirical findings:
 *   - Group intelligence is NOT strongly correlated with average/max IQ
 *   - Correlated with: social sensitivity, conversational turn-taking,
 *     proportion of females
 */
typedef struct {
    double  avg_individual_iq;       /* average individual intelligence proxy */
    double  social_sensitivity;      /* Reading the Mind in the Eyes test proxy */
    double  turn_taking_equality;    /* Gini-like equality of participation */
    double  collective_iq;           /* measured group performance factor */
    double  synergy_factor;          /* c-factor beyond individual sum */
    int     n_members;
    int     n_female;
    int     n_male;
} CICollectiveIQ;

/* =========================================================================
 * L2: Emergence Quantification
 * ========================================================================= */

/*
 * Emergence metrics quantify the degree to which collective behavior
 * surpasses individual capabilities.
 *
 * Metrics:
 *   - Predictability: how well individual rules predict collective outcome
 *   - Novelty: properties present in collective but absent in individuals
 *   - Downward causation: macro-level patterns constraining micro-level
 *
 * Emergence level E on [0,1]:
 *   E ≈ 0: additive (sum of parts)
 *   E ≈ 1: strongly emergent (irreducible to parts)
 */
typedef struct {
    double  emergence_index;        /* E ∈ [0,1] */
    double  mutual_information;     /* MI between parts and whole */
    double  synergy;                /* I(whole) - ΣI(parts) */
    double  complexity;             /* Kolmogorov-like complexity estimate */
    double  integration;            /* Tononi-Sporns Φ-like measure */
    int     n_micro_states;
    int     n_macro_states;
} CIEmergenceMetrics;

/* =========================================================================
 * Agent API
 * ========================================================================= */

/* Create a new agent in d-dimensional space */
CIAgent* ci_agent_create(int id, int dimension);

/* Initialize agent with random position within bounds */
void ci_agent_random_init(CIAgent* agent, double lower, double upper);

/* Update agent fitness using the given function */
void ci_agent_evaluate(CIAgent* agent, FitnessFunction f);

/* Update personal best */
void ci_agent_update_best(CIAgent* agent);

/* Deep copy an agent */
CIAgent* ci_agent_clone(const CIAgent* src);

/* Free agent memory */
void ci_agent_free(CIAgent* agent);

/* Print agent state */
void ci_agent_print(const CIAgent* agent);

/* =========================================================================
 * Swarm API
 * ========================================================================= */

/* Create a swarm of n agents in d dimensions */
CISwarm* ci_swarm_create(int population_size, int dimension, const char* name);

/* Initialize all agents randomly */
void ci_swarm_random_init(CISwarm* swarm, double lower, double upper);

/* Evaluate entire swarm fitness */
void ci_swarm_evaluate(CISwarm* swarm, FitnessFunction f);

/* Update global best */
void ci_swarm_update_global_best(CISwarm* swarm);

/* Record fitness history (for convergence analysis) */
void ci_swarm_record_history(CISwarm* swarm);

/* Get swarm diversity (average pairwise distance) */
double ci_swarm_diversity(const CISwarm* swarm);

/* Get swarm average fitness */
double ci_swarm_avg_fitness(const CISwarm* swarm);

/* Get swarm best fitness */
double ci_swarm_best_fitness(const CISwarm* swarm);

/* Free swarm memory */
void ci_swarm_free(CISwarm* swarm);

/* Print swarm summary */
void ci_swarm_print_summary(const CISwarm* swarm);

/* =========================================================================
 * Environment API
 * ========================================================================= */

/* Create environment with given field size */
CIEnvironment* ci_env_create(int dimension, int field_size,
                              double lower, double upper);

/* Apply evaporation to all field cells */
void ci_env_evaporate(CIEnvironment* env);

/* Apply diffusion (spatial smoothing) */
void ci_env_diffuse(CIEnvironment* env);

/* Deposit signal at a specific coordinate */
void ci_env_deposit(CIEnvironment* env, const double* position, double amount);

/* Sense signal at a specific coordinate */
double ci_env_sense(const CIEnvironment* env, const double* position);

/* Free environment */
void ci_env_free(CIEnvironment* env);

/* =========================================================================
 * Fitness Landscape API
 * ========================================================================= */

/* Create a fitness landscape with a benchmark function */
CIFitnessLandscape* ci_landscape_create(FitnessFunction f, int dim,
                                         double lower, double upper,
                                         const char* name);

/* Evaluate at a position (tracks evaluation count) */
double ci_landscape_evaluate(CIFitnessLandscape* landscape, const double* pos);

/* Get evaluation count */
int ci_landscape_evaluations(const CIFitnessLandscape* landscape);

/* Free landscape */
void ci_landscape_free(CIFitnessLandscape* landscape);

/* =========================================================================
 * Communication Graph API
 * ========================================================================= */

/* Create a graph with specified topology */
CIGraph* ci_graph_create(int size, CITopologyType type);

/* Create a Watts-Strogatz small-world graph */
CIGraph* ci_graph_create_small_world(int size, int neighbors, double rewire_prob);

/* Create a Barabási-Albert scale-free graph */
CIGraph* ci_graph_create_scale_free(int size, int initial_nodes, int edges_per_node);

/* Check if graph is connected (BFS) */
int ci_graph_is_connected(const CIGraph* graph);

/* Compute graph Laplacian matrix */
double** ci_graph_laplacian(const CIGraph* graph);

/* Compute algebraic connectivity (Fiedler eigenvalue, 2nd smallest) */
double ci_graph_algebraic_connectivity(const CIGraph* graph);

/* Compute degree distribution */
void ci_graph_degree_distribution(const CIGraph* graph, int* dist, int max_degree);

/* Compute average path length */
double ci_graph_avg_path_length(const CIGraph* graph);

/* Compute clustering coefficient */
double ci_graph_clustering_coefficient(const CIGraph* graph);

/* Free graph */
void ci_graph_free(CIGraph* graph);

/* =========================================================================
 * Wisdom of Crowds API
 * ========================================================================= */

/* Initialize wisdom of crowds from individual estimates */
CIWisdomOfCrowds* ci_wisdom_create(const double* estimates, int n);

/* Set true value for error computation */
void ci_wisdom_set_truth(CIWisdomOfCrowds* woc, double truth);

/* Compute all aggregation statistics */
void ci_wisdom_compute(CIWisdomOfCrowds* woc);

/* Test if crowd beats the average individual */
int ci_wisdom_crowd_beats_average(const CIWisdomOfCrowds* woc);

/* Compute diversity index (Shannon entropy of binned estimates) */
double ci_wisdom_diversity(const CIWisdomOfCrowds* woc);

/* Free wisdom of crowds */
void ci_wisdom_free(CIWisdomOfCrowds* woc);

/* =========================================================================
 * Information Cascade API
 * ========================================================================= */

/* Create an information cascade experiment */
CIInformationCascade* ci_cascade_create(int n_agents, double signal_accuracy);

/* Simulate the cascade (agents decide sequentially) */
void ci_cascade_simulate(CIInformationCascade* cascade);

/* Compute probability of correct cascade */
double ci_cascade_correct_probability(const CIInformationCascade* cascade);

/* Print cascade analysis */
void ci_cascade_print(const CIInformationCascade* cascade);

/* Free cascade */
void ci_cascade_free(CIInformationCascade* cascade);

/* =========================================================================
 * Stigmergy API
 * ========================================================================= */

/* Initialize stigmergy model for n nodes */
CIStigmergy* ci_stigmergy_create(int n_nodes, double evaporation,
                                  double deposit, double alpha, double beta);

/* Evaporate pheromone on all edges */
void ci_stigmergy_evaporate(CIStigmergy* stig);

/* Deposit pheromone on a path (list of node indices) */
void ci_stigmergy_deposit_path(CIStigmergy* stig, const int* path, int path_len,
                                double quality);

/* Get transition probability from node i to j */
double ci_stigmergy_transition_prob(const CIStigmergy* stig, int i, int j,
                                     const int* visited, int visited_len);

/* Free stigmergy */
void ci_stigmergy_free(CIStigmergy* stig);

/* =========================================================================
 * Emergence Metrics API
 * ========================================================================= */

/* Compute emergence metrics from micro-macro state data */
CIEmergenceMetrics* ci_emergence_compute(const int* micro_states, int n_micro,
                                          const int* macro_states, int n_macro);

/* Is the system strongly emergent (E > 0.7)? */
int ci_emergence_is_strong(const CIEmergenceMetrics* em);

/* Print emergence report */
void ci_emergence_print(const CIEmergenceMetrics* em);

/* Free emergence metrics */
void ci_emergence_free(CIEmergenceMetrics* em);

/* =========================================================================
 * Utility Functions
 * ========================================================================= */

/* Clamp a value to [lo, hi] */
static inline double ci_clamp(double x, double lo, double hi) {
    return (x < lo) ? lo : ((x > hi) ? hi : x);
}

/* Uniform random in [lo, hi] */
double ci_rand_uniform(double lo, double hi);

/* Gaussian random with given mean and std */
double ci_rand_gaussian(double mean, double std);

/* Initialize random seed */
void ci_rand_init(unsigned int seed);

/* =========================================================================
 * Collective IQ API
 * ========================================================================= */

/* Compute collective IQ from group composition */
CICollectiveIQ* ci_collective_iq_create(int n_members, int n_female, int n_male,
                                         double avg_iq, double social_sensitivity,
                                         double turn_taking);

/* Estimate collective IQ using Woolley et al. (2010) model */
double ci_collective_iq_estimate(const CICollectiveIQ* c_iq);

/* Free collective IQ */
void ci_collective_iq_free(CICollectiveIQ* c_iq);

/* =========================================================================
 * Diversity & Performance Metrics (declared here, implemented in collective_metrics.c)
 * ========================================================================= */

double ci_shannon_diversity(const double* values, int n, int n_bins);
double ci_simpson_diversity(const double* values, int n, int n_bins);
double ci_swarm_cohesion(const CISwarm* swarm);
double ci_swarm_alignment(const CISwarm* swarm);
int ci_swarm_has_converged(const CISwarm* swarm, double fitness_tol,
                            double diversity_tol, double velocity_tol);
void ci_swarm_health_report(const CISwarm* swarm);
double ci_group_accuracy_ratio(const CIWisdomOfCrowds* woc);
double ci_group_synergy(const CIWisdomOfCrowds* woc);

#endif /* COLLECTIVE_INTELLIGENCE_H */
