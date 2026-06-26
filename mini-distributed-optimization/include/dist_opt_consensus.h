#ifndef DIST_OPT_CONSENSUS_H
#define DIST_OPT_CONSENSUS_H

#include "dist_opt_core.h"

/* ============================================================================
 * Distributed Consensus Protocols
 *
 * Consensus is the fundamental building block of distributed optimization.
 * Agents communicate with neighbors to agree on a common value (average,
 * max, min) despite having different initial values.
 *
 * Theoretical foundations:
 *   DeGroot (1974) - Reaching a Consensus (linear opinion pooling)
 *   Olfati-Saber & Murray (2004) - Consensus and Cooperation in Networked
 *     Multi-Agent Systems
 *   Xiao & Boyd (2004) - Fast Linear Iterations for Distributed Averaging
 *   Jadbabaie, Lin, Morse (2003) - Coordination of Groups of Mobile
 *     Autonomous Agents Using Nearest Neighbor Rules
 *   Ren & Beard (2005) - Consensus Seeking in Multiagent Systems Under
 *     Dynamically Changing Interaction Topologies
 * ============================================================================ */

/* --- Consensus Algorithm Variants --- */

typedef enum {
    CS_AVERAGE_LINEAR,       /* x(t+1) = W * x(t), W doubly stochastic */
    CS_AVERAGE_METROPOLIS,   /* Metropolis-Hastings weights */
    CS_AVERAGE_LAPLACIAN,    /* x(t+1) = (I - eps*L) * x(t) */
    CS_AVERAGE_OPTIMAL,      /* Optimal FDLA weights (Xiao-Boyd) */
    CS_MAX_CONSENSUS,        /* Max consensus: x_i = max_j{x_j} */
    CS_MIN_CONSENSUS,        /* Min consensus */
    CS_RATIO_CONSENSUS,      /* Ratio consensus for directed graphs */
    CS_PUSH_SUM,             /* Push-sum for column-stochastic matrices */
    CS_PUSH_PULL,            /* Push-pull gradient for directed graphs */
    CS_DYNAMIC_CONSENSUS     /* Dynamic average consensus tracker */
} ConsensusAlgorithm;

/* --- Consensus State --- */

typedef struct {
    DOVector** agent_states;      /* Current state of each agent */
    DOVector** agent_states_prev; /* Previous state (for acceleration) */
    int n_agents;
    int dim;
    int max_iterations;
    double tolerance;
    ConsensusAlgorithm algorithm;

    /* Mixing matrix */
    DOMatrix* W;                  /* Doubly stochastic mixing matrix */
    DOMatrix* L;                  /* Graph Laplacian */
    double mixing_step;           /* Step size for Laplacian consensus */

    /* Convergence tracking */
    double* disagreement_history;
    int history_length;
    int history_capacity;

    double current_disagreement;
    int iterations_elapsed;
    bool converged;
} ConsensusState;

/* --- Create / Destroy --- */

ConsensusState* consensus_create(int n_agents, int dim,
                                  ConsensusAlgorithm algo);
void            consensus_free(ConsensusState* cs);
void            consensus_reset(ConsensusState* cs);

/* --- Build Mixing Matrices --- */

/* Build Metropolis-Hastings weight matrix from adjacency */
DOMatrix* consensus_build_metropolis(const DOMatrix* adjacency);

/* Build Laplacian-based weight matrix: W = I - alpha * L */
DOMatrix* consensus_build_laplacian_weights(const DOMatrix* laplacian,
                                              double alpha);

/* Build constant edge-weight matrix (all neighbors equal weight) */
DOMatrix* consensus_build_uniform_weights(const DOMatrix* adjacency);

/* Build optimal symmetric FDLA weights (Xiao & Boyd 2004) */
DOMatrix* consensus_build_optimal_weights(const DOMatrix* adjacency);

/* Build max-degree weights: W_ij = 1/(d_max+1) for neighbors */
DOMatrix* consensus_build_max_degree_weights(const DOMatrix* adjacency);

/* --- Consensus Iteration --- */

/* One step of linear average consensus: x <- W * x */
void consensus_step_average(ConsensusState* cs);

/* One step of max consensus */
void consensus_step_max(ConsensusState* cs);

/* One step of min consensus */
void consensus_step_min(ConsensusState* cs);

/* One step of push-sum consensus (for directed graphs) */
void consensus_step_push_sum(ConsensusState* cs,
                              const DOMatrix* row_stochastic,
                              const DOMatrix* column_stochastic);

/* Run consensus to convergence */
int  consensus_run(ConsensusState* cs);

/* --- Accessors --- */

double consensus_get_disagreement(const ConsensusState* cs);
bool   consensus_has_converged(const ConsensusState* cs);
DOVector* consensus_get_state(const ConsensusState* cs, int agent);
void   consensus_set_state(ConsensusState* cs, int agent, const DOVector* v);
DOVector* consensus_get_average(const ConsensusState* cs);
DOVector* consensus_get_maximum(const ConsensusState* cs);
DOVector* consensus_get_minimum(const ConsensusState* cs);
void   consensus_get_history(const ConsensusState* cs, double** hist, int* len);

/* --- Advanced Consensus Methods --- */

/* Finite-time consensus via successive nullspace projection */
void consensus_finite_time(ConsensusState* cs);

/* Accelerated consensus using Chebyshev polynomials */
void consensus_chebyshev_accelerated(ConsensusState* cs);

/* Dynamic average consensus: track time-varying signals */
void consensus_dynamic_average_step(ConsensusState* cs,
                                     const DOVector** input_signals);

/* Quantized consensus for communication-constrained settings */
void consensus_quantized_step(ConsensusState* cs, int bits);

/* --- Convergence Rate Analysis --- */

/* Compute algebraic connectivity (Fiedler eigenvalue) via power method */
double consensus_algebraic_connectivity(const DOMatrix* laplacian);

/* Estimate convergence rate from spectral gap */
double consensus_convergence_rate(const DOMatrix* W);

/* Compute epsilon-convergence time: iterations needed for given tolerance */
int    consensus_convergence_time(const DOMatrix* W, double epsilon);

#endif /* DIST_OPT_CONSENSUS_H */
