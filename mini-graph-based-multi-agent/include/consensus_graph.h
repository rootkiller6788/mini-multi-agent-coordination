#ifndef CONSENSUS_GRAPH_H
#define CONSENSUS_GRAPH_H

#include "agent_graph.h"

/* ============================================================================
 * Consensus on Graphs
 *
 * Consensus algorithms form the backbone of distributed coordination.
 * Agents exchange information over a communication graph and iteratively
 * update their states to reach agreement.
 *
 * Key references:
 *   Olfati-Saber & Murray, "Consensus Problems in Networks of Agents" (2004)
 *   Ren, Beard & Atkins, "A Survey of Consensus Problems in Multi-agent
 *     Coordination" (2005)
 *   DeGroot, "Reaching a Consensus" (1974) — the original statistical consensus
 *   Xiao & Boyd, "Fast Linear Iterations for Distributed Averaging" (2004)
 *   Tsitsiklis, "Problems in Decentralized Decision Making" (1984)
 *   Jadbabaie, Lin & Morse (2003) — nearest-neighbor rules
 * ============================================================================ */

/* --- Consensus Protocol Types --- */

typedef enum {
    CONSENSUS_AVERAGE = 0,      /* Average consensus: x_i -> avg(x) */
    CONSENSUS_MAX = 1,          /* Max consensus: x_i -> max(x) */
    CONSENSUS_MIN = 2,          /* Min consensus: x_i -> min(x) */
    CONSENSUS_WEIGHTED = 3,     /* Weighted average consensus */
    CONSENSUS_MEDIAN = 4,       /* Median consensus via rank-based update */
    CONSENSUS_RATIO = 5,        /* Ratio consensus for two coupled variables */
    CONSENSUS_MAX_MIN = 6,      /* Simultaneous max-min consensus */
    CONSENSUS_FINITE_TIME = 7,  /* Finite-time consensus (non-smooth) */
    CONSENSUS_EVENT_TRIGGERED = 8, /* Event-triggered consensus */
    CONSENSUS_QUANTIZED = 9,    /* Quantized consensus (discrete values) */
    CONSENSUS_PUSH_SUM = 10,    /* Push-sum for directed graphs */
    CONSENSUS_GOSSIP = 11       /* Randomized gossip protocol */
} ConsensusType;

typedef enum {
    CONSENSUS_DISCRETE = 0,     /* Discrete-time update */
    CONSENSUS_CONTINUOUS = 1,   /* Continuous-time dynamics */
    CONSENSUS_HYBRID = 2        /* Hybrid discrete/continuous */
} ConsensusTimeDomain;

/* --- Convergence Criterion --- */

typedef enum {
    CONV_ABSOLUTE = 0,          /* max|xi - xj| < epsilon */
    CONV_RELATIVE = 1,          /* relative change < epsilon */
    CONV_VARIANCE = 2,          /* variance < epsilon */
    CONV_ENERGY = 3             /* Lyapunov energy < epsilon */
} ConvergenceCriterion;

/* --- Consensus Metrics --- */

typedef struct {
    double initial_disagreement;  /* max|xi(0) - xj(0)| */
    double final_disagreement;    /* max|xi(T) - xj(T)| */
    double convergence_rate;      /* Exponential convergence rate */
    double settling_time;         /* Time to reach epsilon agreement */
    int iterations;               /* Number of iterations used */
    double final_avg;             /* Final consensus value */
    double final_variance;        /* Final variance across agents */
    bool converged;               /* Did consensus actually converge? */
    double* trajectory;           /* Disagreement over time [iterations+1] */
} ConsensusMetrics;

/* --- Consensus State --- */

typedef struct {
    ConsensusType type;
    ConsensusTimeDomain domain;
    ConvergenceCriterion conv_criterion;

    /* Protocol parameters */
    double step_size;             /* Discrete-time step size (or gain) */
    double epsilon;               /* Convergence tolerance */
    int max_iterations;           /* Maximum allowed iterations */
    double quantize_resolution;   /* Step size for quantized consensus */
    double event_threshold;       /* Threshold for event-triggered updates */

    /* Push-sum specific */
    double* psi;                  /* Push-sum auxiliary variable */
    double* out_degree;           /* Out-degree per agent */

    /* Gossip specific */
    double gossip_prob;           /* Probability of pairwise gossip */
    int gossip_pair[2];           /* Current gossip pair */

    /* Current state */
    double* current_values;       /* Current consensus values, size n_agents */
    int dimension;                /* Dimension of consensus variable */
    int iteration;                /* Current iteration count */
    ConsensusMetrics metrics;     /* Performance metrics */
} ConsensusState;

/* ============================================================================
 * API: Consensus Protocol Functions
 * ============================================================================ */

/* State management */
ConsensusState* consensus_create(int n_agents, ConsensusType type,
                                  ConsensusTimeDomain domain, int dim);
void consensus_free(ConsensusState* cs);
void consensus_reset(ConsensusState* cs);
void consensus_set_initial_values(ConsensusState* cs, const double* values);
void consensus_set_initial_matrix(ConsensusState* cs, const double** values,
                                   int n_agents, int dim);

/* Protocol execution */
int consensus_step(ConsensusState* cs, AgentGraph* graph);
int consensus_run(ConsensusState* cs, AgentGraph* graph,
                  int max_iters, double epsilon);
int consensus_run_until_convergence(ConsensusState* cs, AgentGraph* graph);

/* Protocol implementations — each is a distinct mathematical method */
int consensus_average_discrete(ConsensusState* cs, AgentGraph* graph);
int consensus_average_continuous(ConsensusState* cs, AgentGraph* graph, double dt);
int consensus_max_discrete(ConsensusState* cs, AgentGraph* graph);
int consensus_min_discrete(ConsensusState* cs, AgentGraph* graph);
int consensus_weighted_discrete(ConsensusState* cs, const double* weights,
                                 AgentGraph* graph);
int consensus_ratio_discrete(ConsensusState* cs, AgentGraph* graph);
int consensus_finite_time_discrete(ConsensusState* cs, AgentGraph* graph);
int consensus_event_triggered(ConsensusState* cs, AgentGraph* graph);
int consensus_quantized_discrete(ConsensusState* cs, AgentGraph* graph, double q_step);
int consensus_push_sum_directed(ConsensusState* cs, AgentGraph* graph);
int consensus_gossip_pairwise(ConsensusState* cs, AgentGraph* graph);
int consensus_gossip_broadcast(ConsensusState* cs, AgentGraph* graph);

/* Analysis */
double consensus_lyapunov_function(const ConsensusState* cs, const AgentGraph* graph);
double consensus_disagreement_measure(const ConsensusState* cs);
void consensus_compute_metrics(ConsensusState* cs);
bool consensus_has_converged(const ConsensusState* cs, double epsilon);
double consensus_convergence_rate_bound(const AgentGraph* graph, double step);

/* Metropolis-Hastings weights */
void consensus_metropolis_weights(const AgentGraph* graph, double* weights_out);
void consensus_max_degree_weights(const AgentGraph* graph, double* weights_out);
void consensus_optimal_weights(const AgentGraph* graph, double* weights_out);
void consensus_local_degree_weights(const AgentGraph* graph, double* weights_out);

/* Output */
void consensus_print_state(const ConsensusState* cs);
void consensus_print_metrics(const ConsensusState* cs);

#endif /* CONSENSUS_GRAPH_H */