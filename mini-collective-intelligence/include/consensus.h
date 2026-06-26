/*
 * consensus.h — Consensus Protocols in Multi-Agent Systems
 *
 * L4 Fundamental Theorems:
 *   Consensus Convergence (Perron-Frobenius):
 *     For a strongly connected directed graph with row-stochastic update
 *     matrix W(t), the discrete-time consensus protocol
 *       x_i(t+1) = sum_{j in N_i} w_{ij}(t) * x_j(t)
 *     converges to x* = c*1 (all agents agree) iff the graph is rooted
 *     (has a spanning tree) over every interval of sufficient length.
 *
 *   Averaging Consensus:
 *     If W(t) is doubly stochastic and the graph is connected on average,
 *     then lim_{t->inf} x_i(t) = (1/n)*sum x_j(0) for all i.
 *
 *   Convergence Rate:
 *     The algebraic connectivity lambda_2(L) determines the worst-case
 *     convergence rate: ||x(t) - x*|| <= (1 - lambda_2(W))^t * ||x(0) - x*||
 *
 * L2 Core Concepts:
 *   Consensus, agreement protocol, gossip protocol
 *
 * L5 Algorithms:
 *   Average consensus, max/min consensus, weighted consensus,
 *   push-sum (for directed graphs), ratio consensus
 *
 * L7 Applications:
 *   Sensor network fusion, UAV formation control, distributed Kalman
 *   filtering, power grid frequency synchronization, blockchain consensus
 *
 * Reference:
 *   Olfati-Saber, Fax, Murray (2007) "Consensus and Cooperation in
 *     Networked Multi-Agent Systems", Proc. IEEE
 *   Ren, Beard, Atkins (2007) "A survey of consensus problems in
 *     multi-agent coordination", ACC
 *
 * Courses: MIT 6.832, Stanford AA278, Berkeley ME237, CMU 16-782,
 *          Princeton ELE539, Cambridge 4F12, Oxford AIMS CDT, ETH 151-0592
 */

#ifndef CONSENSUS_H
#define CONSENSUS_H

#include "collective_intelligence.h"

typedef enum {
    CONSENSUS_AVERAGE, CONSENSUS_MAX, CONSENSUS_MIN,
    CONSENSUS_WEIGHTED, CONSENSUS_MEDIAN, CONSENSUS_PUSH_SUM, CONSENSUS_RATIO
} ConsensusType;

typedef struct {
    ConsensusType type;
    double  epsilon;
    int     max_iterations;
    double  step_size;
    int     use_metropolis;
    int     use_best_constant;
    double  gossip_prob;
    double  packet_loss_rate;
    int     max_delay;
    int     byzantine_faults;
} ConsensusConfig;

typedef struct {
    double* states;
    double* initial_states;
    int     n_agents;
    double  agreement_error;
    double  consensus_value;
    int     iteration;
    int     converged;
    double* error_history;
    int     history_len;
    int     history_cap;
} ConsensusState;

/* L5 Algorithms */
ConsensusState* consensus_metropolis(const CIGraph* graph,
    const double* initial_values, const ConsensusConfig* cfg);
ConsensusState* consensus_linear(const CIGraph* graph,
    const double* initial_values, const ConsensusConfig* cfg);
ConsensusState* consensus_gossip(const CIGraph* graph,
    const double* initial_values, const ConsensusConfig* cfg);
ConsensusState* consensus_max(const CIGraph* graph,
    const double* initial_values, const ConsensusConfig* cfg);
ConsensusState* consensus_min(const CIGraph* graph,
    const double* initial_values, const ConsensusConfig* cfg);
ConsensusState* consensus_push_sum(const CIGraph* graph,
    const double* initial_values, const ConsensusConfig* cfg);
void consensus_iterate(double* states, int n, double** weights,
    const int** adjacency);

/* L4 Theorems */
double** consensus_metropolis_weights(const CIGraph* graph);
double consensus_convergence_time(const CIGraph* graph, double epsilon);
int consensus_convergence_condition(const CIGraph* graph);
double consensus_spectral_gap(const CIGraph* graph);

/* State management */
ConsensusState* consensus_state_create(const double* initial_values, int n);
double consensus_agreement_error(const ConsensusState* cs);
double consensus_compute_value(const ConsensusState* cs);
void consensus_record_error(ConsensusState* cs);
double consensus_convergence_rate(const ConsensusState* cs);
void consensus_print(const ConsensusState* cs);
void consensus_state_free(ConsensusState* cs);

/* Configurations */
ConsensusConfig consensus_config_default(void);
ConsensusConfig consensus_config_max(void);
ConsensusConfig consensus_config_gossip(void);

/* L3 Continuous-Time Consensus */
typedef struct {
    double*  states;
    double** laplacian;
    int      n;
    double   t;
} ContinuousConsensus;

ContinuousConsensus* ct_consensus_create(int n);
void ct_consensus_set_laplacian(ContinuousConsensus* cc, const CIGraph* graph);
void ct_consensus_step(ContinuousConsensus* cc, double dt);
double ct_consensus_agreement_error(const ContinuousConsensus* cc);
double ct_consensus_eigenvalue_second_smallest(const CIGraph* graph);
void ct_consensus_free(ContinuousConsensus* cc);

/* L8 Byzantine Consensus */
ConsensusState* consensus_byzantine_approximate(const CIGraph* graph,
    const double* initial_values, const ConsensusConfig* cfg);
double byzantine_trimmed_mean(const double* values, int n, int f);

/* L7 Sensor Fusion Application */
typedef struct {
    double* measurements;
    double* variances;
    double* fused_estimate;
    int     n_sensors;
    double  true_value;
} SensorFusion;

SensorFusion* sensor_fusion_create(int n_sensors);
void sensor_fusion_set_measurements(SensorFusion* sf, const double* y,
    const double* sigma2);
void sensor_fusion_run_consensus(SensorFusion* sf, const CIGraph* network,
    const ConsensusConfig* cfg);
double sensor_fusion_estimate(const SensorFusion* sf);
double sensor_fusion_error(const SensorFusion* sf);
void sensor_fusion_free(SensorFusion* sf);

#endif /* CONSENSUS_H */
