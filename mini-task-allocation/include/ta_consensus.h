#ifndef TA_CONSENSUS_H
#define TA_CONSENSUS_H

#include "ta_core.h"

/* ============================================================================
 * Consensus-Based Task Allocation
 *
 * Based on:
 *   Choi, Brunet & How (Consensus-Based Decentralized Auctions for
 *     Robust Task Allocation, IEEE Trans. Robotics 2009)
 *   Hunt, Meng, et al. (Consensus-Based Bundle Algorithm (CBBA), 2014)
 *   Johnson, Choi, et al. (Asynchronous CBBA for Multi-Agent Task
 *     Allocation, 2017)
 *   Ponda, Johnson, et al. (Distributed Planning Strategies for CBBA, 2015)
 * ============================================================================ */

/* --- Bundle Entry (CBBA) --- */
typedef struct {
    int task_id;
    double score;
    int position;         /* Position in the bundle (0 = first) */
    bool is_valid;
} TABundleEntry;

/* --- Agent Bundle --- */
typedef struct {
    int agent_id;
    TABundleEntry* entries;
    int n_entries;
    int capacity;
    double total_score;
    double* winning_bids;  /* Agent's belief about highest bid for each task */
    int* winning_agents;   /* Agent's belief about winner for each task */
    double timestamp;
    int iteration;
} TAAgentBundle;

/* --- CBBA Consensus Message --- */
typedef struct {
    int sender_id;
    int receiver_id;
    double* winning_bids;
    int* winning_agents;
    double timestamp;
    int n_tasks;
} TAConsensusMessage;

/* --- CBBA Parameters --- */
typedef struct {
    int max_bundle_size;       /* L_t: max tasks per agent */
    int max_iterations;        /* N_max: max consensus iterations */
    double score_decay;        /* λ: score discount for later bundle positions */
    double bid_threshold;      /* Minimum bid to consider */
    bool use_async;            /* Use asynchronous consensus */
    bool use_time_discount;    /* Discount scores by task arrival time */
} TACBBAParams;

/* --- CBBA System State --- */
typedef struct {
    TAAgentBundle* agent_bundles;
    int n_agents;
    int n_tasks;
    TACBBAParams params;
    int current_iteration;
    bool converged;
    int convergence_iter;
    int* global_assignment;   /* Converged assignment: task → agent */
} TACBBAState;

/* ============================================================================
 * CBBA API
 * ============================================================================ */

TACBBAParams ta_cbba_params_default(void);
void        ta_cbba_params_print(const TACBBAParams* params);

TAAgentBundle* ta_bundle_create(int agent_id, int max_size, int n_tasks);
void        ta_bundle_free(TAAgentBundle* bundle);
void        ta_bundle_clear(TAAgentBundle* bundle);
bool        ta_bundle_is_full(const TAAgentBundle* bundle);
bool        ta_bundle_contains_task(const TAAgentBundle* bundle, int task_id);

/* Score computation */
double      ta_cbba_compute_score(int task_id, int agent_id,
                                  const TAAgentBundle* bundle,
                                  TATask** tasks, int n_tasks,
                                  TAAgent** agents, int n_agents,
                                  const TACBBAParams* params);
double      ta_cbba_compute_marginal_gain(int task_id, int insert_pos,
                                          const TAAgentBundle* bundle,
                                          TATask** tasks, int n_tasks,
                                          TAAgent** agents, int n_agents,
                                          const TACBBAParams* params);

/* Bundle construction phase */
void        ta_cbba_build_bundle(TAAgentBundle* bundle,
                                 TATask** tasks, int n_tasks,
                                 TAAgent** agents, int n_agents,
                                 const TACBBAParams* params);

/* Consensus phase */
TAConsensusMessage* ta_consensus_msg_create(int sender_id, int n_tasks);
void        ta_consensus_msg_free(TAConsensusMessage* msg);
void        ta_consensus_msg_send(const TAConsensusMessage* msg,
                                  TAAgentBundle* receiver_bundle);
void        ta_cbba_consensus_step(TAAgentBundle* bundles, int n_agents,
                                   int n_tasks, const TACBBAParams* params,
                                   bool* any_change);

/* Full CBBA execution */
TACBBAState* ta_cbba_create(int n_agents, int n_tasks,
                             const TACBBAParams* params);
void        ta_cbba_free(TACBBAState* state);
void        ta_cbba_run(TACBBAState* state,
                        TATask** tasks, int n_tasks,
                        TAAgent** agents, int n_agents);
bool        ta_cbba_has_converged(const TACBBAState* state);
int*        ta_cbba_get_assignment(const TACBBAState* state);
double      ta_cbba_total_score(const TACBBAState* state);
void        ta_cbba_print_state(const TACBBAState* state);

/* Asynchronous CBBA extensions */
void        ta_cbba_async_update(TACBBAState* state, int agent_id,
                                 TATask** tasks, int n_tasks,
                                 TAAgent** agents, int n_agents);
void        ta_cbba_handle_new_task(TACBBAState* state, TATask* new_task,
                                    TAAgent** agents, int n_agents);
void        ta_cbba_remove_completed(TACBBAState* state, int task_id);

#endif /* TA_CONSENSUS_H */
