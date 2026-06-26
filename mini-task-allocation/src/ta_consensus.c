#include "ta_consensus.h"
#include "ta_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <float.h>

/* ============================================================================
 * Consensus-Based Bundle Algorithm (CBBA)
 *
 * Implements the CBBA as described in:
 *   Choi, Brunet & How, "Consensus-Based Decentralized Auctions for
 *     Robust Task Allocation", IEEE Trans. Robotics, 2009.
 *
 * CBBA has two alternating phases:
 *   1. Bundle Construction: Each agent greedily adds tasks with highest
 *      marginal gain to its bundle.
 *   2. Consensus: Agents exchange winning bid information and resolve
 *      conflicts according to consensus rules.
 *
 * The algorithm converges to a conflict-free assignment in at most
 * N * L_t iterations, where N = number of tasks, L_t = max bundle size.
 * ============================================================================ */

/* ============================================================================
 * CBBA Parameters
 * ============================================================================ */

TACBBAParams ta_cbba_params_default(void) {
    TACBBAParams params;
    params.max_bundle_size = 5;
    params.max_iterations = 100;
    params.score_decay = 0.95;
    params.bid_threshold = 0.01;
    params.use_async = false;
    params.use_time_discount = false;
    return params;
}

void ta_cbba_params_print(const TACBBAParams* params) {
    if (!params) return;
    printf("CBBA Params: L_t=%d N_max=%d lambda=%.3f bid_thresh=%.3f async=%d\n",
           params->max_bundle_size, params->max_iterations,
           params->score_decay, params->bid_threshold, params->use_async);
}

/* ============================================================================
 * Agent Bundle Operations
 * ============================================================================ */

TAAgentBundle* ta_bundle_create(int agent_id, int max_size, int n_tasks) {
    TAAgentBundle* bundle = (TAAgentBundle*)calloc(1, sizeof(TAAgentBundle));
    if (!bundle) return NULL;
    bundle->agent_id = agent_id;
    bundle->entries = (TABundleEntry*)calloc(max_size, sizeof(TABundleEntry));
    bundle->n_entries = 0;
    bundle->capacity = max_size;
    bundle->total_score = 0.0;
    bundle->winning_bids = (double*)calloc(n_tasks, sizeof(double));
    bundle->winning_agents = (int*)malloc(n_tasks * sizeof(int));
    bundle->timestamp = 0.0;
    bundle->iteration = 0;
    if (!bundle->entries || !bundle->winning_bids || !bundle->winning_agents) {
        ta_bundle_free(bundle);
        return NULL;
    }
    for (int t = 0; t < n_tasks; t++) {
        bundle->winning_agents[t] = -1;
    }
    return bundle;
}

void ta_bundle_free(TAAgentBundle* bundle) {
    if (!bundle) return;
    free(bundle->entries);
    free(bundle->winning_bids);
    free(bundle->winning_agents);
    free(bundle);
}

void ta_bundle_clear(TAAgentBundle* bundle) {
    if (!bundle) return;
    bundle->n_entries = 0;
    bundle->total_score = 0.0;
}

bool ta_bundle_is_full(const TAAgentBundle* bundle) {
    return bundle ? bundle->n_entries >= bundle->capacity : true;
}

bool ta_bundle_contains_task(const TAAgentBundle* bundle, int task_id) {
    if (!bundle) return false;
    for (int i = 0; i < bundle->n_entries; i++)
        if (bundle->entries[i].task_id == task_id && bundle->entries[i].is_valid)
            return true;
    return false;
}

/* ============================================================================
 * Score Computation
 *
 * Score incorporates:
 *   1. Task reward / utility for the agent
 *   2. Travel cost from agent position to task location
 *   3. Time discount (if enabled)
 *   4. Bundle position discount (λ^pos)
 *
 * Marginal gain = S_i^{p_i} - S_i^{p_i-1}
 * where S_i^{p_i} is the score of the bundle with the new task
 * inserted at position p_i.
 * ============================================================================ */

double ta_cbba_compute_score(int task_id, int agent_id,
                              const TAAgentBundle* bundle,
                              TATask** tasks, int n_tasks,
                              TAAgent** agents, int n_agents,
                              const TACBBAParams* params) {
    if (!bundle || !tasks || !agents || !params) return 0.0;
    if (task_id < 0 || task_id >= n_tasks) return 0.0;
    if (agent_id < 0 || agent_id >= n_agents) return 0.0;

    TAAgent* agent = agents[agent_id];
    TATask* task = tasks[task_id];
    if (!agent || !task) return 0.0;

    /* Base utility from task */
    double base_utility = ta_task_utility(agent, task, 0.0);

    /* Check capability requirements */
    if (!ta_agent_can_accept(agent, task)) return 0.0;

    /* Time discount: reward decays with task age */
    if (params->use_time_discount) {
        double age = 0.0; /* current_time - task->arrival_time */
        base_utility *= exp(-0.01 * age);
    }

    /* Check if score exceeds threshold */
    if (base_utility < params->bid_threshold) return 0.0;

    return base_utility;
}

double ta_cbba_compute_marginal_gain(int task_id, int insert_pos,
                                      const TAAgentBundle* bundle,
                                      TATask** tasks, int n_tasks,
                                      TAAgent** agents, int n_agents,
                                      const TACBBAParams* params) {
    if (!bundle || !tasks || !agents || !params) return 0.0;

    /* Compute score of bundle with task inserted at position */
    double score_with = 0.0;
    for (int i = 0; i <= bundle->n_entries; i++) {
        int this_task;
        double discount;

        if (i < insert_pos) {
            this_task = bundle->entries[i].task_id;
            discount = pow(params->score_decay, i);
        } else if (i == insert_pos) {
            this_task = task_id;
            discount = pow(params->score_decay, i);
        } else {
            this_task = bundle->entries[i - 1].task_id;
            discount = pow(params->score_decay, i);
        }

        if (this_task >= 0 && this_task < n_tasks) {
            double task_score = ta_cbba_compute_score(this_task, bundle->agent_id,
                                                       bundle, tasks, n_tasks,
                                                       agents, n_agents, params);
            score_with += discount * task_score;
        }
    }

    /* Compute score of bundle without the new task */
    double score_without = 0.0;
    for (int i = 0; i < bundle->n_entries; i++) {
        double discount = pow(params->score_decay, i);
        int tid = bundle->entries[i].task_id;
        double task_score = ta_cbba_compute_score(tid, bundle->agent_id,
                                                   bundle, tasks, n_tasks,
                                                   agents, n_agents, params);
        score_without += discount * task_score;
    }

    return score_with - score_without;
}

/* ============================================================================
 * Bundle Construction Phase
 *
 * For each agent, iteratively add the task with highest marginal gain
 * to the bundle until the bundle is full or no positive marginal gain remains.
 * ============================================================================ */

void ta_cbba_build_bundle(TAAgentBundle* bundle,
                           TATask** tasks, int n_tasks,
                           TAAgent** agents, int n_agents,
                           const TACBBAParams* params) {
    if (!bundle || !tasks || !agents || !params) return;

    ta_bundle_clear(bundle);

    while (!ta_bundle_is_full(bundle)) {
        double best_gain = -DBL_MAX;
        int best_task = -1;
        int best_pos = -1;

        /* For each task not currently in bundle */
        for (int t = 0; t < n_tasks; t++) {
            if (ta_bundle_contains_task(bundle, t)) continue;
            if (!tasks[t] || tasks[t]->status == TA_STATUS_COMPLETED) continue;

            /* For each possible insertion position */
            for (int pos = 0; pos <= bundle->n_entries; pos++) {
                double gain = ta_cbba_compute_marginal_gain(
                    t, pos, bundle, tasks, n_tasks, agents, n_agents, params);

                /* Break ties: higher gain wins; same gain → lower task ID wins */
                if (gain > best_gain + 1e-10 ||
                    (fabs(gain - best_gain) < 1e-10 && t < best_task)) {
                    best_gain = gain;
                    best_task = t;
                    best_pos = pos;
                }
            }
        }

        /* Check if marginal gain is positive */
        if (best_gain < params->bid_threshold || best_task < 0) break;

        /* Insert task at best position */
        /* Shift entries after position */
        for (int i = bundle->n_entries; i > best_pos; i--) {
            bundle->entries[i] = bundle->entries[i - 1];
            bundle->entries[i].position = i;
        }

        bundle->entries[best_pos].task_id = best_task;
        bundle->entries[best_pos].score = best_gain;
        bundle->entries[best_pos].position = best_pos;
        bundle->entries[best_pos].is_valid = true;
        bundle->n_entries++;
        bundle->total_score += best_gain;

        /* Update winning bid: agent claims this task */
        bundle->winning_bids[best_task] = best_gain;
        bundle->winning_agents[best_task] = bundle->agent_id;
    }
}

/* ============================================================================
 * Consensus Phase
 *
 * Consensus rules (from Choi et al. 2009):
 *   1. If receiver has no info: update from sender
 *   2. If sender has no info: keep receiver's
 *   3. If both have info and same winner:
 *      a. Update to max bid
 *      b. If receiver is winner but sender's bid is higher AND sender is
 *         not in receiver's communication history, then receiver resets
 *   4. If different winners: keep higher bid
 *   5. If receiver is the winner of an outdated bid (outbid by sender),
 *      receiver must release the task and rebuild its bundle
 * ============================================================================ */

TAConsensusMessage* ta_consensus_msg_create(int sender_id, int n_tasks) {
    TAConsensusMessage* msg = (TAConsensusMessage*)calloc(1, sizeof(TAConsensusMessage));
    if (!msg) return NULL;
    msg->sender_id = sender_id;
    msg->receiver_id = -1;
    msg->winning_bids = (double*)calloc(n_tasks, sizeof(double));
    msg->winning_agents = (int*)malloc(n_tasks * sizeof(int));
    msg->n_tasks = n_tasks;
    msg->timestamp = 0.0;
    if (!msg->winning_bids || !msg->winning_agents) {
        ta_consensus_msg_free(msg);
        return NULL;
    }
    for (int t = 0; t < n_tasks; t++) msg->winning_agents[t] = -1;
    return msg;
}

void ta_consensus_msg_free(TAConsensusMessage* msg) {
    if (!msg) return;
    free(msg->winning_bids);
    free(msg->winning_agents);
    free(msg);
}

void ta_consensus_msg_send(const TAConsensusMessage* msg,
                            TAAgentBundle* receiver) {
    if (!msg || !receiver) return;

    /* This function encodes the message transmission from sender to receiver.
       In a distributed setting, this would involve communication. Here we
       directly apply consensus rules to the receiver's bundle. */
    (void)msg; /* Message metadata used for logging */

    /* The actual consensus logic is in ta_cbba_consensus_step */
}

void ta_cbba_consensus_step(TAAgentBundle* bundles, int n_agents,
                             int n_tasks, const TACBBAParams* params,
                             bool* any_change) {
    (void)params; /* params reserved for future consensus rule variants */
    if (!bundles || !any_change || n_agents < 2) return;
    if (any_change) *any_change = false;

    /* Each agent shares with every other (full communication topology) */
    for (int a = 0; a < n_agents; a++) {
        for (int b = 0; b < n_agents; b++) {
            if (a == b) continue;

            TAAgentBundle* sender = &bundles[a];
            TAAgentBundle* receiver = &bundles[b];

            bool changed = false;

            for (int t = 0; t < n_tasks; t++) {
                double s_bid = sender->winning_bids[t];
                int s_agent = sender->winning_agents[t];
                double r_bid = receiver->winning_bids[t];
                int r_agent = receiver->winning_agents[t];

                /* Consensus update rules */
                if (s_bid > r_bid) {
                    /* Sender's bid is higher */
                    if (r_agent == receiver->agent_id &&
                        s_agent != receiver->agent_id) {
                        /* Receiver was winning but is outbid → must release */
                        for (int i = 0; i < receiver->n_entries; i++) {
                            if (receiver->entries[i].task_id == t) {
                                receiver->entries[i].is_valid = false;
                                changed = true;
                                break;
                            }
                        }
                    }
                    /* Update winning bid */
                    if (s_bid > r_bid + 1e-10) {
                        receiver->winning_bids[t] = s_bid;
                        receiver->winning_agents[t] = s_agent;
                        changed = true;
                    }
                } else if (fabs(s_bid - r_bid) < 1e-10 && s_agent != r_agent) {
                    /* Tie-breaking: lower agent ID wins */
                    if (s_agent < r_agent && s_agent >= 0) {
                        if (r_agent == receiver->agent_id) {
                            for (int i = 0; i < receiver->n_entries; i++) {
                                if (receiver->entries[i].task_id == t) {
                                    receiver->entries[i].is_valid = false;
                                    changed = true;
                                    break;
                                }
                            }
                        }
                        receiver->winning_agents[t] = s_agent;
                        changed = true;
                    }
                }
            }

            if (changed && any_change) *any_change = true;
        }
    }
}

/* ============================================================================
 * Full CBBA Execution
 * ============================================================================ */

TACBBAState* ta_cbba_create(int n_agents, int n_tasks,
                             const TACBBAParams* params) {
    TACBBAState* state = (TACBBAState*)calloc(1, sizeof(TACBBAState));
    if (!state) return NULL;
    state->n_agents = n_agents;
    state->n_tasks = n_tasks;
    state->params = *params;
    state->current_iteration = 0;
    state->converged = false;
    state->convergence_iter = -1;
    state->global_assignment = (int*)malloc(n_tasks * sizeof(int));
    state->agent_bundles = (TAAgentBundle*)calloc(n_agents, sizeof(TAAgentBundle));
    if (!state->global_assignment || !state->agent_bundles) {
        ta_cbba_free(state);
        return NULL;
    }
    for (int t = 0; t < n_tasks; t++) state->global_assignment[t] = -1;
    /* Initialize bundles lazily on first run */
    for (int a = 0; a < n_agents; a++) {
        /* Initialize with zero entries, allocations set up in run() */
        state->agent_bundles[a].agent_id = a;
        state->agent_bundles[a].entries = NULL;
        state->agent_bundles[a].n_entries = 0;
        state->agent_bundles[a].capacity = params->max_bundle_size;
        state->agent_bundles[a].total_score = 0.0;
        state->agent_bundles[a].winning_bids = NULL;
        state->agent_bundles[a].winning_agents = NULL;
        state->agent_bundles[a].timestamp = 0.0;
        state->agent_bundles[a].iteration = 0;
    }
    return state;
}

void ta_cbba_free(TACBBAState* state) {
    if (!state) return;
    for (int a = 0; a < state->n_agents; a++) {
        free(state->agent_bundles[a].entries);
        free(state->agent_bundles[a].winning_bids);
        free(state->agent_bundles[a].winning_agents);
    }
    free(state->agent_bundles);
    free(state->global_assignment);
    free(state);
}

void ta_cbba_run(TACBBAState* state,
                  TATask** tasks, int n_tasks,
                  TAAgent** agents, int n_agents) {
    if (!state || !tasks || !agents) return;

    /* Initialize bundle data structures properly */
    for (int a = 0; a < state->n_agents; a++) {
        if (!state->agent_bundles[a].entries) {
            state->agent_bundles[a].entries =
                (TABundleEntry*)calloc(state->params.max_bundle_size,
                                        sizeof(TABundleEntry));
        }
        if (!state->agent_bundles[a].winning_bids) {
            state->agent_bundles[a].winning_bids =
                (double*)calloc(state->n_tasks, sizeof(double));
        }
        if (!state->agent_bundles[a].winning_agents) {
            state->agent_bundles[a].winning_agents =
                (int*)malloc(state->n_tasks * sizeof(int));
            for (int t = 0; t < state->n_tasks; t++)
                state->agent_bundles[a].winning_agents[t] = -1;
        }
    }

    /* CBBA main loop */
    for (int iter = 0; iter < state->params.max_iterations; iter++) {
        state->current_iteration = iter + 1;

        /* Phase 1: Bundle Construction */
        for (int a = 0; a < state->n_agents; a++) {
            /* Clear invalidated entries first */
            int write_pos = 0;
            for (int i = 0; i < state->agent_bundles[a].n_entries; i++) {
                if (state->agent_bundles[a].entries[i].is_valid) {
                    if (write_pos != i)
                        state->agent_bundles[a].entries[write_pos] =
                            state->agent_bundles[a].entries[i];
                    write_pos++;
                }
            }
            state->agent_bundles[a].n_entries = write_pos;

            ta_cbba_build_bundle(&state->agent_bundles[a],
                                  tasks, n_tasks, agents, n_agents,
                                  &state->params);
        }

        /* Phase 2: Consensus */
        bool changed = false;
        ta_cbba_consensus_step(state->agent_bundles, state->n_agents,
                                state->n_tasks, &state->params, &changed);

        if (!changed) {
            state->converged = true;
            state->convergence_iter = iter;
            break;
        }
    }

    /* Extract global assignment */
    for (int t = 0; t < n_tasks; t++) {
        state->global_assignment[t] = -1;
        double best_bid = 0.0;
        for (int a = 0; a < state->n_agents; a++) {
            if (state->agent_bundles[a].winning_agents[t] == a &&
                state->agent_bundles[a].winning_bids[t] > best_bid) {
                best_bid = state->agent_bundles[a].winning_bids[t];
                state->global_assignment[t] = a;
            }
        }
    }
}

bool ta_cbba_has_converged(const TACBBAState* state) {
    return state ? state->converged : false;
}

int* ta_cbba_get_assignment(const TACBBAState* state) {
    if (!state) return NULL;
    int* assign = (int*)malloc(state->n_tasks * sizeof(int));
    if (!assign) return NULL;
    memcpy(assign, state->global_assignment, state->n_tasks * sizeof(int));
    return assign;
}

double ta_cbba_total_score(const TACBBAState* state) {
    if (!state) return 0.0;
    double total = 0.0;
    for (int a = 0; a < state->n_agents; a++)
        total += state->agent_bundles[a].total_score;
    return total;
}

void ta_cbba_print_state(const TACBBAState* state) {
    if (!state) return;
    printf("=== CBBA State: iter=%d, converged=%d ===\n",
           state->current_iteration, state->converged);
    for (int a = 0; a < state->n_agents; a++) {
        TAAgentBundle* b = &state->agent_bundles[a];
        printf("  Agent %d: %d entries, score=%.2f\n",
               a, b->n_entries, b->total_score);
        for (int i = 0; i < b->n_entries; i++) {
            printf("    [%d] T%d score=%.2f valid=%d\n",
                   i, b->entries[i].task_id,
                   b->entries[i].score, b->entries[i].is_valid);
        }
    }
    printf("  Global assignment: [");
    for (int t = 0; t < state->n_tasks; t++)
        printf("%d%s", state->global_assignment[t],
               (t < state->n_tasks - 1) ? ", " : "");
    printf("]\n");
}

/* ============================================================================
 * Asynchronous CBBA Extensions
 * ============================================================================ */

void ta_cbba_async_update(TACBBAState* state, int agent_id,
                           TATask** tasks, int n_tasks,
                           TAAgent** agents, int n_agents) {
    if (!state || !tasks || !agents) return;
    if (agent_id < 0 || agent_id >= state->n_agents) return;

    /* Single agent rebuilds bundle and shares with neighbors */
    ta_cbba_build_bundle(&state->agent_bundles[agent_id],
                          tasks, n_tasks, agents, n_agents, &state->params);

    bool dummy;
    ta_cbba_consensus_step(state->agent_bundles, state->n_agents,
                            state->n_tasks, &state->params, &dummy);
    state->current_iteration++;
}

void ta_cbba_handle_new_task(TACBBAState* state, TATask* new_task,
                              TAAgent** agents, int n_agents) {
    if (!state || !new_task || !agents) return;
    /* In full implementation, this would expand the state to accommodate
       the new task. For now, note that CBBA can handle dynamic task arrival
       by having agents include the new task in their next bundle construction. */
    int task_id = new_task->id;
    if (task_id >= state->n_tasks) return;
    state->converged = false;
    (void)n_agents;
}

void ta_cbba_remove_completed(TACBBAState* state, int task_id) {
    if (!state) return;
    /* Remove task from all agent bundles and winning info */
    for (int a = 0; a < state->n_agents; a++) {
        TAAgentBundle* b = &state->agent_bundles[a];
        for (int i = 0; i < b->n_entries; i++) {
            if (b->entries[i].task_id == task_id)
                b->entries[i].is_valid = false;
        }
        if (task_id < state->n_tasks) {
            b->winning_bids[task_id] = 0.0;
            b->winning_agents[task_id] = -1;
        }
    }
    if (task_id < state->n_tasks)
        state->global_assignment[task_id] = -1;
}
