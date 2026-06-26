#include "ta_auction.h"
#include "ta_core.h"
#include "ta_assignment.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <float.h>

/* ============================================================================
 * Auction Algorithm Implementation
 *
 * Based on Bertsekas'' Auction Algorithm for the Assignment Problem
 * (Annals of Operations Research, 1988; Mathematical Programming, 1992).
 *
 * The auction algorithm solves the assignment problem by having agents
 * "bid" on tasks based on their current price. Prices increase until
 * an equilibrium is reached (epsilon-complementary slackness).
 *
 * Complexity: O(n * m * log(nC/eps)) worst-case, where C = max cost.
 * ============================================================================ */

/* ============================================================================
 * Bid Operations
 * ============================================================================ */

TABid ta_bid_create(int agent_id, int task_id, double value) {
    TABid bid;
    bid.agent_id = agent_id;
    bid.task_id = task_id;
    bid.bid_value = value;
    bid.reservation_price = 0.0;
    bid.is_valid = true;
    bid.timestamp = 0.0;
    return bid;
}

/* ============================================================================
 * Auction Management
 * ============================================================================ */

TAAuction* ta_auction_create(TAAuctionType type, int n_tasks, int n_agents,
                              int max_rounds) {
    TAAuction* auction = (TAAuction*)calloc(1, sizeof(TAAuction));
    if (!auction) return NULL;
    auction->type = type;
    auction->auction_id = rand() % 10000;
    auction->n_tasks = n_tasks;
    auction->n_agents = n_agents;
    auction->current_round = 0;
    auction->max_rounds = max_rounds;
    auction->current_price = 0.0;
    auction->price_increment = 1.0;
    auction->reserve_price = 0.0;
    auction->epsilon = 0.01;
    auction->highest_bids = (TABid*)calloc(n_tasks, sizeof(TABid));
    auction->second_bids = (TABid*)calloc(n_tasks, sizeof(TABid));
    auction->winners = (int*)malloc(n_tasks * sizeof(int));
    auction->provisional = (int*)malloc(n_tasks * sizeof(int));
    auction->task_prices = (double*)calloc(n_tasks, sizeof(double));
    auction->auction_open = false;
    auction->start_time = 0.0;
    auction->end_time = 0.0;
    if (!auction->highest_bids || !auction->second_bids || !auction->winners ||
        !auction->provisional || !auction->task_prices) {
        ta_auction_free(auction);
        return NULL;
    }
    for (int t = 0; t < n_tasks; t++) {
        auction->winners[t] = -1;
        auction->provisional[t] = -1;
    }
    return auction;
}

void ta_auction_free(TAAuction* auction) {
    if (!auction) return;
    free(auction->highest_bids);
    free(auction->second_bids);
    free(auction->winners);
    free(auction->provisional);
    free(auction->task_prices);
    free(auction);
}

void ta_auction_set_epsilon(TAAuction* auction, double epsilon) {
    if (auction && epsilon > 0.0) auction->epsilon = epsilon;
}

void ta_auction_set_reserve(TAAuction* auction, double reserve) {
    if (auction) auction->reserve_price = reserve;
}

void ta_auction_open(TAAuction* auction) {
    if (!auction) return;
    auction->auction_open = true;
    auction->current_round = 0;
    auction->start_time = 0.0;
}

void ta_auction_close(TAAuction* auction) {
    if (!auction) return;
    auction->auction_open = false;
    auction->end_time = (double)auction->current_round;
}

bool ta_auction_is_open(const TAAuction* auction) {
    return auction ? auction->auction_open : false;
}

/* ============================================================================
 * Bid Submission and Resolution
 * ============================================================================ */

bool ta_auction_submit_bid(TAAuction* auction, const TABid* bid) {
    if (!auction || !bid || !bid->is_valid) return false;
    int t = bid->task_id;
    if (t < 0 || t >= auction->n_tasks) return false;

    /* Check reserve price */
    if (bid->bid_value < auction->reserve_price) return false;

    /* Check current price for English/Dutch variants */
    if (auction->type == TA_AUCTION_ENGLISH &&
        bid->bid_value < auction->task_prices[t]) return false;

    /* Update highest and second-highest bids */
    if (bid->bid_value > auction->highest_bids[t].bid_value) {
        auction->second_bids[t] = auction->highest_bids[t];
        auction->highest_bids[t] = *bid;
        auction->provisional[t] = bid->agent_id;

        /* Price update: Bertsekas auction */
        if (auction->type != TA_AUCTION_SECOND_PRICE) {
            double new_price = bid->bid_value -
                (bid->bid_value - auction->second_bids[t].bid_value) * 0.5;
            if (new_price > auction->task_prices[t])
                auction->task_prices[t] = new_price;
        }
        return true;
    } else if (bid->bid_value > auction->second_bids[t].bid_value) {
        auction->second_bids[t] = *bid;
        return true;
    }
    return false;
}

void ta_auction_resolve_round(TAAuction* auction) {
    if (!auction) return;
    /* Finalize provisional winners for this round */
    for (int t = 0; t < auction->n_tasks; t++) {
        if (auction->provisional[t] >= 0) {
            auction->winners[t] = auction->provisional[t];
        }
    }
    auction->current_round++;
}

bool ta_auction_is_converged(const TAAuction* auction) {
    if (!auction) return true;
    /* Convergence: no bid changes in the last round, or max rounds exceeded */
    if (auction->current_round >= auction->max_rounds) return true;
    /* Check epsilon-complementary slackness for Bertsekas convergence */
    bool all_assigned = true;
    for (int t = 0; t < auction->n_tasks; t++) {
        if (auction->winners[t] < 0) { all_assigned = false; break; }
    }
    return all_assigned;
}

int* ta_auction_get_winners(const TAAuction* auction, int* n_out) {
    if (!auction) return NULL;
    int* out = (int*)malloc(auction->n_tasks * sizeof(int));
    if (!out) return NULL;
    int count = 0;
    for (int t = 0; t < auction->n_tasks; t++) {
        out[t] = auction->winners[t];
        if (auction->winners[t] >= 0) count++;
    }
    if (n_out) *n_out = count;
    return out;
}

void ta_auction_get_payments(const TAAuction* auction, double* payments_out) {
    if (!auction || !payments_out) return;
    for (int t = 0; t < auction->n_tasks; t++) {
        switch (auction->type) {
            case TA_AUCTION_FIRST_PRICE:
                payments_out[t] = auction->highest_bids[t].bid_value;
                break;
            case TA_AUCTION_SECOND_PRICE:
            case TA_AUCTION_VCG:
                payments_out[t] = auction->second_bids[t].bid_value;
                break;
            default:
                payments_out[t] = auction->highest_bids[t].bid_value;
                break;
        }
    }
}

/* ============================================================================
 * Full Auction Execution (Bertsekas epsilon-relaxation)
 *
 * Each agent repeatedly bids on the task that gives it the best
 * "value - price" margin. Prices rise until all agents are assigned
 * or the epsilon-relaxation condition holds.
 * ============================================================================ */

int ta_auction_run(TAAuction* auction,
                    const TAAssignmentMatrix* cost_matrix,
                    int** assignment_out) {
    if (!auction || !cost_matrix || !assignment_out) return 0;
    int n = cost_matrix->rows;  /* tasks */
    int m = cost_matrix->cols;  /* agents */
    if (n == 0 || m == 0) return 0;

    /* For auction, agents bid on tasks: we transpose to have agents as rows,
       tasks as columns (each agent picks best task) */
    TAAssignmentMatrix* util = ta_matrix_transpose(cost_matrix);
    if (!util) return 0;

    /* Initialize: all agents unassigned, all prices 0 */
    int* agent_task = (int*)malloc(m * sizeof(int));
    bool* task_assigned = (bool*)calloc(n, sizeof(bool));
    for (int a = 0; a < m; a++) agent_task[a] = -1;

    int count = 0;
    int round = 0;
    double eps = auction->epsilon;

    while (round < auction->max_rounds && count < n && count < m) {
        bool changed = false;
        for (int a = 0; a < m; a++) {
            if (agent_task[a] >= 0) continue; /* Already assigned */

            /* Find best and second-best tasks for this agent */
            double best_val = -DBL_MAX;
            double second_best = -DBL_MAX;
            int best_t = -1;

            for (int t = 0; t < n; t++) {
                double net_val = ta_matrix_get(util, a, t) - auction->task_prices[t];
                if (net_val > best_val) {
                    second_best = best_val;
                    best_val = net_val;
                    best_t = t;
                } else if (net_val > second_best) {
                    second_best = net_val;
                }
            }

            if (best_t < 0) continue;

            /* Bid: raise price such that this task becomes slightly less attractive
               than the second-best. epsilon controls optimality gap. */
            double bid_increment = (best_val - second_best) + eps;
            auction->task_prices[best_t] += bid_increment;

            /* Update provisional assignment */
            int prev_agent = -1;
            for (int ap = 0; ap < m; ap++) {
                if (ap != a && agent_task[ap] == best_t) { prev_agent = ap; break; }
            }
            if (prev_agent >= 0) {
                agent_task[prev_agent] = -1; /* Unassign previous */
            }
            agent_task[a] = best_t;
            changed = true;
        }

        /* Count assignments */
        count = 0;
        for (int a = 0; a < m; a++) {
            if (agent_task[a] >= 0) count++;
        }
        round++;
        if (!changed) break;
    }

    auction->current_round = round;

    /* Build output assignment: task → agent */
    int* assign = (int*)malloc(n * sizeof(int));
    for (int t = 0; t < n; t++) assign[t] = -1;
    for (int a = 0; a < m; a++) {
        if (agent_task[a] >= 0 && agent_task[a] < n) {
            assign[agent_task[a]] = a;
        }
    }

    *assignment_out = assign;
    ta_matrix_free(util);
    free(agent_task);
    free(task_assigned);
    return count;
}

void ta_auction_print(const TAAuction* auction) {
    if (!auction) return;
    printf("=== Auction %d (type=%d) ===\n", auction->auction_id, auction->type);
    printf("  tasks=%d agents=%d round=%d/%d open=%d epsilon=%.4f\n",
           auction->n_tasks, auction->n_agents,
           auction->current_round, auction->max_rounds,
           auction->auction_open, auction->epsilon);
    for (int t = 0; t < auction->n_tasks; t++) {
        printf("  T%d: price=%.2f winner=%d highest=%.2f second=%.2f\n",
               t, auction->task_prices[t], auction->winners[t],
               auction->highest_bids[t].bid_value,
               auction->second_bids[t].bid_value);
    }
}

/* ============================================================================
 * Task Bundle (for Combinatorial Auctions)
 * ============================================================================ */

TATaskBundle* ta_task_bundle_create(void) {
    TATaskBundle* bundle = (TATaskBundle*)calloc(1, sizeof(TATaskBundle));
    if (!bundle) return NULL;
    bundle->task_ids = NULL;
    bundle->n_tasks = 0;
    bundle->capacity = 0;
    return bundle;
}

void ta_task_bundle_free(TATaskBundle* bundle) {
    if (!bundle) return;
    free(bundle->task_ids);
    free(bundle);
}

void ta_task_bundle_add_task(TATaskBundle* bundle, int task_id) {
    if (!bundle) return;
    if (bundle->n_tasks >= bundle->capacity) {
        bundle->capacity = (bundle->capacity == 0) ? 4 : bundle->capacity * 2;
        bundle->task_ids = (int*)realloc(bundle->task_ids,
                                          bundle->capacity * sizeof(int));
    }
    bundle->task_ids[bundle->n_tasks++] = task_id;
}

bool ta_task_bundle_contains(const TATaskBundle* bundle, int task_id) {
    if (!bundle) return false;
    for (int i = 0; i < bundle->n_tasks; i++)
        if (bundle->task_ids[i] == task_id) return true;
    return false;
}

void ta_task_bundle_print(const TATaskBundle* bundle) {
    if (!bundle) return;
    printf("Bundle (%d tasks): [", bundle->n_tasks);
    for (int i = 0; i < bundle->n_tasks; i++)
        printf("%d%s", bundle->task_ids[i],
               (i < bundle->n_tasks - 1) ? ", " : "");
    printf("]\n");
}

/* ============================================================================
 * VCG (Vickrey-Clarke-Groves) Mechanism
 *
 * Each agent pays the externality it imposes on others:
 * payment_i = social_welfare(without i) - social_welfare(with i, excluding i's benefit)
 *
 * Reference: Vickrey (1961), Clarke (1971), Groves (1973)
 * ============================================================================ */

double* ta_vcg_compute_payments(const TAAssignmentMatrix* cost_matrix,
                                 const int* assignment, int n_tasks, int n_agents) {
    if (!cost_matrix || !assignment || n_tasks <= 0 || n_agents <= 0) return NULL;
    double* payments = (double*)calloc(n_agents, sizeof(double));
    if (!payments) return NULL;

    /* Optimal social welfare with all agents */
    double optimal_sw = 0.0;
    for (int t = 0; t < n_tasks; t++) {
        if (assignment[t] >= 0)
            optimal_sw += ta_matrix_get(cost_matrix, t, assignment[t]);
    }

    /* For each agent, compute welfare without that agent */
    for (int a = 0; a < n_agents; a++) {
        /* Remove agent a: replace its column with high cost */
        TAAssignmentMatrix* mat_without = ta_matrix_create(n_tasks, n_agents - 1, true);
        if (!mat_without) continue;

        for (int t = 0; t < n_tasks; t++) {
            int col_out = 0;
            for (int ac = 0; ac < n_agents; ac++) {
                if (ac == a) continue;
                ta_matrix_set(mat_without, t, col_out,
                              ta_matrix_get(cost_matrix, t, ac));
                col_out++;
            }
        }

        /* Solve without agent a */
        int* assign_without = NULL;
        TAHungarianState* hs = ta_hungarian_create(n_tasks, n_agents - 1);
        if (hs) {
            ta_hungarian_solve(hs, mat_without, &assign_without);
            double sw_without = 0.0;
            for (int t = 0; t < n_tasks && assign_without; t++) {
                if (assign_without[t] >= 0)
                    sw_without += ta_matrix_get(mat_without, t, assign_without[t]);
            }
            /* VCG payment = (welfare without a) - (welfare with a, excluding a's own cost) */
            double welfare_others_with_a = optimal_sw;
            for (int t = 0; t < n_tasks; t++) {
                if (assignment[t] == a)
                    welfare_others_with_a -= ta_matrix_get(cost_matrix, t, a);
            }
            payments[a] = sw_without - welfare_others_with_a;
            if (payments[a] < 0) payments[a] = 0.0;

            ta_hungarian_free(hs);
            free(assign_without);
        }
        ta_matrix_free(mat_without);
    }
    return payments;
}

double ta_vcg_social_welfare(const TAAssignmentMatrix* util_matrix,
                              const int* assignment, int n_tasks) {
    if (!util_matrix || !assignment) return 0.0;
    double sw = 0.0;
    for (int t = 0; t < n_tasks; t++) {
        if (assignment[t] >= 0 && assignment[t] < util_matrix->cols)
            sw += ta_matrix_get(util_matrix, t, assignment[t]);
    }
    return sw;
}
