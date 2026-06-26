#ifndef TA_AUCTION_H
#define TA_AUCTION_H

#include "ta_core.h"
#include "ta_assignment.h"

/* ============================================================================
 * Auction-Based Task Allocation
 *
 * Based on:
 *   Bertsekas, D.P. (Auction Algorithms for Network Flow Problems, 1992)
 *   Dias, M.B. et al. (Market-Based Multirobot Coordination: A Survey, 2006)
 *   Zlot & Stentz (Market-Based Multirobot Coordination for Complex Tasks, 2005)
 *   Gerkey & Matarić (Sold!: Auction Methods for Multirobot Coordination, 2002)
 *   Vickrey, W. (Counterspeculation, Auctions, and Competitive Sealed Tenders, 1961)
 * ============================================================================ */

/* --- Bid --- */
typedef struct {
    int agent_id;
    int task_id;
    double bid_value;
    double reservation_price;
    bool is_valid;
    double timestamp;
} TABid;

/* --- Auction Type --- */
typedef enum {
    TA_AUCTION_FIRST_PRICE    = 0,  /* Winner pays their bid */
    TA_AUCTION_SECOND_PRICE   = 1,  /* Vickrey auction: winner pays 2nd highest */
    TA_AUCTION_ENGLISH        = 2,  /* Ascending open-cry */
    TA_AUCTION_DUTCH          = 3,  /* Descending price */
    TA_AUCTION_COMBINATORIAL  = 4,  /* Bids on bundles of tasks */
    TA_AUCTION_VCG            = 5   /* Vickrey-Clarke-Groves mechanism */
} TAAuctionType;

/* --- Auction State --- */
typedef struct {
    TAAuctionType type;
    int auction_id;
    int n_tasks;
    int n_agents;
    int current_round;
    int max_rounds;
    double current_price;
    double price_increment;
    double reserve_price;
    double epsilon;           /* Minimum bid increment (Bertsekas epsilon) */
    TABid* highest_bids;      /* Per-task highest bid */
    TABid* second_bids;       /* Per-task second-highest bid */
    int* winners;             /* winner[t] = winning agent for task t */
    int* provisional;         /* Provisional assignments */
    double* task_prices;      /* Current price for each task */
    bool auction_open;
    double start_time;
    double end_time;
} TAAuction;

/* ============================================================================
 * Auction API
 * ============================================================================ */

TAAuction*  ta_auction_create(TAAuctionType type, int n_tasks, int n_agents,
                              int max_rounds);
void        ta_auction_free(TAAuction* auction);
void        ta_auction_set_epsilon(TAAuction* auction, double epsilon);
void        ta_auction_set_reserve(TAAuction* auction, double reserve);
void        ta_auction_open(TAAuction* auction);
void        ta_auction_close(TAAuction* auction);
bool        ta_auction_is_open(const TAAuction* auction);

/* Bid operations */
TABid       ta_bid_create(int agent_id, int task_id, double value);
bool        ta_auction_submit_bid(TAAuction* auction, const TABid* bid);
void        ta_auction_resolve_round(TAAuction* auction);
bool        ta_auction_is_converged(const TAAuction* auction);
int*        ta_auction_get_winners(const TAAuction* auction, int* n_out);
void        ta_auction_get_payments(const TAAuction* auction, double* payments_out);

/* Full auction execution */
int         ta_auction_run(TAAuction* auction,
                           const TAAssignmentMatrix* cost_matrix,
                           int** assignment_out);
void        ta_auction_print(const TAAuction* auction);

/* Combinatorial auction extensions */
typedef struct {
    int* task_ids;
    int n_tasks;
    int capacity;
} TATaskBundle;

TATaskBundle* ta_task_bundle_create(void);
void        ta_task_bundle_free(TATaskBundle* bundle);
void        ta_task_bundle_add_task(TATaskBundle* bundle, int task_id);
bool        ta_task_bundle_contains(const TATaskBundle* bundle, int task_id);
void        ta_task_bundle_print(const TATaskBundle* bundle);

/* VCG mechanism */
double*     ta_vcg_compute_payments(const TAAssignmentMatrix* cost_matrix,
                                    const int* assignment, int n_tasks, int n_agents);
double      ta_vcg_social_welfare(const TAAssignmentMatrix* util_matrix,
                                  const int* assignment, int n_tasks);

#endif /* TA_AUCTION_H */
