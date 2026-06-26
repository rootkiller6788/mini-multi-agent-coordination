#ifndef TA_ASSIGNMENT_H
#define TA_ASSIGNMENT_H

#include "ta_core.h"

/* ============================================================================
 * Assignment Problem Types and Algorithms
 *
 * Based on:
 *   Kuhn, H.W. (The Hungarian Method for the Assignment Problem, 1955)
 *   Munkres, J. (Algorithms for Assignment and Transportation, 1957)
 *   Gale & Shapley (College Admissions and the Stability of Marriage, 1962)
 *   Bertsekas, D.P. (The Auction Algorithm for Assignment, 1989)
 * ============================================================================ */

/* --- Cost/Utility Matrix --- */
typedef struct {
    double* data;        /* Row-major matrix data */
    int rows;            /* Number of tasks */
    int cols;            /* Number of agents */
    bool is_cost;        /* true = cost matrix (minimize), false = utility (maximize) */
} TAAssignmentMatrix;

/* --- Hungarian Algorithm State --- */
typedef struct {
    int* row_match;      /* row_match[r] = matched column for row r */
    int* col_match;      /* col_match[c] = matched row for column c */
    double* u;           /* Row potentials (dual variables) */
    double* v;           /* Column potentials (dual variables) */
    int* parent;         /* Augmenting path parent pointer */
    int* way;            /* Augmenting path tracking */
    double* minv;        /* Minimum slack values */
    bool* used;          /* Visited columns flag */
} TAHungarianState;

/* --- Stable Matching State (Gale-Shapley) --- */
typedef struct {
    int* match_a;        /* match_a[i] = matched partner of proposer i */
    int* match_b;        /* match_b[j] = matched partner of receiver j */
    int** prefs_a;       /* Preference lists: prefs_a[i][rank] = receiver id */
    int** prefs_b;       /* Preference lists: prefs_b[j][rank] = proposer id */
    int* next_proposal;  /* Next receiver to propose to for each proposer */
    int n_a;             /* Number of proposers */
    int n_b;             /* Number of receivers */
} TAStableMatchState;

/* ============================================================================
 * Assignment Matrix API
 * ============================================================================ */

TAAssignmentMatrix* ta_matrix_create(int rows, int cols, bool is_cost);
void        ta_matrix_free(TAAssignmentMatrix* mat);
void        ta_matrix_set(TAAssignmentMatrix* mat, int row, int col, double val);
double      ta_matrix_get(const TAAssignmentMatrix* mat, int row, int col);
void        ta_matrix_fill_utility(TAAssignmentMatrix* mat, TATask** tasks,
                                   int n_tasks, TAAgent** agents, int n_agents,
                                   double current_time);
void        ta_matrix_print(const TAAssignmentMatrix* mat, const char* title);
TAAssignmentMatrix* ta_matrix_transpose(const TAAssignmentMatrix* mat);
void        ta_matrix_make_square(TAAssignmentMatrix** mat_ptr, double fill_val);

/* ============================================================================
 * Hungarian Algorithm API
 * ============================================================================ */

TAHungarianState* ta_hungarian_create(int n, int m);
void        ta_hungarian_free(TAHungarianState* state);
int         ta_hungarian_solve(TAHungarianState* state, const TAAssignmentMatrix* mat,
                               int** assignment_out);
void        ta_hungarian_get_dual(const TAHungarianState* state, int n,
                                  double** u_out, double** v_out);
double      ta_hungarian_optimal_cost(const TAHungarianState* state,
                                      const TAAssignmentMatrix* mat);
bool        ta_hungarian_verify(const TAHungarianState* state,
                                const TAAssignmentMatrix* mat,
                                const int* assignment, int n);

/* ============================================================================
 * Greedy Assignment API
 * ============================================================================ */

int         ta_greedy_assign(const TAAssignmentMatrix* mat, int** assignment_out);
double      ta_greedy_total_cost(const TAAssignmentMatrix* mat,
                                 const int* assignment, int n);
void        ta_greedy_threshold_assign(TATask** tasks, int n_tasks,
                                       TAAgent** agents, int n_agents,
                                       double threshold, int** assignment_out,
                                       int* n_assigned_out);

/* ============================================================================
 * Stable Matching (Gale-Shapley) API
 * ============================================================================ */

TAStableMatchState* ta_stable_match_create(int n_a, int n_b);
void        ta_stable_match_free(TAStableMatchState* state);
void        ta_stable_match_set_prefs(TAStableMatchState* state,
                                      int** prefs_a, int** prefs_b);
void        ta_stable_match_solve(TAStableMatchState* state);
bool        ta_stable_match_verify(const TAStableMatchState* state);
void        ta_stable_match_print_matches(const TAStableMatchState* state);
void        ta_stable_match_build_prefs_from_utility(
                TAStableMatchState* state,
                const TAAssignmentMatrix* util_a,  /* Proposer utility matrix */
                const TAAssignmentMatrix* util_b); /* Receiver utility matrix */

#endif /* TA_ASSIGNMENT_H */
