#include "ta_assignment.h"
#include "ta_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <float.h>

/* ============================================================================
 * Assignment Matrix
 * ============================================================================ */

TAAssignmentMatrix* ta_matrix_create(int rows, int cols, bool is_cost) {
    TAAssignmentMatrix* mat = (TAAssignmentMatrix*)calloc(1, sizeof(TAAssignmentMatrix));
    if (!mat) return NULL;
    mat->rows = rows;
    mat->cols = cols;
    mat->is_cost = is_cost;
    mat->data = (double*)calloc(rows * cols, sizeof(double));
    return mat;
}

void ta_matrix_free(TAAssignmentMatrix* mat) {
    if (!mat) return;
    free(mat->data);
    free(mat);
}

void ta_matrix_set(TAAssignmentMatrix* mat, int row, int col, double val) {
    if (!mat || row < 0 || row >= mat->rows || col < 0 || col >= mat->cols) return;
    mat->data[row * mat->cols + col] = val;
}

double ta_matrix_get(const TAAssignmentMatrix* mat, int row, int col) {
    if (!mat || row < 0 || row >= mat->rows || col < 0 || col >= mat->cols)
        return 0.0;
    return mat->data[row * mat->cols + col];
}

void ta_matrix_fill_utility(TAAssignmentMatrix* mat, TATask** tasks,
                             int n_tasks, TAAgent** agents, int n_agents,
                             double current_time) {
    if (!mat || !tasks || !agents) return;
    for (int t = 0; t < n_tasks && t < mat->rows; t++) {
        for (int a = 0; a < n_agents && a < mat->cols; a++) {
            double util = ta_task_utility(agents[a], tasks[t], current_time);
            /* Convert to cost for minimization if needed */
            if (mat->is_cost) {
                double max_util = tasks[t]->reward;
                util = (max_util > 0) ? max_util - util : -util;
            }
            ta_matrix_set(mat, t, a, util);
        }
    }
}

void ta_matrix_print(const TAAssignmentMatrix* mat, const char* title) {
    if (!mat) return;
    if (title) printf("=== %s (%dx%d, %s) ===\n", title, mat->rows, mat->cols,
                      mat->is_cost ? "cost" : "utility");
    for (int i = 0; i < mat->rows; i++) {
        for (int j = 0; j < mat->cols; j++)
            printf("%8.2f ", mat->data[i * mat->cols + j]);
        printf("\n");
    }
}

TAAssignmentMatrix* ta_matrix_transpose(const TAAssignmentMatrix* mat) {
    if (!mat) return NULL;
    TAAssignmentMatrix* t = ta_matrix_create(mat->cols, mat->rows, mat->is_cost);
    if (!t) return NULL;
    for (int i = 0; i < mat->rows; i++)
        for (int j = 0; j < mat->cols; j++)
            t->data[j * t->cols + i] = mat->data[i * mat->cols + j];
    return t;
}

void ta_matrix_make_square(TAAssignmentMatrix** mat_ptr, double fill_val) {
    if (!mat_ptr || !*mat_ptr) return;
    TAAssignmentMatrix* mat = *mat_ptr;
    if (mat->rows == mat->cols) return;
    int n = (mat->rows > mat->cols) ? mat->rows : mat->cols;
    TAAssignmentMatrix* sq = ta_matrix_create(n, n, mat->is_cost);
    if (!sq) return;
    for (int i = 0; i < mat->rows; i++)
        for (int j = 0; j < mat->cols; j++)
            sq->data[i * n + j] = mat->data[i * mat->cols + j];
    for (int i = mat->rows; i < n; i++)
        for (int j = 0; j < n; j++)
            sq->data[i * n + j] = fill_val;
    for (int i = 0; i < mat->rows; i++)
        for (int j = mat->cols; j < n; j++)
            sq->data[i * n + j] = fill_val;
    ta_matrix_free(mat);
    *mat_ptr = sq;
}

/* ============================================================================
 * Hungarian Algorithm
 *
 * Solves min-cost assignment for n rows × m cols, where n <= m.
 * Reference: Kuhn (1955), Munkres (1957), implemented as O(n²m) primal-dual.
 * ============================================================================ */

TAHungarianState* ta_hungarian_create(int n, int m) {
    TAHungarianState* state = (TAHungarianState*)calloc(1, sizeof(TAHungarianState));
    if (!state) return NULL;
    (void)(n > m ? n : m); /* Buffer for square allocation if needed */
    int mc = m + 1; /* +1 for dummy column 0 in standard Hungarian */
    state->row_match = (int*)malloc(n * sizeof(int));
    state->col_match = (int*)malloc(m * sizeof(int));
    state->u = (double*)calloc(n + 1, sizeof(double));
    state->v = (double*)calloc(mc, sizeof(double));
    state->parent = (int*)malloc(mc * sizeof(int));
    state->way = (int*)malloc(mc * sizeof(int));
    state->minv = (double*)malloc(mc * sizeof(double));
    state->used = (bool*)malloc(mc * sizeof(bool));
    if (!state->row_match || !state->col_match || !state->u || !state->v ||
        !state->parent || !state->way || !state->minv || !state->used) {
        ta_hungarian_free(state);
        return NULL;
    }
    for (int i = 0; i < n; i++) state->row_match[i] = -1;
    for (int j = 0; j < m; j++) state->col_match[j] = -1;
    return state;
}

void ta_hungarian_free(TAHungarianState* state) {
    if (!state) return;
    free(state->row_match);
    free(state->col_match);
    free(state->u);
    free(state->v);
    free(state->parent);
    free(state->way);
    free(state->minv);
    free(state->used);
    free(state);
}

int ta_hungarian_solve(TAHungarianState* hs, const TAAssignmentMatrix* mat,
                        int** assignment_out) {
    if (!hs || !mat) return 0;
    int n = mat->rows;
    int m = mat->cols;
    if (n == 0 || m == 0) return 0;

    /* Hungarian algorithm using dummy column 0 scheme.
       Arrays: parent, way, minv, used are size m+1 (index 0 is dummy).
       u is size n+1, v is size m+1.
       Real column indices: 1..m; dummy column 0 is always free. */

    int mi = m + 1; /* size including dummy */
    /* Ensure n <= m: if n > m, pad with infinite-cost dummy tasks */

    /* Initialize potentials */
    for (int i = 0; i <= n; i++) hs->u[i] = 0.0;
    for (int j = 0; j < mi; j++) hs->v[j] = 0.0;
    for (int i = 0; i < n; i++) hs->row_match[i] = -1;
    for (int j = 0; j < m; j++) hs->col_match[j] = -1;

    /* Assign each row */
    for (int i = 0; i < n; i++) {
        hs->parent[0] = i;
        int j0 = 0;
        for (int j = 0; j < mi; j++) {
            hs->minv[j] = DBL_MAX;
            hs->used[j] = false;
        }

        do {
            hs->used[j0] = true;
            int i0 = hs->parent[j0];
            double delta = DBL_MAX;
            int j1 = 0;

            /* Search real columns 1..m */
            for (int j = 1; j < mi; j++) {
                if (!hs->used[j]) {
                    int real_col = j - 1; /* map back to cost matrix */
                    double cur = (real_col < m)
                        ? mat->data[i0 * mat->cols + real_col] - hs->u[i0] - hs->v[j]
                        : DBL_MAX;
                    if (cur < hs->minv[j]) {
                        hs->minv[j] = cur;
                        hs->way[j] = j0;
                    }
                    if (hs->minv[j] < delta) {
                        delta = hs->minv[j];
                        j1 = j;
                    }
                }
            }

            /* Update potentials */
            for (int j = 0; j < mi; j++) {
                if (hs->used[j]) {
                    hs->u[hs->parent[j]] += delta;
                    hs->v[j] -= delta;
                } else {
                    hs->minv[j] -= delta;
                }
            }
            if (j1 == 0) break; /* No unvisited column found, cannot augment */
            j0 = j1;
        } while (j0 > 0 && j0 <= m && hs->col_match[j0 - 1] != -1);

        if (j0 == 0) continue; /* Could not augment this row */

        /* Augmenting path: update matches */
        do {
            int j1 = hs->way[j0];
            int real_col = j0 - 1;
            hs->parent[j0] = hs->parent[j1];
            hs->col_match[real_col] = hs->parent[j0];
            if (hs->row_match[hs->parent[j0]] >= 0)
                hs->col_match[hs->row_match[hs->parent[j0]]] = -1;
            hs->row_match[hs->parent[j0]] = real_col;
            j0 = j1;
        } while (j0 > 0);
    }

    /* Extract assignment: row_match[i] = real column index, or -1 */
    int* assign = (int*)malloc(mat->rows * sizeof(int));
    int count = 0;
    for (int i = 0; i < mat->rows; i++) {
        assign[i] = (i < n && hs->row_match[i] >= 0 && hs->row_match[i] < mat->cols)
                     ? hs->row_match[i] : -1;
        if (assign[i] >= 0) count++;
    }
    *assignment_out = assign;
    return count;
}

void ta_hungarian_get_dual(const TAHungarianState* state, int n,
                            double** u_out, double** v_out) {
    if (!state) return;
    if (u_out) {
        *u_out = (double*)malloc(n * sizeof(double));
        memcpy(*u_out, state->u, n * sizeof(double));
    }
    if (v_out) {
        *v_out = (double*)malloc(n * sizeof(double));
        memcpy(*v_out, state->v, n * sizeof(double));
    }
}

double ta_hungarian_optimal_cost(const TAHungarianState* state,
                                  const TAAssignmentMatrix* mat) {
    if (!state || !mat) return 0.0;
    double cost = 0.0;
    int n = mat->rows;
    for (int i = 0; i < n; i++) {
        int j = state->row_match[i];
        if (j >= 0 && j < mat->cols)
            cost += ta_matrix_get(mat, i, j);
    }
    return cost;
}

bool ta_hungarian_verify(const TAHungarianState* state,
                          const TAAssignmentMatrix* mat,
                          const int* assignment, int n) {
    if (!state || !mat || !assignment || n <= 0) return false;
    /* Check each row assigned exactly once */
    bool* row_used = (bool*)calloc(n, sizeof(bool));
    bool* col_used = (bool*)calloc(mat->cols, sizeof(bool));
    for (int i = 0; i < n; i++) {
        int j = assignment[i];
        if (j < 0 || j >= mat->cols) { free(row_used); free(col_used); return false; }
        if (row_used[i] || col_used[j]) { free(row_used); free(col_used); return false; }
        row_used[i] = true;
        col_used[j] = true;
    }
    /* Check complementary slackness: x_ij = 1 => c_ij = u_i + v_j */
    for (int i = 0; i < n; i++) {
        int j = assignment[i];
        double lhs = ta_matrix_get(mat, i, j);
        double rhs = state->u[i] + state->v[j];
        if (fabs(lhs - rhs) > 1e-6) { free(row_used); free(col_used); return false; }
    }
    free(row_used);
    free(col_used);
    return true;
}

/* ============================================================================
 * Greedy Assignment
 * ============================================================================ */

int ta_greedy_assign(const TAAssignmentMatrix* mat, int** assignment_out) {
    if (!mat || !assignment_out) return 0;
    int n = mat->rows;
    int m = mat->cols;
    int* assign = (int*)malloc(n * sizeof(int));
    for (int i = 0; i < n; i++) assign[i] = -1;
    bool* agent_taken = (bool*)calloc(m, sizeof(bool));
    int count = 0;

    for (int t = 0; t < n; t++) {
        double best_val = mat->is_cost ? DBL_MAX : -DBL_MAX;
        int best_a = -1;
        for (int a = 0; a < m; a++) {
            if (agent_taken[a]) continue;
            double v = ta_matrix_get(mat, t, a);
            if ((mat->is_cost && v < best_val) || (!mat->is_cost && v > best_val)) {
                best_val = v;
                best_a = a;
            }
        }
        if (best_a >= 0) {
            assign[t] = best_a;
            agent_taken[best_a] = true;
            count++;
        }
    }
    free(agent_taken);
    *assignment_out = assign;
    return count;
}

double ta_greedy_total_cost(const TAAssignmentMatrix* mat,
                             const int* assignment, int n) {
    if (!mat || !assignment) return 0.0;
    double total = 0.0;
    for (int i = 0; i < n; i++) {
        if (assignment[i] >= 0)
            total += ta_matrix_get(mat, i, assignment[i]);
    }
    return total;
}

void ta_greedy_threshold_assign(TATask** tasks, int n_tasks,
                                 TAAgent** agents, int n_agents,
                                 double threshold, int** assignment_out,
                                 int* n_assigned_out) {
    if (!tasks || !agents || !assignment_out || !n_assigned_out) return;
    /* Response threshold model: agent accepts task if utility > threshold */
    int* assign = (int*)malloc(n_tasks * sizeof(int));
    for (int t = 0; t < n_tasks; t++) assign[t] = -1;
    int count = 0;

    for (int t = 0; t < n_tasks; t++) {
        if (tasks[t]->status != TA_STATUS_PENDING) continue;
        for (int a = 0; a < n_agents; a++) {
            if (!ta_agent_can_accept(agents[a], tasks[t])) continue;
            double util = ta_task_utility(agents[a], tasks[t], 0.0);
            if (util > threshold) {
                assign[t] = a;
                ta_agent_assign_task(agents[a], tasks[t]->id, util);
                ta_task_update_status(tasks[t], TA_STATUS_ASSIGNED);
                count++;
                break;
            }
        }
    }
    *assignment_out = assign;
    *n_assigned_out = count;
}

/* ============================================================================
 * Stable Matching (Gale-Shapley Algorithm)
 *
 * Deferred acceptance algorithm for stable marriage problem.
 * Reference: Gale & Shapley ("College Admissions and the Stability
 *   of Marriage", American Mathematical Monthly, 1962)
 * Proof: Always terminates with a stable matching in O(n²).
 * ============================================================================ */

TAStableMatchState* ta_stable_match_create(int n_a, int n_b) {
    TAStableMatchState* state = (TAStableMatchState*)calloc(1, sizeof(TAStableMatchState));
    if (!state) return NULL;
    state->n_a = n_a;
    state->n_b = n_b;
    state->match_a = (int*)malloc(n_a * sizeof(int));
    state->match_b = (int*)malloc(n_b * sizeof(int));
    state->next_proposal = (int*)calloc(n_a, sizeof(int));
    state->prefs_a = NULL;
    state->prefs_b = NULL;
    if (!state->match_a || !state->match_b || !state->next_proposal) {
        ta_stable_match_free(state);
        return NULL;
    }
    for (int i = 0; i < n_a; i++) state->match_a[i] = -1;
    for (int j = 0; j < n_b; j++) state->match_b[j] = -1;
    return state;
}

void ta_stable_match_free(TAStableMatchState* state) {
    if (!state) return;
    free(state->match_a);
    free(state->match_b);
    free(state->next_proposal);
    if (state->prefs_a) {
        for (int i = 0; i < state->n_a; i++) free(state->prefs_a[i]);
        free(state->prefs_a);
    }
    if (state->prefs_b) {
        for (int i = 0; i < state->n_b; i++) free(state->prefs_b[i]);
        free(state->prefs_b);
    }
    free(state);
}

void ta_stable_match_set_prefs(TAStableMatchState* state,
                                int** prefs_a, int** prefs_b) {
    if (!state) return;
    /* Deep-copy preferences */
    if (prefs_a) {
        state->prefs_a = (int**)malloc(state->n_a * sizeof(int*));
        for (int i = 0; i < state->n_a; i++) {
            state->prefs_a[i] = (int*)malloc(state->n_b * sizeof(int));
            memcpy(state->prefs_a[i], prefs_a[i], state->n_b * sizeof(int));
        }
    }
    if (prefs_b) {
        state->prefs_b = (int**)malloc(state->n_b * sizeof(int*));
        for (int j = 0; j < state->n_b; j++) {
            state->prefs_b[j] = (int*)malloc(state->n_a * sizeof(int));
            memcpy(state->prefs_b[j], prefs_b[j], state->n_a * sizeof(int));
        }
    }
}

void ta_stable_match_solve(TAStableMatchState* s) {
    if (!s || !s->prefs_a || !s->prefs_b) return;

    /* Build inverse ranking: rank_b[j][a] = position of a in j's preference */
    int** rank_b = (int**)malloc(s->n_b * sizeof(int*));
    for (int j = 0; j < s->n_b; j++) {
        rank_b[j] = (int*)malloc(s->n_a * sizeof(int));
        for (int pos = 0; pos < s->n_a; pos++)
            rank_b[j][s->prefs_b[j][pos]] = pos;
    }

    /* Queue of free proposers (simple scan loop) */
    bool progress = true;
    while (progress) {
        progress = false;
        for (int a = 0; a < s->n_a; a++) {
            if (s->match_a[a] >= 0) continue;
            if (s->next_proposal[a] >= s->n_b) continue; /* Exhausted preferences */
            int b = s->prefs_a[a][s->next_proposal[a]];
            s->next_proposal[a]++;

            if (s->match_b[b] < 0) {
                /* Receiver is free, accept proposal */
                s->match_a[a] = b;
                s->match_b[b] = a;
                progress = true;
            } else {
                int current_a = s->match_b[b];
                /* Receiver prefers new proposer a over current match? */
                if (rank_b[b][a] < rank_b[b][current_a]) {
                    s->match_a[current_a] = -1; /* Dump current */
                    s->match_a[a] = b;
                    s->match_b[b] = a;
                    progress = true;
                }
            }
        }
    }

    for (int j = 0; j < s->n_b; j++) free(rank_b[j]);
    free(rank_b);
}

bool ta_stable_match_verify(const TAStableMatchState* state) {
    if (!state || !state->prefs_a || !state->prefs_b) return false;
    int** rank_b = (int**)malloc(state->n_b * sizeof(int*));
    for (int j = 0; j < state->n_b; j++) {
        rank_b[j] = (int*)malloc(state->n_a * sizeof(int));
        for (int pos = 0; pos < state->n_a; pos++)
            rank_b[j][state->prefs_b[j][pos]] = pos;
    }
    bool stable = true;
    for (int a = 0; a < state->n_a; a++) {
        int b_matched = state->match_a[a];
        if (b_matched < 0) continue;
        /* Check if a prefers any b over b_matched and b also prefers a */
        for (int pos = 0; pos < state->n_b; pos++) {
            int b = state->prefs_a[a][pos];
            if (b == b_matched) break; /* All better options exhausted */
            int a_prime = state->match_b[b];
            if (a_prime < 0) { stable = false; break; }
            if (rank_b[b][a] < rank_b[b][a_prime]) { stable = false; break; }
        }
        if (!stable) break;
    }
    for (int j = 0; j < state->n_b; j++) free(rank_b[j]);
    free(rank_b);
    return stable;
}

void ta_stable_match_print_matches(const TAStableMatchState* state) {
    if (!state) return;
    printf("=== Stable Matching ===\n");
    for (int a = 0; a < state->n_a; a++) {
        printf("  A%-2d -> B%-2d\n", a, state->match_a[a]);
    }
}

void ta_stable_match_build_prefs_from_utility(
        TAStableMatchState* state,
        const TAAssignmentMatrix* util_a,
        const TAAssignmentMatrix* util_b) {
    if (!state || !util_a || !util_b) return;
    int n_a = state->n_a;
    int n_b = state->n_b;
    /* Build preference arrays sorted by utility descending */
    int** prefs_a = (int**)malloc(n_a * sizeof(int*));
    int** prefs_b = (int**)malloc(n_b * sizeof(int*));
    for (int i = 0; i < n_a; i++) {
        prefs_a[i] = (int*)malloc(n_b * sizeof(int));
        for (int j = 0; j < n_b; j++) prefs_a[i][j] = j;
        /* Simple bubble sort by utility descending for proposer A */
        for (int j = 0; j < n_b - 1; j++) {
            for (int k = j + 1; k < n_b; k++) {
                double uj = ta_matrix_get(util_a, i, prefs_a[i][j]);
                double uk = ta_matrix_get(util_a, i, prefs_a[i][k]);
                if (uk > uj) {
                    int tmp = prefs_a[i][j];
                    prefs_a[i][j] = prefs_a[i][k];
                    prefs_a[i][k] = tmp;
                }
            }
        }
    }
    for (int j = 0; j < n_b; j++) {
        prefs_b[j] = (int*)malloc(n_a * sizeof(int));
        for (int i = 0; i < n_a; i++) prefs_b[j][i] = i;
        for (int i = 0; i < n_a - 1; i++) {
            for (int k = i + 1; k < n_a; k++) {
                double ui = ta_matrix_get(util_b, prefs_b[j][i], j);
                double uk = ta_matrix_get(util_b, prefs_b[j][k], j);
                if (uk > ui) {
                    int tmp = prefs_b[j][i];
                    prefs_b[j][i] = prefs_b[j][k];
                    prefs_b[j][k] = tmp;
                }
            }
        }
    }
    ta_stable_match_set_prefs(state, prefs_a, prefs_b);
    for (int i = 0; i < n_a; i++) free(prefs_a[i]);
    for (int j = 0; j < n_b; j++) free(prefs_b[j]);
    free(prefs_a);
    free(prefs_b);
}
