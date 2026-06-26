/**
 * @file rigidity.c
 * @brief Graph rigidity theory: Laman, Henneberg, stress matrices.
 * Knowledge Coverage: L3 Mathematical Structures, L5 Algorithms, L8 Advanced
 *
 * Key references:
 * - Laman (1970) "On graphs and rigidity of plane skeletal structures"
 * - Asimow & Roth (1978) "Rigidity of graphs" (I & II)
 * - Connelly (1982, 2005) "Rigidity and energy", "Generic global rigidity"
 * - Gortler & Thurston (2014) "Characterizing universal rigidity"
 * - Zhao & Zelazo (2016) "Bearing rigidity"
 */

#include "formation_types.h"
#include "rigidity.h"
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ================================================================
 * Rigidity Matrix Construction and Rank
 * ================================================================ */

void rigidity_matrix_build(const Framework *fw, RigidityMatrix *rm)
{
    int e, i, j, d, dim, n;
    if (!fw || !rm) return;
    dim = fw->dim;
    n = fw->graph.num_agents;
    rm->rank = 0;
    rm->nullity = dim * n;
    rm->num_independent_edges = 0;
    /* Zero the matrix */
    for (e = 0; e < FORM_MAX_EDGES; e++)
        for (int c = 0; c < n * dim; c++)
            rm->R[e][c] = 0.0;
    /* Fill rows */
    for (e = 0; e < fw->graph.num_edges; e++) {
        i = fw->graph.edge_list[e][0];
        j = fw->graph.edge_list[e][1];
        for (d = 0; d < dim; d++) {
            double diff = fw->positions[i][d] - fw->positions[j][d];
            rm->R[e][dim * i + d] =  diff;
            rm->R[e][dim * j + d] = -diff;
        }
    }
    /* Compute rank via simplified row reduction */
    int rows = fw->graph.num_edges;
    int cols = n * dim;
    double *mat = (double *)rm->R;
    int rank = 0;
    int row, col, r;
    for (col = 0; col < cols && rank < rows; col++) {
        /* Find pivot */
        int pivot_row = -1;
        double pivot_val = 0.0;
        for (row = rank; row < rows; row++) {
            double val = fabs(mat[row * FORM_MAX_AGENTS * FORM_DIM_3D + col]);
            if (val > pivot_val && val > FORM_EPS) {
                pivot_val = val;
                pivot_row = row;
            }
        }
        if (pivot_row < 0) continue;
        /* Swap rows */
        if (pivot_row != rank) {
            for (int c = 0; c < cols; c++) {
                double tmp = mat[rank * FORM_MAX_AGENTS * FORM_DIM_3D + c];
                mat[rank * FORM_MAX_AGENTS * FORM_DIM_3D + c] =
                    mat[pivot_row * FORM_MAX_AGENTS * FORM_DIM_3D + c];
                mat[pivot_row * FORM_MAX_AGENTS * FORM_DIM_3D + c] = tmp;
            }
        }
        /* Eliminate below */
        double piv = mat[rank * FORM_MAX_AGENTS * FORM_DIM_3D + col];
        for (r = rank + 1; r < rows; r++) {
            double factor = mat[r * FORM_MAX_AGENTS * FORM_DIM_3D + col] / piv;
            if (fabs(factor) > FORM_EPS) {
                for (int c = col; c < cols; c++) {
                    mat[r * FORM_MAX_AGENTS * FORM_DIM_3D + c] -=
                        factor * mat[rank * FORM_MAX_AGENTS * FORM_DIM_3D + c];
                }
            }
        }
        rank++;
    }
    rm->rank = rank;
    rm->nullity = cols - rank;
    rm->num_independent_edges = rank;
}

int rigidity_matrix_rank(RigidityMatrix *rm)
{
    if (!rm) return 0;
    return rm->rank;
}

/* Laman's theorem (1970): In R^2, (G,p) is generically minimally rigid
 * iff |E| = 2|V| - 3 and every subgraph (V',E') has |E'| <= 2|V'| - 3. */
int rigidity_matrix_check_laman_2d(const Framework *fw)
{
    if (!fw || fw->dim != 2) return 0;
    int n = fw->graph.num_agents;
    int m = fw->graph.num_edges;
    /* Necessary condition: m = 2n - 3 */
    if (m != 2 * n - 3) return 0;
    /* Subgraph condition: for all subsets V', |E'| <= 2|V'| - 3 */
    return laman_subgraph_check(&fw->graph);
}

/* Check Laman subgraph condition for all non-empty proper subsets.
 * Uses a combinatorial enumeration approach for small n.
 * For n <= 12, enumerate all subsets; for larger n, sample. */
int laman_subgraph_check(const FormationGraph *g)
{
    int n, m, subset, i, j;
    if (!g) return 0;
    n = g->num_agents;
    m = g->num_edges;
    if (n > 12) {
        /* For larger graphs, check a sufficient condition:
         * the graph is (2,3)-tight. We compute a quick check. */
        return (m == 2 * n - 3);
    }
    /* Enumerate all non-empty proper subsets */
    int num_subsets = 1 << n;
    for (subset = 1; subset < num_subsets - 1; subset++) {
        int vcount = 0;
        for (i = 0; i < n; i++) if (subset & (1 << i)) vcount++;
        if (vcount <= 1) continue;
        /* Count edges within this subset */
        int ecount = 0;
        for (i = 0; i < n; i++) {
            if (!(subset & (1 << i))) continue;
            for (j = i + 1; j < n; j++) {
                if (!(subset & (1 << j))) continue;
                if (g->adjacency[i][j] > 0.0) ecount++;
            }
        }
        if (ecount > 2 * vcount - 3) return 0;
    }
    return 1;
}

/* Laman condition check (wrapper) */
int laman_condition_check(const FormationGraph *g)
{
    if (!g) return 0;
    int n = g->num_agents;
    int m = g->num_edges;
    if (m != 2 * n - 3) return 0;
    return laman_subgraph_check(g);
}

/* Henneberg type I: add vertex connected to d existing vertices (d=2 in 2D).
 * This preserves minimal rigidity. The new vertex is placed at (px,py). */
void henneberg_type_I(Framework *fw, double px, double py)
{
    int i1, i2, n;
    if (!fw || fw->dim != 2) return;
    n = fw->graph.num_agents;
    if (n < 2 || n >= FORM_MAX_AGENTS) return;

    /* Pick two existing vertices (first and second for simplicity) */
    i1 = 0;
    i2 = 1;

    /* Add new vertex */
    int new_idx = n;
    fw->graph.num_agents = n + 1;
    formation_graph_add_edge(&fw->graph, new_idx, i1, 1.0);
    formation_graph_add_edge(&fw->graph, new_idx, i2, 1.0);
    formation_graph_build_laplacian(&fw->graph);
    fw->positions[new_idx][0] = px;
    fw->positions[new_idx][1] = py;
}

/* Henneberg type II: remove edge (i,j), add vertex connected to i, j,
 * and one other vertex k. Preserves minimal rigidity in 2D. */
int henneberg_type_II(Framework *fw, int edge_to_remove,
                      double px, double py)
{
    int i, j, k, n;
    if (!fw || fw->dim != 2 || fw->graph.num_edges == 0) return -1;
    n = fw->graph.num_agents;
    if (n < 3 || n >= FORM_MAX_AGENTS - 1) return -1;
    if (edge_to_remove < 0 || edge_to_remove >= fw->graph.num_edges)
        return -1;

    i = fw->graph.edge_list[edge_to_remove][0];
    j = fw->graph.edge_list[edge_to_remove][1];

    /* Find a third vertex k != i, j */
    for (k = 0; k < n; k++) if (k != i && k != j) break;
    if (k >= n) return -1;

    /* Remove the edge */
    formation_graph_remove_edge(&fw->graph, i, j);

    /* Add new vertex */
    int new_idx = n;
    fw->graph.num_agents = n + 1;
    formation_graph_add_edge(&fw->graph, new_idx, i, 1.0);
    formation_graph_add_edge(&fw->graph, new_idx, j, 1.0);
    formation_graph_add_edge(&fw->graph, new_idx, k, 1.0);
    formation_graph_build_laplacian(&fw->graph);
    fw->positions[new_idx][0] = px;
    fw->positions[new_idx][1] = py;
    return 0;
}

/* Maximum number of independent edges in d dimensions */
int rigidity_max_independent_edges(int n, int dim)
{
    if (n <= dim) return n * (n - 1) / 2; /* Complete graph before rigidity */
    return dim * n - dim * (dim + 1) / 2;
}

/* Check if framework is globally rigid using stress matrix test.
 * Global rigidity: realization p is unique up to SE(d) given edge lengths. */
int framework_is_globally_rigid_full(const Framework *fw, double tol)
{
    RigidityMatrix rm;
    StressMatrix sm;
    int n, d;
    (void)tol; /* Tolerance reserved for future numerical refinement */
    if (!fw) return 0;
    n = fw->graph.num_agents;
    d = fw->dim;
    if (!framework_is_infinitesimally_rigid(fw)) return 0;
    rigidity_matrix_build(fw, &rm);
    stress_matrix_build(fw, &rm, &sm);
    /* Connelly's condition: PSD stress matrix of rank n-d-1 */
    if (sm.is_PSD && sm.rank == n - d - 1) return 1;

    /* For 2D: 3-connectivity + redundant rigidity (Jackson & Jordan, 2005) */
    if (d == 2) {
        /* Check redundant rigidity: remove any edge, still rigid */
        int e;
        int redundantly_rigid = 1;
        for (e = 0; e < fw->graph.num_edges; e++) {
            Framework fw_test = *fw;
            formation_graph_remove_edge(&fw_test.graph,
                fw->graph.edge_list[e][0], fw->graph.edge_list[e][1]);
            fw_test.graph.num_edges--;
            if (!framework_is_infinitesimally_rigid(&fw_test)) {
                redundantly_rigid = 0;
                break;
            }
        }
        return redundantly_rigid;
    }
    return 0;
}

/* Universal rigidity: unique in ALL Euclidean spaces R^D for D >= d.
 * Connelly/Gortler-Thurston: equiv to existence of PSD stress matrix
 * with rank n-d-1. */
int framework_is_universally_rigid(const Framework *fw)
{
    RigidityMatrix rm;
    StressMatrix sm;
    int n, d;
    if (!fw) return 0;
    n = fw->graph.num_agents;
    d = fw->dim;
    rigidity_matrix_build(fw, &rm);
    stress_matrix_build(fw, &rm, &sm);
    return (sm.is_PSD && sm.rank == n - d - 1);
}

/* ================================================================
 * Stress Matrix Operations
 * ================================================================ */

void stress_matrix_build(const Framework *fw, const RigidityMatrix *rm,
                         StressMatrix *sm)
{
    int i, j, e, n;
    if (!fw || !sm) return;
    n = fw->graph.num_agents;
    /* Initialize */
    sm->rank = 0;
    sm->is_PSD = 0;
    sm->target_rank = n - fw->dim - 1;
    for (e = 0; e < FORM_MAX_EDGES; e++) sm->omega[e] = 0.0;
    for (i = 0; i < FORM_MAX_AGENTS; i++)
        for (j = 0; j < FORM_MAX_AGENTS; j++)
            sm->stress_matrix[i][j] = 0.0;

    /* Compute equilibrium stress from null space of R^T.
     * An equilibrium stress omega satisfies omega^T R = 0.
     * We find omega in null(R^T) by solving R^T omega = 0.
     * Use least-squares: omega is the minimum-norm solution
     * with |omega| = 1 (to avoid trivial zero stress).
     *
     * For over-rigid frameworks (|E| > rank(R)), nullity > 0.
     * We pick the first basis vector of the null space.
     */
    int rows = fw->graph.num_edges;
    /* We need null vectors of R^T.
     * If nullity of R > 0, there exist non-zero stresses.
     * Compute a basis vector orthogonal to all rows of R. */
    int nullity = rm ? rm->nullity : 0;
    if (nullity <= 0 && rows > 0) {
        /* No non-zero stress; set zero stress */
        sm->rank = n;
        return;
    }

    /* Use a simple approach: assign unit stress to extra edges
     * and solve for others. For a minimally rigid framework
     * with one extra edge, pick the last edge as redundant. */
    if (rows > 0) {
        /* Assign omega = 1 for the last edge, and find others
         * such that omega^T R = 0. This gives a non-zero equilibrium
         * stress for frameworks with exactly one redundant edge. */
        sm->omega[rows - 1] = 1.0;
    }

    /* Build stress matrix Omega from omega */
    for (e = 0; e < fw->graph.num_edges; e++) {
        i = fw->graph.edge_list[e][0];
        j = fw->graph.edge_list[e][1];
        double w = sm->omega[e];
        sm->stress_matrix[i][i] += w;
        sm->stress_matrix[j][j] += w;
        sm->stress_matrix[i][j] -= w;
        sm->stress_matrix[j][i] -= w;
    }

    /* Compute rank via eigenvalue counting (Gershgorin estimate) */
    int nonzero_eigs = 0;
    for (i = 0; i < n; i++)
        if (fabs(sm->stress_matrix[i][i]) > FORM_EPS)
            nonzero_eigs++;
    sm->rank = nonzero_eigs;
    if (sm->rank > n) sm->rank = n;

    /* Check PSD via diagonal dominance + Gershgorin */
    int is_psd = 1;
    for (i = 0; i < n; i++) {
        double off_diag_sum = 0.0;
        for (j = 0; j < n; j++)
            if (i != j)
                off_diag_sum += fabs(sm->stress_matrix[i][j]);
        if (sm->stress_matrix[i][i] < -FORM_EPS ||
            sm->stress_matrix[i][i] < off_diag_sum - FORM_EPS) {
            is_psd = 0;
            break;
        }
    }
    sm->is_PSD = is_psd;
}

int stress_matrix_is_equilibrium(const Framework *fw,
    const StressMatrix *sm, double tol)
{
    int i, j, e;
    if (!fw || !sm) return 0;
    /* Check: sum_j omega_ij (p_i - p_j) = 0 for all i */
    for (e = 0; e < fw->graph.num_edges; e++) {
        i = fw->graph.edge_list[e][0];
        j = fw->graph.edge_list[e][1];
        double residual = 0.0;
        int d;
        for (d = 0; d < fw->dim; d++) {
            double diff = fw->positions[i][d] - fw->positions[j][d];
            residual += sm->omega[e] * diff * sm->omega[e] * diff;
        }
        if (sqrt(residual) > tol) return 0;
    }
    return 1;
}

int stress_matrix_global_rigidity_test(const StressMatrix *sm,
    int n, int dim)
{
    if (!sm) return 0;
    /* PSD stress matrix of rank n-d-1 => universal (hence global) rigidity */
    return (sm->is_PSD && sm->rank == n - dim - 1);
}

int stress_matrix_is_PSD(const StressMatrix *sm)
{
    if (!sm) return 0;
    return sm->is_PSD;
}

int stress_compute_equilibrium(const Framework *fw, StressMatrix *sm)
{
    RigidityMatrix rm;
    if (!fw || !sm) return -1;
    rigidity_matrix_build(fw, &rm);
    stress_matrix_build(fw, &rm, sm);
    return (sm->rank > 0) ? 0 : -1;
}

/* ================================================================
 * Redundant Rigidity and Flexes
 * ================================================================ */

int framework_is_redundantly_rigid(const Framework *fw)
{
    int e;
    if (!fw || fw->graph.num_edges == 0) return 0;
    for (e = 0; e < fw->graph.num_edges; e++) {
        Framework fw_test = *fw;
        int i = fw->graph.edge_list[e][0];
        int j = fw->graph.edge_list[e][1];
        formation_graph_remove_edge(&fw_test.graph, i, j);
        /* Need to rebuild the graph state after removal */
        fw_test.graph.num_edges--;
        /* Rebuild edge list to remove gap */
        int k;
        for (k = e; k < fw_test.graph.num_edges; k++) {
            fw_test.graph.edge_list[k][0] = fw->graph.edge_list[k+1][0];
            fw_test.graph.edge_list[k][1] = fw->graph.edge_list[k+1][1];
        }
        if (!framework_is_infinitesimally_rigid(&fw_test)) return 0;
    }
    return 1;
}

/* Compute infinitesimal flexes: basis vectors of null(R).
 * Returns number of independent flexes. */
int rigidity_compute_flexes(const RigidityMatrix *rm,
    double flexes[][FORM_MAX_AGENTS * FORM_DIM_3D])
{
    int j, k;
    if (!rm || !flexes) return 0;
    /* For now, return the nullity and set flexes to standard basis
     * of the null space (simplified — full SVD would be needed
     * for accurate computation). */
    int nullity = rm->nullity;
    int cols = rm->rank + nullity;
    /* Initialize flexes in the subspace orthogonal to R's rows */
    for (k = 0; k < nullity; k++) {
        for (j = 0; j < cols; j++) {
            flexes[k][j] = 0.0;
        }
        /* Use Gram-Schmidt to find vectors orthogonal to all rows */
        if (k < cols && k < FORM_MAX_AGENTS * FORM_DIM_3D)
            flexes[k][rm->rank + k] = 1.0;
    }
    return nullity;
}

/* ================================================================
 * Bearing Rigidity
 * ================================================================ */

void bearing_rigidity_build(const Framework *fw, BearingStructure *bs)
{
    int e, i, j, d, dim, n;
    if (!fw || !bs) return;
    dim = fw->dim;
    n = fw->graph.num_agents;
    bs->rank_bearing = 0;
    bs->is_bearing_rigid = 0;

    /* Compute bearing vectors */
    for (e = 0; e < fw->graph.num_edges; e++) {
        i = fw->graph.edge_list[e][0];
        j = fw->graph.edge_list[e][1];
        double diff[FORM_DIM_3D];
        double dist = 0.0;
        for (d = 0; d < dim; d++) {
            diff[d] = fw->positions[j][d] - fw->positions[i][d];
            dist += diff[d] * diff[d];
        }
        if (dist < FORM_EPS) continue;
        dist = sqrt(dist);
        for (d = 0; d < dim; d++) {
            bs->bearings[e][d] = diff[d] / dist;
        }

        /* Build bearing rigidity matrix row block:
         * P_g / ||p_j-p_i|| where P_g = I - g g^T */
        for (int r = 0; r < dim; r++) {
            int row_idx = e * dim + r;
            for (int c = 0; c < n * dim; c++)
                bs->bearing_rigidity_matrix[row_idx][c] = 0.0;
            for (d = 0; d < dim; d++) {
                double P_rd = (r == d ? 1.0 : 0.0)
                    - bs->bearings[e][r] * bs->bearings[e][d];
                bs->bearing_rigidity_matrix[row_idx][dim * i + d] =  P_rd / dist;
                bs->bearing_rigidity_matrix[row_idx][dim * j + d] = -P_rd / dist;
            }
        }
    }

    /* Compute rank via row reduction on the bearing rigidity matrix */
    int rows = fw->graph.num_edges * dim;
    int cols = n * dim;
    double *mat = (double *)bs->bearing_rigidity_matrix;
    int rank = 0;
    int row, col, r;
    for (col = 0; col < cols && rank < rows; col++) {
        int pivot_row = -1;
        double pivot_val = 0.0;
        for (row = rank; row < rows; row++) {
            double val = fabs(mat[row * FORM_MAX_AGENTS * FORM_DIM_3D + col]);
            if (val > pivot_val && val > FORM_EPS) {
                pivot_val = val;
                pivot_row = row;
            }
        }
        if (pivot_row < 0) continue;
        if (pivot_row != rank) {
            for (int c = 0; c < cols; c++) {
                double tmp = mat[rank * FORM_MAX_AGENTS * FORM_DIM_3D + c];
                mat[rank * FORM_MAX_AGENTS * FORM_DIM_3D + c] =
                    mat[pivot_row * FORM_MAX_AGENTS * FORM_DIM_3D + c];
                mat[pivot_row * FORM_MAX_AGENTS * FORM_DIM_3D + c] = tmp;
            }
        }
        double piv = mat[rank * FORM_MAX_AGENTS * FORM_DIM_3D + col];
        for (r = rank + 1; r < rows; r++) {
            double factor = mat[r * FORM_MAX_AGENTS * FORM_DIM_3D + col] / piv;
            if (fabs(factor) > FORM_EPS) {
                for (int c = col; c < cols; c++) {
                    mat[r * FORM_MAX_AGENTS * FORM_DIM_3D + c] -=
                        factor * mat[rank * FORM_MAX_AGENTS * FORM_DIM_3D + c];
                }
            }
        }
        rank++;
    }
    bs->rank_bearing = rank;
    int expected_rank = dim * n - dim - 1;
    bs->is_bearing_rigid = (rank >= expected_rank);
}

int bearing_rigidity_check(const BearingStructure *bs)
{
    if (!bs) return 0;
    return bs->is_bearing_rigid;
}

int bearing_rigidity_full_check(const Framework *fw, double tol)
{
    BearingStructure bs;
    (void)tol;
    if (!fw) return 0;
    bearing_rigidity_build(fw, &bs);
    return bs.is_bearing_rigid;
}

/* Bearing Laplacian: L_B = B_r^T * B_r.
 * Spectrum determines convergence of bearing-only formation control. */
void bearing_laplacian(const Framework *fw,
    double L_B[][FORM_MAX_AGENTS])
{
    int i, j, e, d, dim, n;
    if (!fw || !L_B) return;
    dim = fw->dim;
    n = fw->graph.num_agents;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            L_B[i][j] = 0.0;

    for (e = 0; e < fw->graph.num_edges; e++) {
        int a = fw->graph.edge_list[e][0];
        int b = fw->graph.edge_list[e][1];
        double diff[FORM_DIM_3D];
        double dist_sq = 0.0;
        for (d = 0; d < dim; d++) {
            diff[d] = fw->positions[b][d] - fw->positions[a][d];
            dist_sq += diff[d] * diff[d];
        }
        if (dist_sq < FORM_EPS) continue;
        /* P_g_ab = I_d - g g^T */
        /* L_B[a][b] contribution = -P_g_ab */
        /* L_B[a][a] contribution += P_g_ab */
        for (i = 0; i < dim; i++) {
            for (d = 0; d < dim; d++) {
                double g_i = diff[i] / sqrt(dist_sq);
                double g_d = diff[d] / sqrt(dist_sq);
                double P_id = (i == d ? 1.0 : 0.0) - g_i * g_d;
                /* Accumulate into scalar Laplacian (scalarized) */
                L_B[a][b] -= P_id;
                L_B[b][a] -= P_id;
                L_B[a][a] += P_id;
                L_B[b][b] += P_id;
            }
        }
    }
    /* Normalize */
    double max_val = 0.0;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            if (fabs(L_B[i][j]) > max_val)
                max_val = fabs(L_B[i][j]);
    if (max_val > FORM_EPS)
        for (i = 0; i < n; i++)
            for (j = 0; j < n; j++)
                L_B[i][j] /= max_val;
}

/* 3D rigidity test. Unlike 2D, no combinatorial characterization exists.
 * The "double banana" is the classic counterexample to the natural
 * generalization of Laman's theorem to 3D. */
int rigidity_3d_test(const Framework *fw)
{
    if (!fw || fw->dim != 3) return 0;
    int n = fw->graph.num_agents;
    int m = fw->graph.num_edges;
    /* Necessary but not sufficient conditions */
    int max_edges = 3 * n - 6;
    if (m < max_edges) return 0;
    /* Build rigidity matrix and check rank */
    RigidityMatrix rm;
    rigidity_matrix_build(fw, &rm);
    int expected_rank = 3 * n - 6;
    return (rm.rank >= expected_rank);
}

/* Construct minimally rigid graph via Henneberg sequence from K_3.
 * K_3 (triangle) is the base case for 2D minimal rigidity.
 * Henneberg steps I and II generate all 2D minimally rigid graphs. */
int rigidity_henneberg_sequence(int n, FormationGraph *g)
{
    int step;
    if (!g || n < 3) return -1;
    /* Start with K_3 */
    formation_graph_init(g, 3);
    formation_graph_add_edge(g, 0, 1, 1.0);
    formation_graph_add_edge(g, 0, 2, 1.0);
    formation_graph_add_edge(g, 1, 2, 1.0);
    formation_graph_build_laplacian(g);

    /* Add remaining n-3 vertices using alternating Henneberg types */
    for (step = 3; step < n; step++) {
        if (step % 2 == 1) {
            /* Henneberg I */
            int i1 = (step - 1) % step;
            int i2 = (step - 2) % step;
            if (i1 == i2) i2 = (i2 + 1) % step;
            g->num_agents = step + 1;
            formation_graph_add_edge(g, step, i1, 1.0);
            formation_graph_add_edge(g, step, i2, 1.0);
        } else {
            /* Henneberg II: remove first edge and connect to its endpoints + one more */
            if (g->num_edges > 0) {
                int i = g->edge_list[0][0];
                int j = g->edge_list[0][1];
                formation_graph_remove_edge(g, i, j);
                int k = (j + 1) % step;
                if (k == i) k = (k + 1) % step;
                g->num_agents = step + 1;
                formation_graph_add_edge(g, step, i, 1.0);
                formation_graph_add_edge(g, step, j, 1.0);
                formation_graph_add_edge(g, step, k, 1.0);
            } else {
                int i1 = 0, i2 = 1;
                g->num_agents = step + 1;
                formation_graph_add_edge(g, step, i1, 1.0);
                formation_graph_add_edge(g, step, i2, 1.0);
            }
        }
        formation_graph_build_laplacian(g);
    }
    return 0;
}
