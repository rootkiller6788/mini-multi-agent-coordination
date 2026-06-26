/**
 * @file formation_types.c
 * @brief Implementations of core types: Agent, Graph, Framework, VirtualStructure.
 * Knowledge Coverage: L1 Definitions, L3 Mathematical Structures
 */

#include "formation_types.h"
#include <string.h>
#include <stdio.h>
#include <stdlib.h>

/* ================================================================
 * Agent State Operations (L1)
 * ================================================================ */

void agent_state_init(AgentState *a, int id, int dim,
                      double px, double py, double pz, int is_leader)
{
    int d;
    if (!a) return;
    a->id = id;
    a->dim = dim;
    a->position[0] = px;
    a->position[1] = py;
    a->position[2] = (dim == FORM_DIM_3D) ? pz : 0.0;
    for (d = 0; d < FORM_DIM_3D; d++) {
        a->velocity[d] = 0.0;
        a->control_input[d] = 0.0;
    }
    a->orientation[0] = 1.0;
    a->orientation[1] = 0.0;
    a->orientation[2] = 0.0;
    a->orientation[3] = 0.0;
    a->angular_velocity[0] = 0.0;
    a->angular_velocity[1] = 0.0;
    a->angular_velocity[2] = 0.0;
    a->is_leader = is_leader;
    a->neighbor_count = 0;
}

void agent_state_copy(const AgentState *src, AgentState *dst)
{
    int d;
    if (!src || !dst) return;
    dst->id = src->id;
    dst->dim = src->dim;
    for (d = 0; d < FORM_DIM_3D; d++) {
        dst->position[d] = src->position[d];
        dst->velocity[d] = src->velocity[d];
        dst->control_input[d] = src->control_input[d];
    }
    dst->orientation[0] = src->orientation[0];
    dst->orientation[1] = src->orientation[1];
    dst->orientation[2] = src->orientation[2];
    dst->orientation[3] = src->orientation[3];
    for (d = 0; d < 3; d++)
        dst->angular_velocity[d] = src->angular_velocity[d];
    dst->is_leader = src->is_leader;
    dst->neighbor_count = src->neighbor_count;
}

void agent_state_integrate_euler(AgentState *a, double dt)
{
    int d;
    if (!a || dt <= 0.0) return;
    for (d = 0; d < a->dim; d++) {
        a->velocity[d] += a->control_input[d] * dt;
        a->position[d] += a->velocity[d] * dt;
    }
}

int agent_state_distance(const AgentState *a, const AgentState *b, double *dist)
{
    int d, dim;
    double sum;
    if (!a || !b || !dist) return -1;
    dim = (a->dim < b->dim) ? a->dim : b->dim;
    sum = 0.0;
    for (d = 0; d < dim; d++) {
        double diff = a->position[d] - b->position[d];
        sum += diff * diff;
    }
    *dist = sqrt(sum);
    return 0;
}

/* ================================================================
 * Formation Graph Operations (L1, L3)
 * ================================================================ */

void formation_graph_init(FormationGraph *g, int n)
{
    int i, j;
    if (!g || n <= 0 || n > FORM_MAX_AGENTS) return;
    g->num_agents = n;
    g->num_edges = 0;
    g->max_agents = FORM_MAX_AGENTS;
    g->is_directed = 0;
    for (i = 0; i < g->max_agents; i++) {
        g->degree[i] = 0.0;
        for (j = 0; j < g->max_agents; j++) {
            g->adjacency[i][j] = 0.0;
            g->laplacian[i][j] = 0.0;
        }
    }
}

int formation_graph_add_edge(FormationGraph *g, int i, int j, double w)
{
    if (!g || i < 0 || i >= g->num_agents || j < 0 || j >= g->num_agents || i == j)
        return -1;
    if (g->num_edges >= FORM_MAX_EDGES) return -2;
    if (g->adjacency[i][j] > 0.0) return 0;
    g->adjacency[i][j] = w;
    g->adjacency[j][i] = w;
    g->edge_list[g->num_edges][0] = i;
    g->edge_list[g->num_edges][1] = j;
    g->num_edges++;
    return 0;
}

int formation_graph_remove_edge(FormationGraph *g, int i, int j)
{
    int e;
    if (!g || i < 0 || i >= g->num_agents || j < 0 || j >= g->num_agents)
        return -1;
    if (g->adjacency[i][j] == 0.0) return -2;
    g->adjacency[i][j] = 0.0;
    g->adjacency[j][i] = 0.0;
    for (e = 0; e < g->num_edges; e++) {
        if ((g->edge_list[e][0] == i && g->edge_list[e][1] == j) ||
            (g->edge_list[e][0] == j && g->edge_list[e][1] == i)) {
            if (e < g->num_edges - 1) {
                g->edge_list[e][0] = g->edge_list[g->num_edges - 1][0];
                g->edge_list[e][1] = g->edge_list[g->num_edges - 1][1];
            }
            g->num_edges--;
            return 0;
        }
    }
    return -3;
}

void formation_graph_build_laplacian(FormationGraph *g)
{
    int i, j;
    if (!g) return;
    for (i = 0; i < g->num_agents; i++) {
        g->degree[i] = 0.0;
        for (j = 0; j < g->num_agents; j++)
            g->laplacian[i][j] = 0.0;
    }
    for (i = 0; i < g->num_agents; i++) {
        for (j = 0; j < g->num_agents; j++)
            g->degree[i] += g->adjacency[i][j];
        g->laplacian[i][i] = g->degree[i];
        for (j = 0; j < g->num_agents; j++)
            if (i != j)
                g->laplacian[i][j] = -g->adjacency[i][j];
    }
}

double formation_graph_algebraic_connectivity(const FormationGraph *g)
{
    /* Compute lambda_2 via power iteration deflation on the Laplacian.
     * The Fiedler value determines consensus convergence rate.
     * Algorithm: Use Rayleigh quotient iteration on (I - L/rho)
     * with orthogonalization against the all-ones vector. */
    double v[FORM_MAX_AGENTS], w[FORM_MAX_AGENTS];
    int i, j, n;
    if (!g || g->num_agents < 2) return 0.0;
    n = g->num_agents;

    for (i = 0; i < n; i++) v[i] = (double)((i * 17 + 31) % 100) / 100.0 - 0.5;
    double mean = 0.0;
    for (i = 0; i < n; i++) mean += v[i];
    mean /= (double)n;
    for (i = 0; i < n; i++) v[i] -= mean;

    double rho = 0.0;
    for (i = 0; i < n; i++)
        if (g->degree[i] > rho) rho = g->degree[i];
    if (rho < FORM_EPS) return 0.0;
    rho *= 2.0;

    int iter;
    for (iter = 0; iter < 200; iter++) {
        for (i = 0; i < n; i++) {
            w[i] = v[i];
            for (j = 0; j < n; j++)
                w[i] -= g->laplacian[i][j] * v[j] / rho;
        }
        mean = 0.0;
        for (i = 0; i < n; i++) mean += w[i];
        mean /= (double)n;
        double norm = 0.0;
        for (i = 0; i < n; i++) {
            w[i] -= mean;
            norm += w[i] * w[i];
        }
        if (norm < FORM_EPS * FORM_EPS) break;
        norm = sqrt(norm);
        for (i = 0; i < n; i++) v[i] = w[i] / norm;
    }

    double xLx = 0.0, xx = 0.0;
    for (i = 0; i < n; i++) {
        double Lx_i = 0.0;
        for (j = 0; j < n; j++)
            Lx_i += g->laplacian[i][j] * v[j];
        xLx += v[i] * Lx_i;
        xx += v[i] * v[i];
    }
    return (xx > FORM_EPS) ? (xLx / xx) : 0.0;
}

int formation_graph_is_connected(const FormationGraph *g)
{
    int visited[FORM_MAX_AGENTS];
    int queue[FORM_MAX_AGENTS];
    int front, back, i, n;
    if (!g || g->num_agents <= 0) return 0;
    n = g->num_agents;
    for (i = 0; i < n; i++) visited[i] = 0;
    front = 0; back = 0;
    queue[back++] = 0;
    visited[0] = 1;
    while (front < back) {
        int u = queue[front++];
        for (i = 0; i < n; i++) {
            if (g->adjacency[u][i] > 0.0 && !visited[i]) {
                visited[i] = 1;
                queue[back++] = i;
            }
        }
    }
    for (i = 0; i < n; i++)
        if (!visited[i]) return 0;
    return 1;
}

void formation_graph_spanning_tree(const FormationGraph *g, FormationGraph *tree)
{
    int visited[FORM_MAX_AGENTS];
    int i, j, n;
    if (!g || !tree || g->num_agents <= 0) return;
    n = g->num_agents;
    formation_graph_init(tree, n);
    for (i = 0; i < n; i++) visited[i] = 0;
    visited[0] = 1;
    int edges_added, iter;
    for (iter = 0; iter < n - 1; iter++) {
        edges_added = 0;
        for (i = 0; i < n && !edges_added; i++) {
            if (!visited[i]) continue;
            for (j = 0; j < n && !edges_added; j++) {
                if (visited[j]) continue;
                if (g->adjacency[i][j] > 0.0) {
                    formation_graph_add_edge(tree, i, j, 1.0);
                    visited[j] = 1;
                    edges_added = 1;
                }
            }
        }
        if (!edges_added) break;
    }
}

void formation_graph_complete(FormationGraph *g, int n)
{
    int i, j;
    formation_graph_init(g, n);
    for (i = 0; i < n; i++)
        for (j = i + 1; j < n; j++)
            formation_graph_add_edge(g, i, j, 1.0);
    formation_graph_build_laplacian(g);
}

void formation_graph_ring(FormationGraph *g, int n)
{
    int i;
    formation_graph_init(g, n);
    for (i = 0; i < n; i++)
        formation_graph_add_edge(g, i, (i + 1) % n, 1.0);
    formation_graph_build_laplacian(g);
}

void formation_graph_star(FormationGraph *g, int n, int center)
{
    int i;
    formation_graph_init(g, n);
    for (i = 0; i < n; i++)
        if (i != center)
            formation_graph_add_edge(g, center, i, 1.0);
    formation_graph_build_laplacian(g);
}

void formation_graph_line(FormationGraph *g, int n)
{
    int i;
    formation_graph_init(g, n);
    for (i = 0; i < n - 1; i++)
        formation_graph_add_edge(g, i, i + 1, 1.0);
    formation_graph_build_laplacian(g);
}

/* ================================================================
 * Framework Operations (L1, L3)
 * ================================================================ */

void framework_init(Framework *fw, int n, int dim)
{
    int i, d;
    if (!fw || n <= 0 || n > FORM_MAX_AGENTS) return;
    formation_graph_init(&fw->graph, n);
    fw->dim = dim;
    for (i = 0; i < n; i++)
        for (d = 0; d < FORM_DIM_3D; d++)
            fw->positions[i][d] = 0.0;
    for (i = 0; i < FORM_MAX_EDGES; i++)
        fw->edge_lengths[i] = 0.0;
    fw->is_rigid = 0;
    fw->is_globally_rigid = 0;
    fw->rank_rigidity_matrix = 0;
    fw->dof_internal = dim * n;
}

void framework_set_position(Framework *fw, int idx,
                            double px, double py, double pz)
{
    if (!fw || idx < 0 || idx >= fw->graph.num_agents) return;
    fw->positions[idx][0] = px;
    fw->positions[idx][1] = py;
    if (fw->dim == FORM_DIM_3D)
        fw->positions[idx][2] = pz;
}

void framework_set_edge_length(Framework *fw, int e, double len)
{
    if (!fw || e < 0 || e >= fw->graph.num_edges) return;
    fw->edge_lengths[e] = len;
}

void framework_build_rigidity_matrix(Framework *fw)
{
    int e, i, j, d, dim, n;
    if (!fw) return;
    dim = fw->dim;
    n = fw->graph.num_agents;
    for (e = 0; e < FORM_MAX_EDGES; e++)
        for (int c = 0; c < n * dim; c++)
            fw->rigidity_matrix[e][c] = 0.0;
    for (e = 0; e < fw->graph.num_edges; e++) {
        i = fw->graph.edge_list[e][0];
        j = fw->graph.edge_list[e][1];
        for (d = 0; d < dim; d++) {
            double diff = fw->positions[i][d] - fw->positions[j][d];
            fw->rigidity_matrix[e][dim * i + d] = diff;
            fw->rigidity_matrix[e][dim * j + d] = -diff;
        }
    }
}

int framework_is_infinitesimally_rigid(const Framework *fw)
{
    int d, n, expected_rank;
    RigidityMatrix rm;
    if (!fw) return 0;
    d = fw->dim;
    n = fw->graph.num_agents;
    expected_rank = d * n - d * (d + 1) / 2;
    if (expected_rank <= 0 || fw->graph.num_edges < expected_rank) return 0;
    rigidity_matrix_build(fw, &rm);
    int actual_rank = rigidity_matrix_rank(&rm);
    return (actual_rank >= expected_rank);
}

int framework_is_globally_rigid(const Framework *fw)
{
    RigidityMatrix rm;
    StressMatrix sm;
    int n, d;
    if (!fw) return 0;
    n = fw->graph.num_agents;
    d = fw->dim;
    if (!framework_is_infinitesimally_rigid(fw)) return 0;
    rigidity_matrix_build(fw, &rm);
    stress_matrix_build(fw, &rm, &sm);
    if (sm.is_PSD && sm.rank == n - d - 1) return 1;
    if (d == 2)
        return (fw->graph.num_edges >= 2 * n - 2);
    return 0;
}

void framework_rigid_body_transform(Framework *fw, const SE3Transform *T)
{
    int i;
    if (!fw || !T) return;
    for (i = 0; i < fw->graph.num_agents; i++) {
        double nx, ny, nz;
        se3_transform_point(T,
            fw->positions[i][0], fw->positions[i][1],
            (fw->dim == FORM_DIM_3D) ? fw->positions[i][2] : 0.0,
            &nx, &ny, &nz);
        fw->positions[i][0] = nx;
        fw->positions[i][1] = ny;
        if (fw->dim == FORM_DIM_3D) fw->positions[i][2] = nz;
    }
}

double framework_formation_error(const Framework *fw, const double desired[])
{
    double total_err = 0.0;
    int e, i, j, d, dim;
    if (!fw || fw->graph.num_edges == 0) return 0.0;
    dim = fw->dim;
    for (e = 0; e < fw->graph.num_edges; e++) {
        i = fw->graph.edge_list[e][0];
        j = fw->graph.edge_list[e][1];
        double dist_sq = 0.0;
        for (d = 0; d < dim; d++) {
            double diff = fw->positions[i][d] - fw->positions[j][d];
            dist_sq += diff * diff;
        }
        double dist = sqrt(dist_sq);
        double err = dist - desired[e];
        total_err += err * err;
    }
    return sqrt(total_err / fw->graph.num_edges);
}

/* ================================================================
 * Virtual Structure Operations (L1, L2)
 * ================================================================ */

void virtual_structure_init(VirtualStructure *vs, int n, int dim)
{
    int i, d;
    if (!vs || n <= 0 || n > FORM_MAX_AGENTS) return;
    vs->num_agents = n;
    vs->dim = dim;
    vs->name[0] = '\0';
    vs->scale = 1.0;
    for (i = 0; i < FORM_MAX_AGENTS; i++)
        for (d = 0; d < FORM_DIM_3D; d++)
            vs->shape[i][d] = 0.0;
    for (d = 0; d < FORM_DIM_3D; d++) {
        vs->trajectory_center[d] = 0.0;
        vs->trajectory_velocity[d] = 0.0;
        vs->trajectory_acceleration[d] = 0.0;
    }
}

void virtual_structure_set_shape_polygon(VirtualStructure *vs, int n, double r)
{
    int i;
    if (!vs) return;
    vs->num_agents = n;
    for (i = 0; i < n; i++) {
        double angle = 2.0 * FORM_PI * i / n;
        vs->shape[i][0] = r * cos(angle);
        vs->shape[i][1] = r * sin(angle);
        vs->shape[i][2] = 0.0;
    }
    snprintf(vs->name, sizeof(vs->name), "polygon-%d", n);
}

void virtual_structure_set_shape_line(VirtualStructure *vs, int n, double s)
{
    int i;
    double start;
    if (!vs) return;
    vs->num_agents = n;
    start = -(n - 1) * s / 2.0;
    for (i = 0; i < n; i++) {
        vs->shape[i][0] = start + i * s;
        vs->shape[i][1] = 0.0;
        vs->shape[i][2] = 0.0;
    }
    snprintf(vs->name, sizeof(vs->name), "line-%d", n);
}

void virtual_structure_set_shape_v(VirtualStructure *vs, int n, double s)
{
    int i, half;
    if (!vs) return;
    vs->num_agents = n;
    half = n / 2;
    double angle = FORM_PI / 6.0;
    for (i = 0; i < half; i++) {
        vs->shape[i][0] = -i * s * cos(angle);
        vs->shape[i][1] =  i * s * sin(angle);
        vs->shape[i][2] = 0.0;
    }
    for (i = half; i < n; i++) {
        int idx = i - half;
        vs->shape[i][0] =  idx * s * cos(angle);
        vs->shape[i][1] =  idx * s * sin(angle);
        vs->shape[i][2] = 0.0;
    }
    snprintf(vs->name, sizeof(vs->name), "v-%d", n);
}

void virtual_structure_update_trajectory(VirtualStructure *vs,
    double cx, double cy, double cz, double vx, double vy, double vz,
    double ax, double ay, double az)
{
    if (!vs) return;
    vs->trajectory_center[0] = cx;
    vs->trajectory_center[1] = cy;
    vs->trajectory_center[2] = cz;
    vs->trajectory_velocity[0] = vx;
    vs->trajectory_velocity[1] = vy;
    vs->trajectory_velocity[2] = vz;
    vs->trajectory_acceleration[0] = ax;
    vs->trajectory_acceleration[1] = ay;
    vs->trajectory_acceleration[2] = az;
}

void virtual_structure_get_desired_position(const VirtualStructure *vs,
    int idx, double *px, double *py, double *pz)
{
    if (!vs || idx < 0 || idx >= vs->num_agents || !px || !py || !pz) return;
    *px = vs->trajectory_center[0] + vs->scale * vs->shape[idx][0];
    *py = vs->trajectory_center[1] + vs->scale * vs->shape[idx][1];
    *pz = vs->trajectory_center[2] + vs->scale * vs->shape[idx][2];
}
