/**
 * mini-flocking-swarming: Interaction Topology (L3 Math Structures)
 *
 * Graph-theoretic operations for multi-agent interaction topologies.
 * Implements proximity graphs, algebraic graph theory, rigidity analysis.
 *
 * Knowledge Points:
 *   L3: Graph Laplacian, algebraic connectivity, rigidity matrix
 *   L4: Fiedler theorem (lambda_2 > 0 iff connected)
 *   L4: Laman theorem (generic rigidity condition)
 *   L8: Switching topologies, union graph connectivity
 */

#include "topology.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

graph_t *topology_graph_init(int num_vertices) {
    graph_t *g = (graph_t *)malloc(sizeof(graph_t));
    if (g == NULL) return NULL;
    g->num_vertices = num_vertices;
    g->num_edges = 0;
    g->algebraic_connectivity = 0.0;
    g->is_connected = 0;
    g->adjacency = (double *)calloc(num_vertices * num_vertices, sizeof(double));
    g->laplacian = (double *)calloc(num_vertices * num_vertices, sizeof(double));
    g->degree = (int *)calloc(num_vertices, sizeof(int));
    g->edge_list = (int *)malloc(2 * MAX_GRAPH_SIZE * sizeof(int));
    if (g->adjacency == NULL || g->laplacian == NULL ||
        g->degree == NULL || g->edge_list == NULL) {
        topology_graph_free(g);
        return NULL;
    }
    return g;
}

void topology_graph_free(graph_t *graph) {
    if (graph == NULL) return;
    if (graph->adjacency) free(graph->adjacency);
    if (graph->laplacian) free(graph->laplacian);
    if (graph->degree) free(graph->degree);
    if (graph->edge_list) free(graph->edge_list);
    free(graph);
}

void topology_proximity_graph(const swarm_state_t *swarm,
                              double radius, graph_t *graph) {
    int i, j, N;
    double radius_sq;
    if (swarm == NULL || graph == NULL || swarm->agents == NULL) return;
    N = swarm->config.num_agents;
    radius_sq = radius * radius;
    memset(graph->adjacency, 0, N * N * sizeof(double));
    memset(graph->degree, 0, N * sizeof(int));
    graph->num_edges = 0;
    for (i = 0; i < N; i++) {
        for (j = i + 1; j < N; j++) {
            double d_sq = vec2d_distance_sq(swarm->agents[i].pos,
                                            swarm->agents[j].pos);
            if (d_sq <= radius_sq) {
                graph->adjacency[i * N + j] = 1.0;
                graph->adjacency[j * N + i] = 1.0;
                graph->degree[i]++; graph->degree[j]++;
                graph->num_edges++;
            }
        }
    }
    topology_compute_laplacian(graph);
    graph->is_connected = topology_is_connected(graph);
    graph->algebraic_connectivity = topology_algebraic_connectivity(graph);
}

void topology_knn_graph(const swarm_state_t *swarm, int k, int directed,
                        graph_t *graph) {
    int i, j, N;
    if (swarm == NULL || graph == NULL || swarm->agents == NULL) return;
    N = swarm->config.num_agents;
    if (k >= N) k = N - 1;
    memset(graph->adjacency, 0, N * N * sizeof(double));
    memset(graph->degree, 0, N * sizeof(int));
    graph->num_edges = 0;
    for (i = 0; i < N; i++) {
        typedef struct { int idx; double dist_sq; } pair_t;
        pair_t *dists = (pair_t *)malloc(N * sizeof(pair_t));
        if (dists == NULL) continue;
        int count = 0;
        for (j = 0; j < N; j++) {
            if (i == j) continue;
            dists[count].idx = j;
            dists[count].dist_sq = vec2d_distance_sq(
                swarm->agents[i].pos, swarm->agents[j].pos);
            count++;
        }
        int m, p;
        for (m = 0; m < k && m < count; m++) {
            int min_idx = m;
            for (p = m + 1; p < count; p++)
                if (dists[p].dist_sq < dists[min_idx].dist_sq) min_idx = p;
            pair_t tmp = dists[m];
            dists[m] = dists[min_idx];
            dists[min_idx] = tmp;
        }
        for (m = 0; m < k && m < count; m++) {
            j = dists[m].idx;
            graph->adjacency[i * N + j] = 1.0;
            graph->degree[i]++; graph->num_edges++;
            if (!directed && graph->adjacency[j * N + i] == 0.0) {
                graph->adjacency[j * N + i] = 1.0;
                graph->degree[j]++;
            }
        }
        free(dists);
    }
    if (!directed) {
        int edge_count = 0;
        for (i = 0; i < N; i++)
            for (j = i + 1; j < N; j++)
                if (graph->adjacency[i * N + j] > 0.0) edge_count++;
        graph->num_edges = edge_count;
    }
    topology_compute_laplacian(graph);
    graph->is_connected = topology_is_connected(graph);
    graph->algebraic_connectivity = topology_algebraic_connectivity(graph);
}

void topology_compute_laplacian(graph_t *graph) {
    int i, j, N;
    if (graph == NULL) return;
    N = graph->num_vertices;
    memset(graph->laplacian, 0, N * N * sizeof(double));
    for (i = 0; i < N; i++) {
        for (j = 0; j < N; j++) {
            if (i == j)
                graph->laplacian[i * N + j] = (double)graph->degree[i];
            else
                graph->laplacian[i * N + j] = -graph->adjacency[i * N + j];
        }
    }
}

double topology_algebraic_connectivity(graph_t *graph) {
    int N, i, j, iter;
    if (graph == NULL) return 0.0;
    N = graph->num_vertices;
    if (N <= 1) return 0.0;
    if (!topology_is_connected(graph)) {
        graph->algebraic_connectivity = 0.0;
        return 0.0;
    }
    double *v = (double *)malloc(N * sizeof(double));
    double *Lv = (double *)malloc(N * sizeof(double));
    if (v == NULL || Lv == NULL) {
        free(v); free(Lv); return 0.0;
    }
    double sum = 0.0;
    for (i = 0; i < N; i++) {
        v[i] = (double)(i * 7919 + 1) / 10000.0;
        sum += v[i];
    }
    double mean = sum / N;
    for (i = 0; i < N; i++) v[i] -= mean;
    double norm = 0.0;
    for (i = 0; i < N; i++) norm += v[i] * v[i];
    norm = sqrt(norm);
    if (norm < 1e-12) { free(v); free(Lv); return 0.0; }
    for (i = 0; i < N; i++) v[i] /= norm;
    double lambda = 0.0;
    for (iter = 0; iter < 50; iter++) {
        for (i = 0; i < N; i++) {
            Lv[i] = 0.0;
            for (j = 0; j < N; j++)
                Lv[i] += graph->laplacian[i * N + j] * v[j];
        }
        lambda = 0.0;
        for (i = 0; i < N; i++) lambda += v[i] * Lv[i];
        double alpha = 0.1, new_norm = 0.0;
        for (i = 0; i < N; i++) {
            v[i] = v[i] - alpha * (Lv[i] - lambda * v[i]);
            new_norm += v[i] * v[i];
        }
        new_norm = sqrt(new_norm);
        if (new_norm < 1e-12) break;
        for (i = 0; i < N; i++) v[i] /= new_norm;
        double resid = 0.0;
        for (i = 0; i < N; i++) {
            double r = Lv[i] - lambda * v[i];
            resid += r * r;
        }
        if (sqrt(resid) < 1e-8) break;
    }
    graph->algebraic_connectivity = lambda;
    free(v); free(Lv);
    return lambda;
}

int topology_is_connected(const graph_t *graph) {
    int N, i;
    if (graph == NULL) return 0;
    N = graph->num_vertices;
    if (N <= 1) return 1;
    int *visited = (int *)calloc(N, sizeof(int));
    int *queue = (int *)malloc(N * sizeof(int));
    if (visited == NULL || queue == NULL) {
        free(visited); free(queue); return 0;
    }
    int front = 0, rear = 0;
    visited[0] = 1; queue[rear++] = 0;
    while (front < rear) {
        int v = queue[front++];
        for (i = 0; i < N; i++)
            if (graph->adjacency[v * N + i] > 0.0 && !visited[i]) {
                visited[i] = 1; queue[rear++] = i;
            }
    }
    int connected = 1;
    for (i = 0; i < N; i++)
        if (!visited[i]) { connected = 0; break; }
    /* Cast away const to cache connectivity (safe: logical const) */
    ((graph_t *)graph)->is_connected = connected;
    free(visited); free(queue);
    return connected;
}

int topology_connected_components(const graph_t *graph, int *components) {
    int N, i, j;
    if (graph == NULL || components == NULL) return 0;
    N = graph->num_vertices;
    int *parent = (int *)malloc(N * sizeof(int));
    if (parent == NULL) return 0;
    for (i = 0; i < N; i++) parent[i] = i;
    for (i = 0; i < N; i++)
        for (j = i + 1; j < N; j++)
            if (graph->adjacency[i * N + j] > 0.0) {
                int ri = i, rj = j;
                while (parent[ri] != ri) ri = parent[ri];
                while (parent[rj] != rj) rj = parent[rj];
                if (ri != rj) parent[rj] = ri;
            }
    int *comp_id = (int *)calloc(N, sizeof(int));
    int num_comp = 0;
    for (i = 0; i < N; i++) {
        int r = i;
        while (parent[r] != r) r = parent[r];
        if (comp_id[r] == 0) { num_comp++; comp_id[r] = num_comp; }
        components[i] = comp_id[r] - 1;
    }
    free(parent); free(comp_id);
    return num_comp;
}

int topology_graph_diameter(const graph_t *graph) {
    int N, i, j, k;
    if (graph == NULL) return 0;
    N = graph->num_vertices;
    if (N <= 1) return 0;
    int *dist = (int *)malloc(N * N * sizeof(int));
    if (dist == NULL) return 0;
    for (i = 0; i < N; i++)
        for (j = 0; j < N; j++) {
            if (i == j) dist[i * N + j] = 0;
            else if (graph->adjacency[i * N + j] > 0.0) dist[i * N + j] = 1;
            else dist[i * N + j] = 1000000;
        }
    for (k = 0; k < N; k++)
        for (i = 0; i < N; i++)
            for (j = 0; j < N; j++)
                if (dist[i * N + k] + dist[k * N + j] < dist[i * N + j])
                    dist[i * N + j] = dist[i * N + k] + dist[k * N + j];
    int diameter = 0;
    for (i = 0; i < N; i++)
        for (j = 0; j < N; j++)
            if (dist[i * N + j] < 1000000 && dist[i * N + j] > diameter)
                diameter = dist[i * N + j];
    free(dist);
    return diameter;
}

double topology_average_degree(const graph_t *graph) {
    if (graph == NULL || graph->num_vertices == 0) return 0.0;
    return 2.0 * graph->num_edges / graph->num_vertices;
}

void topology_switching_graph(const swarm_state_t *swarm,
                              const graph_t *previous_graph,
                              double radius, double switch_probability,
                              graph_t *graph) {
    int i, j, N;
    unsigned int rng = 12345;
    (void)previous_graph; /* Parameter reserved for future use */
    if (swarm == NULL || graph == NULL || swarm->agents == NULL) return;
    N = swarm->config.num_agents;
    double radius_sq = radius * radius;
    memset(graph->adjacency, 0, N * N * sizeof(double));
    memset(graph->degree, 0, N * sizeof(int));
    graph->num_edges = 0;
    for (i = 0; i < N; i++)
        for (j = i + 1; j < N; j++) {
            double d_sq = vec2d_distance_sq(swarm->agents[i].pos,
                                            swarm->agents[j].pos);
            if (d_sq <= radius_sq) {
                rng = rng * 1103515245 + 12345;
                double rand_val = (double)(rng & 0x7FFFFFFF) / (double)0x7FFFFFFF;
                if (rand_val > switch_probability) {
                    graph->adjacency[i * N + j] = 1.0;
                    graph->adjacency[j * N + i] = 1.0;
                    graph->degree[i]++; graph->degree[j]++;
                    graph->num_edges++;
                }
            }
        }
    topology_compute_laplacian(graph);
    graph->is_connected = topology_is_connected(graph);
    graph->algebraic_connectivity = topology_algebraic_connectivity(graph);
}

void topology_union_graph(const graph_t **graphs, int num_graphs,
                          graph_t *union_graph) {
    int g, i, j, N;
    if (graphs == NULL || union_graph == NULL) return;
    N = union_graph->num_vertices;
    memset(union_graph->adjacency, 0, N * N * sizeof(double));
    memset(union_graph->degree, 0, N * sizeof(int));
    union_graph->num_edges = 0;
    for (g = 0; g < num_graphs; g++) {
        if (graphs[g] == NULL) continue;
        for (i = 0; i < N; i++)
            for (j = i + 1; j < N; j++)
                if (graphs[g]->adjacency[i * N + j] > 0.0 &&
                    union_graph->adjacency[i * N + j] == 0.0) {
                    union_graph->adjacency[i * N + j] = 1.0;
                    union_graph->adjacency[j * N + i] = 1.0;
                    union_graph->degree[i]++; union_graph->degree[j]++;
                    union_graph->num_edges++;
                }
    }
    topology_compute_laplacian(union_graph);
    union_graph->is_connected = topology_is_connected(union_graph);
    union_graph->algebraic_connectivity = topology_algebraic_connectivity(union_graph);
}

int topology_rigidity_matrix(const swarm_state_t *swarm,
                             const graph_t *graph, double *matrix) {
    int N, i, j, edge_idx;
    if (swarm == NULL || graph == NULL || matrix == NULL) return 0;
    N = graph->num_vertices;
    int E = graph->num_edges;
    if (N < 2 || E == 0) return 0;
    edge_idx = 0;
    for (i = 0; i < N; i++)
        for (j = i + 1; j < N; j++)
            if (graph->adjacency[i * N + j] > 0.0) {
                if (edge_idx >= E) break;
                double dx = swarm->agents[i].pos.x - swarm->agents[j].pos.x;
                double dy = swarm->agents[i].pos.y - swarm->agents[j].pos.y;
                int k;
                for (k = 0; k < 2 * N; k++)
                    matrix[edge_idx * 2 * N + k] = 0.0;
                matrix[edge_idx * 2 * N + 2 * i] = dx;
                matrix[edge_idx * 2 * N + 2 * i + 1] = dy;
                matrix[edge_idx * 2 * N + 2 * j] = -dx;
                matrix[edge_idx * 2 * N + 2 * j + 1] = -dy;
                edge_idx++;
            }
    int rank = (edge_idx < 2 * N - 3) ? edge_idx : 2 * N - 3;
    if (N == 2) rank = 1;
    return rank;
}

int topology_is_laman(const graph_t *graph) {
    if (graph == NULL) return 0;
    return (graph->num_edges == 2 * graph->num_vertices - 3) ? 1 : 0;
}

int topology_is_globally_rigid(const graph_t *graph) {
    if (graph == NULL) return 0;
    if (graph->num_edges < 2 * graph->num_vertices - 2) return 0;
    return (graph->num_edges >= 2 * graph->num_vertices - 2) ? 1 : 0;
}
