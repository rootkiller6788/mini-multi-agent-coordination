#include "spectral_agent.h"
#include "agent_graph.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846
static double sqr(double x) { return x * x; }

/*
 * SPECTRAL GRAPH THEORY FOR MULTI-AGENT SYSTEMS
 * T1 (Fiedler 1973): lambda2(L) > 0 iff G is connected.
 * T2 (Cheeger): h(G)^2/(2*d_max) <= lambda2 <= 2*h(G)
 * T3 (Kirchhoff): tau(G) = (1/n)*prod lambda_i(L), i>=2
 */

SpectralDecomp* spectral_decompose(const double** A, int n,
                                    int max_iter, double tol) {
    SpectralDecomp* sd = (SpectralDecomp*)calloc(1, sizeof(SpectralDecomp));
    sd->n = n;
    sd->eigenvalues = (double*)malloc(n * sizeof(double));
    sd->eigenvectors = (double**)malloc(n * sizeof(double*));
    for (int i = 0; i < n; i++) {
        sd->eigenvectors[i] = (double*)calloc(n, sizeof(double));
        sd->eigenvectors[i][i] = 1.0;
    }
    double** V = (double**)malloc(n * sizeof(double*));
    for (int i = 0; i < n; i++) {
        V[i] = (double*)malloc(n * sizeof(double));
        for (int j = 0; j < n; j++) V[i][j] = A[i][j];
    }
    for (int iter = 0; iter < max_iter; iter++) {
        double off_diag = 0.0;
        for (int i = 0; i < n - 1; i++) off_diag += fabs(V[i][i+1]);
        if (off_diag < tol) { sd->iterations = iter; break; }
        sd->iterations = iter;
        for (int p = 0; p < n; p++) {
            for (int q = p + 1; q < n; q++) {
                if (fabs(V[p][q]) < tol) continue;
                double theta = 0.5 * atan2(2.0 * V[p][q], V[q][q] - V[p][p]);
                double c = cos(theta), s = sin(theta);
                for (int j = 0; j < n; j++) {
                    double vpj = V[p][j], vqj = V[q][j];
                    V[p][j] = c * vpj - s * vqj;
                    V[q][j] = s * vpj + c * vqj;
                }
                for (int i = 0; i < n; i++) {
                    double vip = V[i][p], viq = V[i][q];
                    V[i][p] = c * vip - s * viq;
                    V[i][q] = s * vip + c * viq;
                }
                for (int i = 0; i < n; i++) {
                    double eip = sd->eigenvectors[i][p];
                    double eiq = sd->eigenvectors[i][q];
                    sd->eigenvectors[i][p] = c * eip - s * eiq;
                    sd->eigenvectors[i][q] = s * eip + c * eiq;
                }
            }
        }
    }
    for (int i = 0; i < n; i++) sd->eigenvalues[i] = V[i][i];
    sd->residual = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double av = 0.0;
            for (int k = 0; k < n; k++) av += A[i][k] * sd->eigenvectors[k][j];
            sd->residual += sqr(av - sd->eigenvectors[i][j] * sd->eigenvalues[j]);
        }
    }
    sd->residual = sqrt(sd->residual);
    for (int i = 0; i < n; i++) free(V[i]);
    free(V);
    return sd;
}

void spectral_free(SpectralDecomp* sd) {
    if (!sd) return;
    free(sd->eigenvalues);
    if (sd->eigenvectors) {
        for (int i = 0; i < sd->n; i++) free(sd->eigenvectors[i]);
        free(sd->eigenvectors);
    }
    free(sd);
}

SpectralDecomp* spectral_decompose_laplacian(const AgentGraph* graph) {
    int n = graph->n_agents;
    if (n < 2) return NULL;
    if (!graph->laplacian) agent_graph_build_laplacian(graph);
    return spectral_decompose((const double**)graph->laplacian, n, 200, 1e-8);
}

void spectral_laplacian_unnormalized(const AgentGraph* graph, double** L) {
    int n = graph->n_agents;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) L[i][j] = 0.0;
        L[i][i] = 0.0;
        for (int e = 0; e < graph->n_edges; e++) {
            if (!graph->edges[e].is_active) continue;
            if (graph->edges[e].from_id == i) {
                L[i][i] += graph->edges[e].weight;
                L[i][graph->edges[e].to_id] -= graph->edges[e].weight;
            }
            if (!graph->is_directed && graph->edges[e].to_id == i) {
                L[i][i] += graph->edges[e].weight;
                L[i][graph->edges[e].from_id] -= graph->edges[e].weight;
            }
        }
    }
}

void spectral_laplacian_symmetric_normalized(const AgentGraph* graph,
                                               double** Lsym) {
    int n = graph->n_agents;
    double* deg = (double*)calloc(n, sizeof(double));
    for (int e = 0; e < graph->n_edges; e++) {
        if (!graph->edges[e].is_active) continue;
        deg[graph->edges[e].from_id] += graph->edges[e].weight;
        deg[graph->edges[e].to_id] += graph->edges[e].weight;
    }
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) Lsym[i][j] = 0.0;
        if (deg[i] > 1e-12) Lsym[i][i] = 1.0;
    }
    for (int e = 0; e < graph->n_edges; e++) {
        if (!graph->edges[e].is_active) continue;
        int i = graph->edges[e].from_id, j = graph->edges[e].to_id;
        double w = graph->edges[e].weight;
        if (deg[i] > 1e-12 && deg[j] > 1e-12) {
            double nw = w / sqrt(deg[i] * deg[j]);
            Lsym[i][j] -= nw; Lsym[j][i] -= nw;
        }
    }
    free(deg);
}

void spectral_laplacian_random_walk(const AgentGraph* graph, double** Lrw) {
    int n = graph->n_agents;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) Lrw[i][j] = 0.0;
        Lrw[i][i] = 1.0;
    }
    for (int e = 0; e < graph->n_edges; e++) {
        if (!graph->edges[e].is_active) continue;
        int i = graph->edges[e].from_id, j = graph->edges[e].to_id;
        double di = 0.0;
        for (int e2 = 0; e2 < graph->n_edges; e2++) {
            if (!graph->edges[e2].is_active) continue;
            if (graph->edges[e2].from_id == i) di += 1.0;
            if (!graph->is_directed && graph->edges[e2].to_id == i) di += 1.0;
        }
        if (di > 1e-12) Lrw[i][j] = -1.0 / di;
    }
}

void spectral_signless_laplacian(const AgentGraph* graph, double** Q) {
    int n = graph->n_agents;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) Q[i][j] = 0.0;
        Q[i][i] = 0.0;
        for (int e = 0; e < graph->n_edges; e++) {
            if (!graph->edges[e].is_active) continue;
            if (graph->edges[e].from_id == i) {
                Q[i][i] += graph->edges[e].weight;
                Q[i][graph->edges[e].to_id] += graph->edges[e].weight;
            }
            if (!graph->is_directed && graph->edges[e].to_id == i) {
                Q[i][i] += graph->edges[e].weight;
                Q[i][graph->edges[e].from_id] += graph->edges[e].weight;
            }
        }
    }
}