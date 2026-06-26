#include "consensus_graph.h"
#include "agent_graph.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*
 * CONSENSUS PROTOCOLS ON GRAPHS
 * Each function encodes a distinct consensus protocol.
 *
 * Theorem 1 (Olfati-Saber & Murray 2004):
 *   For undirected connected G, x(k+1)=(I-eps*L)x(k) converges
 *   to average(x(0)) iff 0 < eps < 2/lambda_max(L).
 *
 * Theorem 2 (Max Consensus): converges in diam(G) iterations.
 *
 * Theorem 3 (Ratio Consensus, Dominguez-Garcia 2011):
 *   For strongly connected digraphs, y_i/z_i -> avg(y(0)).
 *
 * Theorem 4 (Gossip, Boyd et al. 2006):
 *   Randomized gossip converges at rate O(1/lambda_2(L)).
 */

static int graph_neighbors(const AgentGraph* g, int i, int* neigh, int max_n) {
    int c = 0;
    for (int e = 0; e < g->n_edges && c < max_n; e++) {
        if (!g->edges[e].is_active) continue;
        if (g->edges[e].from_id == i) neigh[c++] = g->edges[e].to_id;
        else if (!g->is_directed && g->edges[e].to_id == i)
            neigh[c++] = g->edges[e].from_id;
    }
    return c;
}

static int is_nbr(const AgentGraph* g, int i, int j) {
    for (int e = 0; e < g->n_edges; e++) {
        if (!g->edges[e].is_active) continue;
        if ((g->edges[e].from_id == i && g->edges[e].to_id == j) ||
            (!g->is_directed && g->edges[e].from_id == j && g->edges[e].to_id == i))
            return 1;
    }
    return 0;
}

static double disagreement(const double* x, int n) {
    double hi = x[0], lo = x[0];
    for (int i = 1; i < n; i++) {
        if (x[i] > hi) hi = x[i];
        if (x[i] < lo) lo = x[i];
    }
    return hi - lo;
}

/* --- State Management --- */

ConsensusState* consensus_create(int n, ConsensusType t,
                                  ConsensusTimeDomain dom, int dim) {
    ConsensusState* cs = (ConsensusState*)calloc(1, sizeof(ConsensusState));
    cs->type = t; cs->domain = dom; cs->conv_criterion = CONV_ABSOLUTE;
    cs->step_size = 0.1; cs->epsilon = 1e-6; cs->max_iterations = 10000;
    cs->dimension = dim; cs->quantize_resolution = 0.1;
    cs->event_threshold = 0.01; cs->gossip_prob = 0.5;
    cs->current_values = (double*)calloc(512, sizeof(double));
    cs->psi = NULL; cs->out_degree = NULL;
    cs->metrics.trajectory = (double*)calloc(10001, sizeof(double));
    return cs;
}

void consensus_free(ConsensusState* cs) {
    if (!cs) return;
    free(cs->current_values); free(cs->psi);
    free(cs->out_degree); free(cs->metrics.trajectory);
    free(cs);
}

void consensus_reset(ConsensusState* cs) {
    cs->iteration = 0;
    memset(&cs->metrics, 0, sizeof(ConsensusMetrics));
}

void consensus_set_initial_values(ConsensusState* cs, const double* v) {
    /* Copy values, assuming input has enough elements.
     * For practical use, copy up to 64 values. */
    for (int i = 0; i < 64; i++) cs->current_values[i] = v[i];
}

void consensus_set_initial_matrix(ConsensusState* cs, const double** m,
                                   int na, int dim) {
    for (int i = 0; i < na; i++)
        for (int d = 0; d < dim; d++)
            cs->current_values[i * dim + d] = m[i][d];
    cs->dimension = dim;
}

/* --- Average Consensus, Discrete Time --- */
int consensus_average_discrete(ConsensusState* cs, AgentGraph* graph) {
    int n = graph->n_agents; if (n < 2) return 0;
    if (!graph->laplacian) agent_graph_build_laplacian(graph);
    double* nx = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++) {
        nx[i] = cs->current_values[i];
        for (int j = 0; j < n; j++)
            nx[i] -= cs->step_size * graph->laplacian[i][j] * cs->current_values[j];
    }
    for (int i = 0; i < n; i++) cs->current_values[i] = nx[i];
    free(nx); cs->iteration++;
    cs->metrics.trajectory[cs->iteration] = disagreement(cs->current_values, n);
    return cs->iteration;
}

int consensus_average_continuous(ConsensusState* cs, AgentGraph* graph, double dt) {
    int n = graph->n_agents; if (n < 2) return 0;
    if (!graph->laplacian) agent_graph_build_laplacian(graph);
    double* dx = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            dx[i] -= graph->laplacian[i][j] * cs->current_values[j];
    for (int i = 0; i < n; i++) cs->current_values[i] += dx[i] * dt;
    free(dx); cs->iteration++;
    cs->metrics.trajectory[cs->iteration] = disagreement(cs->current_values, n);
    return cs->iteration;
}

int consensus_max_discrete(ConsensusState* cs, AgentGraph* graph) {
    int n = graph->n_agents; if (n < 2) return 0;
    double* nx = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++) {
        double m = cs->current_values[i];
        for (int e = 0; e < graph->n_edges; e++) {
            if (!graph->edges[e].is_active) continue;
            int j = -1;
            if (graph->edges[e].from_id == i) j = graph->edges[e].to_id;
            else if (!graph->is_directed && graph->edges[e].to_id == i)
                j = graph->edges[e].from_id;
            if (j >= 0 && cs->current_values[j] > m) m = cs->current_values[j];
        }
        nx[i] = m;
    }
    for (int i = 0; i < n; i++) cs->current_values[i] = nx[i];
    free(nx); cs->iteration++;
    cs->metrics.trajectory[cs->iteration] = disagreement(cs->current_values, n);
    return cs->iteration;
}

int consensus_min_discrete(ConsensusState* cs, AgentGraph* graph) {
    int n = graph->n_agents; if (n < 2) return 0;
    double* nx = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++) {
        double m = cs->current_values[i];
        for (int e = 0; e < graph->n_edges; e++) {
            if (!graph->edges[e].is_active) continue;
            int j = -1;
            if (graph->edges[e].from_id == i) j = graph->edges[e].to_id;
            else if (!graph->is_directed && graph->edges[e].to_id == i)
                j = graph->edges[e].from_id;
            if (j >= 0 && cs->current_values[j] < m) m = cs->current_values[j];
        }
        nx[i] = m;
    }
    for (int i = 0; i < n; i++) cs->current_values[i] = nx[i];
    free(nx); cs->iteration++;
    cs->metrics.trajectory[cs->iteration] = disagreement(cs->current_values, n);
    return cs->iteration;
}

int consensus_weighted_discrete(ConsensusState* cs, const double* w,
                                 AgentGraph* graph) {
    int n = graph->n_agents; if (n < 2) return 0;
    if (!graph->adjacency) agent_graph_build_adjacency(graph);
    double* nx = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++) {
        double s = cs->current_values[i];
        for (int j = 0; j < n; j++)
            if (i != j && graph->adjacency[i][j] > 0)
                s += cs->step_size * w[i*n+j] * graph->adjacency[i][j] *
                     (cs->current_values[j] - cs->current_values[i]);
        nx[i] = s;
    }
    for (int i = 0; i < n; i++) cs->current_values[i] = nx[i];
    free(nx); cs->iteration++;
    cs->metrics.trajectory[cs->iteration] = disagreement(cs->current_values, n);
    return cs->iteration;
}


int consensus_ratio_discrete(ConsensusState* cs, AgentGraph* graph) {
    int n = graph->n_agents; if (n < 2) return 0;
    if (!cs->psi) {
        cs->psi = (double*)calloc(n, sizeof(double));
        cs->out_degree = (double*)calloc(n, sizeof(double));
        for (int i = 0; i < n; i++) cs->psi[i] = 1.0;
    }
    for (int i = 0; i < n; i++) {
        cs->out_degree[i] = 0.0;
        for (int e = 0; e < graph->n_edges; e++)
            if (graph->edges[e].is_active && graph->edges[e].from_id == i)
                cs->out_degree[i] += 1.0;
    }
    double* ny = (double*)calloc(n, sizeof(double));
    double* nz = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++) {
        double ds = 1.0/(1.0+cs->out_degree[i]);
        ny[i] += ds * cs->current_values[i]; nz[i] += ds * cs->psi[i];
        for (int j = 0; j < n; j++) {
            if (i == j) continue;
            for (int e = 0; e < graph->n_edges; e++)
                if (graph->edges[e].is_active &&
                    graph->edges[e].from_id == j && graph->edges[e].to_id == i) {
                    double dj = 1.0/(1.0+cs->out_degree[j]);
                    ny[i] += dj * cs->current_values[j];
                    nz[i] += dj * cs->psi[j]; break;
                }
        }
    }
    for (int i = 0; i < n; i++)
        cs->current_values[i] = ny[i] / (nz[i] > 1e-15 ? nz[i] : 1.0);
    for (int i = 0; i < n; i++) cs->psi[i] = nz[i];
    free(ny); free(nz); cs->iteration++;
    cs->metrics.trajectory[cs->iteration] = disagreement(cs->current_values, n);
    return cs->iteration;
}

int consensus_finite_time_discrete(ConsensusState* cs, AgentGraph* graph) {
    int n = graph->n_agents; if (n < 2) return 0;
    double a = cs->step_size;
    double* nx = (double*)calloc(n, sizeof(double));
    double md = 0.0;
    for (int i = 0; i < n; i++) {
        double ss = 0.0;
        for (int j = 0; j < n; j++) {
            if (!is_nbr(graph, i, j)) continue;
            double d = cs->current_values[i] - cs->current_values[j];
            ss += (d > 0) ? 1.0 : ((d < 0) ? -1.0 : 0.0);
            if (fabs(d) > md) md = fabs(d);
        }
        nx[i] = cs->current_values[i] - a * ss;
    }
    for (int i = 0; i < n; i++) cs->current_values[i] = nx[i];
    free(nx); cs->iteration++;
    cs->metrics.trajectory[cs->iteration] = md;
    return cs->iteration;
}

int consensus_event_triggered(ConsensusState* cs, AgentGraph* graph) {
    int n = graph->n_agents; if (n < 2) return 0;
    double thr = cs->event_threshold > 0 ? cs->event_threshold : 0.01;
    static double* lb = NULL; static int lbn = 0;
    if (!lb || lbn != n) {
        free(lb); lb = (double*)calloc(n, sizeof(double));
        for (int i = 0; i < n; i++) lb[i] = cs->current_values[i]; lbn = n;
    }
    double* nx = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++) {
        if (fabs(cs->current_values[i] - lb[i]) > thr) lb[i] = cs->current_values[i];
        double s = cs->current_values[i];
        for (int j = 0; j < n; j++)
            if (is_nbr(graph, i, j))
                s += cs->step_size * (lb[j] - cs->current_values[i]);
        nx[i] = s;
    }
    for (int i = 0; i < n; i++) cs->current_values[i] = nx[i];
    free(nx); cs->iteration++;
    cs->metrics.trajectory[cs->iteration] = disagreement(cs->current_values, n);
    return cs->iteration;
}

int consensus_quantized_discrete(ConsensusState* cs, AgentGraph* graph, double qs) {
    int n = graph->n_agents; if (n < 2) return 0;
    if (qs <= 0) qs = cs->quantize_resolution;
    if (!graph->laplacian) agent_graph_build_laplacian(graph);
    double* nx = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++) {
        double raw = cs->current_values[i];
        for (int j = 0; j < n; j++)
            raw -= cs->step_size * graph->laplacian[i][j] * cs->current_values[j];
        nx[i] = qs * round(raw / qs);
    }
    for (int i = 0; i < n; i++) cs->current_values[i] = nx[i];
    free(nx); cs->iteration++;
    cs->metrics.trajectory[cs->iteration] = disagreement(cs->current_values, n);
    return cs->iteration;
}

int consensus_push_sum_directed(ConsensusState* cs, AgentGraph* graph) {
    int n = graph->n_agents; if (n < 2) return 0;
    if (!cs->psi) {
        cs->psi = (double*)calloc(n, sizeof(double));
        cs->out_degree = (double*)calloc(n, sizeof(double));
        for (int i = 0; i < n; i++) cs->psi[i] = 1.0;
    }
    for (int i = 0; i < n; i++) {
        cs->out_degree[i] = 0.0;
        for (int e = 0; e < graph->n_edges; e++)
            if (graph->edges[e].is_active && graph->edges[e].from_id == i)
                cs->out_degree[i] += 1.0;
        if (cs->out_degree[i] < 1.0) cs->out_degree[i] = 1.0;
    }
    double* ns = (double*)calloc(n, sizeof(double));
    double* nw = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++) {
        ns[i] += cs->current_values[i]/cs->out_degree[i];
        nw[i] += cs->psi[i]/cs->out_degree[i];
        for (int e = 0; e < graph->n_edges; e++)
            if (graph->edges[e].is_active && graph->edges[e].from_id == i) {
                int j = graph->edges[e].to_id;
                ns[j] += cs->current_values[i]/cs->out_degree[i];
                nw[j] += cs->psi[i]/cs->out_degree[i];
            }
    }
    for (int i = 0; i < n; i++) {
        cs->current_values[i] = ns[i]/(nw[i]>1e-15?nw[i]:1.0);
        cs->psi[i] = nw[i];
    }
    free(ns); free(nw); cs->iteration++;
    cs->metrics.trajectory[cs->iteration] = disagreement(cs->current_values, n);
    return cs->iteration;
}

int consensus_gossip_pairwise(ConsensusState* cs, AgentGraph* graph) {
    int n = graph->n_agents, m = graph->n_edges;
    if (n < 2 || m == 0) return 0;
    int ei = rand() % m;
    if (!graph->edges[ei].is_active) return cs->iteration;
    int a1 = graph->edges[ei].from_id, a2 = graph->edges[ei].to_id;
    double avg = 0.5*(cs->current_values[a1]+cs->current_values[a2]);
    cs->current_values[a1] = avg; cs->current_values[a2] = avg;
    cs->iteration++;
    cs->metrics.trajectory[cs->iteration] = disagreement(cs->current_values, n);
    return cs->iteration;
}

int consensus_gossip_broadcast(ConsensusState* cs, AgentGraph* graph) {
    int n = graph->n_agents; if (n < 2) return 0;
    int br = rand() % n;
    double g = cs->gossip_prob > 0 ? cs->gossip_prob : 0.5;
    double bv = cs->current_values[br];
    for (int e = 0; e < graph->n_edges; e++) {
        if (!graph->edges[e].is_active) continue;
        int nb = -1;
        if (graph->edges[e].from_id == br) nb = graph->edges[e].to_id;
        else if (!graph->is_directed && graph->edges[e].to_id == br)
            nb = graph->edges[e].from_id;
        if (nb >= 0)
            cs->current_values[nb] = (1.0-g)*cs->current_values[nb]+g*bv;
    }
    cs->iteration++;
    cs->metrics.trajectory[cs->iteration] = disagreement(cs->current_values, n);
    return cs->iteration;
}


int consensus_step(ConsensusState* cs, AgentGraph* graph) {
    switch (cs->type) {
        case CONSENSUS_AVERAGE: return consensus_average_discrete(cs, graph);
        case CONSENSUS_MAX: return consensus_max_discrete(cs, graph);
        case CONSENSUS_MIN: return consensus_min_discrete(cs, graph);
        case CONSENSUS_WEIGHTED: return consensus_average_discrete(cs, graph);
        case CONSENSUS_RATIO: return consensus_ratio_discrete(cs, graph);
        case CONSENSUS_FINITE_TIME: return consensus_finite_time_discrete(cs, graph);
        case CONSENSUS_EVENT_TRIGGERED: return consensus_event_triggered(cs, graph);
        case CONSENSUS_GOSSIP: return consensus_gossip_pairwise(cs, graph);
        case CONSENSUS_PUSH_SUM: return consensus_push_sum_directed(cs, graph);
        default: return consensus_average_discrete(cs, graph);
    }
}

int consensus_run(ConsensusState* cs, AgentGraph* graph, int mi, double eps) {
    int n = graph->n_agents;
    cs->metrics.initial_disagreement = disagreement(cs->current_values, n);
    cs->metrics.trajectory[0] = cs->metrics.initial_disagreement;
    cs->epsilon = eps;
    for (int i = 1; i <= mi; i++) {
        consensus_step(cs, graph);
        if (disagreement(cs->current_values, n) < eps) {
            cs->metrics.converged = true; cs->metrics.iterations = i; break;
        }
    }
    consensus_compute_metrics(cs);
    return cs->iteration;
}

int consensus_run_until_convergence(ConsensusState* cs, AgentGraph* graph) {
    return consensus_run(cs, graph, cs->max_iterations, cs->epsilon);
}

double consensus_lyapunov_function(const ConsensusState* cs, const AgentGraph* g) {
    int n = g->n_agents;
    if (!g->laplacian) return 0.0;
    double V = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            V += 0.5 * cs->current_values[i] * g->laplacian[i][j] * cs->current_values[j];
    return V;
}

double consensus_disagreement_measure(const ConsensusState* cs) {
    double hi = cs->current_values[0], lo = cs->current_values[0];
    for (int i = 1; i < 256; i++) {
        if (cs->current_values[i] > hi) hi = cs->current_values[i];
        if (cs->current_values[i] < lo) lo = cs->current_values[i];
    }
    return hi - lo;
}

void consensus_compute_metrics(ConsensusState* cs) {
    int n = 16;
    cs->metrics.final_disagreement = cs->metrics.trajectory[cs->iteration];
    double s = 0.0;
    for (int i = 0; i < n; i++) s += cs->current_values[i];
    cs->metrics.final_avg = s / n;
    double vs = 0.0;
    for (int i = 0; i < n; i++) {
        double d = cs->current_values[i] - cs->metrics.final_avg; vs += d*d;
    }
    cs->metrics.final_variance = vs / n;
    if (cs->iteration > 5 && cs->metrics.initial_disagreement > 1e-15) {
        double rs = 0.0; int rc = 0;
        for (int k = 1; k < cs->iteration && k < 10000; k++) {
            double rk = cs->metrics.trajectory[k];
            double rkm1 = cs->metrics.trajectory[k-1];
            if (rk > 1e-15 && rkm1 > 1e-15) { rs += log(rk/rkm1); rc++; }
        }
        cs->metrics.convergence_rate = rc > 0 ? -rs/rc : 0.0;
    }
    if (cs->metrics.convergence_rate > 1e-10)
        cs->metrics.settling_time = log(cs->metrics.initial_disagreement/
            (cs->epsilon+1e-15)) / cs->metrics.convergence_rate;
}

bool consensus_has_converged(const ConsensusState* cs, double eps) {
    return cs->metrics.trajectory[cs->iteration] < eps;
}

double consensus_convergence_rate_bound(const AgentGraph* g, double step) {
    double l2 = g->lambda2 > 0 ? g->lambda2 : 0.01;
    double ln = g->lambda_max > 0 ? g->lambda_max : 10.0;
    return (step*l2) < (2.0-step*ln) ? (step*l2) : (2.0-step*ln);
}

void consensus_metropolis_weights(const AgentGraph* g, double* w) {
    int n = g->n_agents;
    double* dg = (double*)calloc(n, sizeof(double));
    for (int e = 0; e < g->n_edges; e++) {
        if (!g->edges[e].is_active) continue;
        dg[g->edges[e].from_id] += 1.0; dg[g->edges[e].to_id] += 1.0;
    }
    for (int i = 0; i < n; i++) {
        double rs = 0.0;
        for (int j = 0; j < n; j++) {
            if (i != j && is_nbr(g, i, j)) {
                double md = dg[i] > dg[j] ? dg[i] : dg[j];
                double wv = 1.0/(1.0+md); w[i*n+j]=wv; rs += wv;
            } else w[i*n+j] = 0.0;
        }
        w[i*n+i] = 1.0 - rs;
    }
    free(dg);
}

void consensus_max_degree_weights(const AgentGraph* g, double* w) {
    int n = g->n_agents; double md = 0.0;
    for (int i = 0; i < n; i++) {
        double di = 0.0;
        for (int e = 0; e < g->n_edges; e++) {
            if (!g->edges[e].is_active) continue;
            if (g->edges[e].from_id == i) di += 1.0;
            if (!g->is_directed && g->edges[e].to_id == i) di += 1.0;
        }
        if (di > md) md = di;
    }
    if (md < 1.0) md = 1.0;
    for (int i = 0; i < n; i++) {
        double rs = 0.0;
        for (int j = 0; j < n; j++) {
            if (i != j && is_nbr(g, i, j)) { w[i*n+j]=1.0/md; rs += 1.0/md; }
            else w[i*n+j] = 0.0;
        }
        w[i*n+i] = 1.0 - rs;
    }
}

void consensus_optimal_weights(const AgentGraph* g, double* w) {
    agent_graph_compute_spectral((AgentGraph*)g);
    double ao = 2.0 / (g->lambda2 + g->lambda_max + 1e-9);
    int n = g->n_agents;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) w[i*n+j] = 0.0;
        w[i*n+i] = 1.0;
    }
    for (int e = 0; e < g->n_edges; e++) {
        if (!g->edges[e].is_active) continue;
        int i = g->edges[e].from_id, j = g->edges[e].to_id;
        w[i*n+j] = ao; w[i*n+i] -= ao;
        if (!g->is_directed) { w[j*n+i] = ao; w[j*n+j] -= ao; }
    }
}

void consensus_local_degree_weights(const AgentGraph* g, double* w) {
    int n = g->n_agents;
    double* dg = (double*)calloc(n, sizeof(double));
    for (int e = 0; e < g->n_edges; e++) {
        if (!g->edges[e].is_active) continue;
        dg[g->edges[e].from_id] += 1.0; dg[g->edges[e].to_id] += 1.0;
    }
    for (int i = 0; i < n; i++) {
        double di = dg[i] > 0 ? dg[i] : 1.0, rs = 0.0;
        for (int j = 0; j < n; j++) {
            if (i != j && is_nbr(g, i, j)) {
                w[i*n+j] = 1.0/(di+1.0); rs += 1.0/(di+1.0);
            } else w[i*n+j] = 0.0;
        }
        w[i*n+i] = 1.0 - rs;
    }
    free(dg);
}

void consensus_print_state(const ConsensusState* cs) {
    printf("=== Consensus State [type=%d iter=%d] ===\n", cs->type, cs->iteration);
    printf("Values: ");
    for (int i = 0; i < 8; i++) printf("%.4f ", cs->current_values[i]);
    printf("\nDisagreement: %.6e\n", consensus_disagreement_measure(cs));
}

void consensus_print_metrics(const ConsensusState* cs) {
    printf("=== Consensus Metrics ===\n");
    printf("Converged: %s  Iterations: %d\n",
           cs->metrics.converged?"YES":"NO", cs->metrics.iterations);
    printf("Initial disagreement: %.6f  Final: %.6e\n",
           cs->metrics.initial_disagreement, cs->metrics.final_disagreement);
    printf("Rate: %.4f  Final avg: %.6f  Variance: %.6e  Settling: %.2f\n",
           cs->metrics.convergence_rate, cs->metrics.final_avg,
           cs->metrics.final_variance, cs->metrics.settling_time);
}
