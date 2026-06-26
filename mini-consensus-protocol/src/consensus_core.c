/**
 * consensus_core.c — Core Consensus Protocol Implementation
 *
 * Implements graph operations, Laplacian computation, spectral analysis,
 * and convergence verification for multi-agent consensus protocols.
 *
 * Knowledge coverage:
 *   L1: consensus_graph, consensus_agent, consensus_protocol,
 *       consensus_laplacian_eigen, consensus_metrics, consensus_system
 *   L2: Graph initialization, edge operations, Laplacian, connectivity
 *   L3: Eigenvalue computation (QR algorithm), Rayleigh quotient, averaging
 *   L4: Convergence condition verification, Perron matrix, invariance
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#include "consensus_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define CONSENSUS_EPS 1e-12

/* =====================================================================
 * Internal helpers
 * ===================================================================== */

/** Swap two double values. */
static void swap_double(double *a, double *b)
{
    double t = *a; *a = *b; *b = t;
}

/** Safe allocation with zero check. */
static void *safe_calloc(size_t nmemb, size_t size)
{
    if (nmemb == 0 || size == 0) return NULL;
    return calloc(nmemb, size);
}

/** Dot product of two vectors of length n. */
static double dot_product(const double *a, const double *b, size_t n)
{
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) sum += a[i] * b[i];
    return sum;
}

/** Compute L2 norm of vector. */
static double vector_norm(const double *v, size_t n)
{
    return sqrt(dot_product(v, v, n));
}

/** Matrix-vector multiply: y = alpha * A * x + beta * y (row-major A). */
static void matvec_rowmajor(const double *A, const double *x,
                             double *y, size_t n, double alpha, double beta)
{
    for (size_t i = 0; i < n; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n; j++) {
            sum += A[i * n + j] * x[j];
        }
        y[i] = alpha * sum + beta * y[i];
    }
}

/** Copy vector src to dst of length n. */
static void vec_copy(const double *src, double *dst, size_t n)
{
    if (src != dst) memcpy(dst, src, n * sizeof(double));
}

/* =====================================================================
 * Memory management
 * ===================================================================== */

consensus_graph *consensus_graph_alloc(size_t n, int directed)
{
    if (n == 0) return NULL;
    consensus_graph *g = calloc(1, sizeof(*g));
    if (!g) return NULL;
    if (consensus_graph_init(g, n, directed) != 0) {
        free(g);
        return NULL;
    }
    return g;
}

consensus_agent *consensus_agents_alloc(size_t n)
{
    if (n == 0) return NULL;
    consensus_agent *agents = calloc(n, sizeof(*agents));
    if (!agents) return NULL;
    for (size_t i = 0; i < n; i++) {
        agents[i].id = i;
        agents[i].state = 0.0;
        agents[i].initial_state = 0.0;
    }
    return agents;
}

consensus_laplacian_eigen *consensus_laplacian_eigen_alloc(size_t n)
{
    if (n == 0) return NULL;
    consensus_laplacian_eigen *eig = calloc(1, sizeof(*eig));
    if (!eig) return NULL;
    eig->n = n;
    eig->eigenvalues  = calloc(n, sizeof(double));
    eig->eigenvectors = calloc(n * n, sizeof(double));
    if (!eig->eigenvalues || !eig->eigenvectors) {
        consensus_laplacian_eigen_free(eig);
        return NULL;
    }
    return eig;
}

consensus_system *consensus_system_alloc(size_t n, int directed)
{
    if (n == 0) return NULL;
    consensus_system *sys = calloc(1, sizeof(*sys));
    if (!sys) return NULL;
    sys->n = n;
    if (consensus_graph_init(&sys->graph, n, directed) != 0) {
        free(sys);
        return NULL;
    }
    sys->agents = consensus_agents_alloc(n);
    if (!sys->agents) {
        consensus_graph_free(&sys->graph);
        free(sys);
        return NULL;
    }
    sys->protocol.convergence_threshold = 1e-6;
    sys->protocol.max_iterations = 10000;
    sys->protocol.step_size = 0.01;
    return sys;
}

void consensus_graph_free(consensus_graph *g)
{
    if (!g) return;
    free(g->A);
    free(g->L);
    free(g->D);
    g->A = NULL; g->L = NULL; g->D = NULL;
    g->n = 0;
}

void consensus_agents_free(consensus_agent *agents, size_t n)
{
    if (!agents) return;
    for (size_t i = 0; i < n; i++) {
        free(agents[i].neighbors);
        free(agents[i].weights);
    }
    free(agents);
}

void consensus_laplacian_eigen_free(consensus_laplacian_eigen *eig)
{
    if (!eig) return;
    free(eig->eigenvalues);
    free(eig->eigenvectors);
    free(eig);
}

void consensus_system_free(consensus_system *sys)
{
    if (!sys) return;
    consensus_graph_free(&sys->graph);
    consensus_agents_free(sys->agents, sys->n);
    free(sys->eigen.eigenvalues);
    free(sys->eigen.eigenvectors);
    if (sys->state_history) {
        for (size_t i = 0; i < sys->history_len; i++) {
            free(sys->state_history[i]);
        }
        free(sys->state_history);
    }
    free(sys);
}

/* =====================================================================
 * L2 Core Concepts — Graph operations
 * ===================================================================== */

int consensus_graph_init(consensus_graph *g, size_t n, int directed)
{
    if (!g || n == 0) return -1;
    g->n = n;
    g->directed = directed;
    g->lambda2 = 0.0;
    g->A = calloc(n * n, sizeof(double));
    g->L = calloc(n * n, sizeof(double));
    g->D = calloc(n, sizeof(double));
    if (!g->A || !g->L || !g->D) {
        consensus_graph_free(g);
        return -1;
    }
    return 0;
}

int consensus_graph_add_edge(consensus_graph *g, size_t i, size_t j, double weight)
{
    if (!g || i >= g->n || j >= g->n || weight <= 0.0) return -1;
    size_t n = g->n;
    g->A[i * n + j] = weight;
    if (!g->directed) {
        g->A[j * n + i] = weight;
    }
    return 0;
}

int consensus_graph_update_laplacian(consensus_graph *g)
{
    if (!g) return -1;
    size_t n = g->n;

    /* Compute degree matrix */
    for (size_t i = 0; i < n; i++) {
        double di = 0.0;
        for (size_t j = 0; j < n; j++) {
            di += g->A[i * n + j];
        }
        g->D[i] = di;
    }

    /* L = D - A */
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            if (i == j) {
                g->L[i * n + j] = g->D[i] - g->A[i * n + j];
            } else {
                g->L[i * n + j] = -g->A[i * n + j];
            }
        }
    }

    return 0;
}

int consensus_graph_is_connected(const consensus_graph *g)
{
    if (!g || g->n == 0) return -1;
    if (g->n == 1) return 1;

    size_t n = g->n;

    /* BFS from vertex 0 */
    int *visited = calloc(n, sizeof(int));
    size_t *queue = calloc(n, sizeof(size_t));
    if (!visited || !queue) {
        free(visited);
        free(queue);
        return -1;
    }

    size_t head = 0, tail = 0;
    queue[tail++] = 0;
    visited[0] = 1;

    while (head < tail) {
        size_t v = queue[head++];
        for (size_t u = 0; u < n; u++) {
            if (!visited[u] && g->A[v * n + u] > CONSENSUS_EPS) {
                visited[u] = 1;
                queue[tail++] = u;
            }
        }
    }

    int connected = 1;
    for (size_t i = 0; i < n; i++) {
        if (!visited[i]) { connected = 0; break; }
    }

    free(visited);
    free(queue);
    return connected;
}

int consensus_graph_degree(const consensus_graph *g, size_t i)
{
    if (!g || i >= g->n) return -1;
    double di = 0.0;
    for (size_t j = 0; j < g->n; j++) {
        if (g->A[i * g->n + j] > CONSENSUS_EPS) di += 1.0;
    }
    return (int)di;
}

int consensus_graph_max_degree(const consensus_graph *g)
{
    if (!g) return -1;
    int max_deg = 0;
    for (size_t i = 0; i < g->n; i++) {
        int di = consensus_graph_degree(g, i);
        if (di > max_deg) max_deg = di;
    }
    return max_deg;
}

/* =====================================================================
 * L3 Mathematical Structures — Laplacian spectral analysis
 * ===================================================================== */

/**
 * Jacobi eigenvalue algorithm for real symmetric matrices.
 *
 * Repeatedly applies Jacobi rotations to zero out the largest
 * off-diagonal element. Converges to diagonal form with eigenvalues
 * on the diagonal and eigenvectors accumulated in the rotation matrix.
 *
 * This is simpler and more robust than QR for small to medium matrices,
 * and guarantees correctness for symmetric PSD matrices like Laplacians.
 *
 * Reference: Golub & Van Loan "Matrix Computations" 4th ed., Sec 8.4.
 */
static int jacobi_eigen(double *A, size_t n, double *eigenvalues,
                         double *eigenvectors, size_t max_sweeps)
{
    if (n == 0) return -1;

    /* Initialize eigenvectors to identity */
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            eigenvectors[i * n + j] = (i == j) ? 1.0 : 0.0;
        }
    }

    if (n == 1) {
        eigenvalues[0] = A[0];
        return 0;
    }

    double *work = calloc(n * n, sizeof(double));
    if (!work) return -1;
    memcpy(work, A, n * n * sizeof(double));

    for (size_t sweep = 0; sweep < max_sweeps; sweep++) {
        /* Find largest off-diagonal element */
        double max_off = 0.0;
        size_t p = 0, q = 1;
        for (size_t i = 0; i < n; i++) {
            for (size_t j = i + 1; j < n; j++) {
                double val = fabs(work[i * n + j]);
                if (val > max_off) {
                    max_off = val;
                    p = i;
                    q = j;
                }
            }
        }

        if (max_off < 1e-12) break;  /* Converged */

        /* Compute Jacobi rotation to zero out A[p][q] */
        double app = work[p * n + p];
        double aqq = work[q * n + q];
        double apq = work[p * n + q];
        double theta = (aqq - app) / (2.0 * apq);
        double t;
        if (theta >= 0) {
            t = 1.0 / (theta + sqrt(1.0 + theta * theta));
        } else {
            t = -1.0 / (-theta + sqrt(1.0 + theta * theta));
        }
        double c = 1.0 / sqrt(1.0 + t * t);
        double s = t * c;

        /* Apply rotation: A = J^T * A * J */
        /* Update rows and columns p and q */
        for (size_t i = 0; i < n; i++) {
            if (i != p && i != q) {
                double aip = work[i * n + p];
                double aiq = work[i * n + q];
                work[i * n + p] = c * aip - s * aiq;
                work[p * n + i] = work[i * n + p];  /* Symmetry */
                work[i * n + q] = s * aip + c * aiq;
                work[q * n + i] = work[i * n + q];  /* Symmetry */
            }
        }
        work[p * n + p] = c * c * app + s * s * aqq - 2.0 * s * c * apq;
        work[q * n + q] = s * s * app + c * c * aqq + 2.0 * s * c * apq;
        work[p * n + q] = 0.0;
        work[q * n + p] = 0.0;

        /* Accumulate eigenvectors: V = V * J */
        for (size_t i = 0; i < n; i++) {
            double vip = eigenvectors[i * n + p];
            double viq = eigenvectors[i * n + q];
            eigenvectors[i * n + p] = c * vip - s * viq;
            eigenvectors[i * n + q] = s * vip + c * viq;
        }
    }

    /* Extract eigenvalues from diagonal */
    for (size_t i = 0; i < n; i++) {
        eigenvalues[i] = work[i * n + i];
    }

    /* Sort eigenvalues in ascending order */
    for (size_t i = 0; i < n - 1; i++) {
        size_t min_idx = i;
        for (size_t j = i + 1; j < n; j++) {
            if (eigenvalues[j] < eigenvalues[min_idx]) min_idx = j;
        }
        if (min_idx != i) {
            swap_double(&eigenvalues[i], &eigenvalues[min_idx]);
            /* Swap corresponding eigenvectors */
            for (size_t k = 0; k < n; k++) {
                swap_double(&eigenvectors[k * n + i],
                            &eigenvectors[k * n + min_idx]);
            }
        }
    }

    free(work);
    return 0;
}

int consensus_laplacian_eigen_compute(consensus_laplacian_eigen *eig,
                                       const consensus_graph *g)
{
    if (!eig || !g || eig->n != g->n) return -1;
    size_t n = g->n;

    if (n == 0) return -1;

    /* For n=1: single eigenvalue 0, eigenvector [1] */
    if (n == 1) {
        eig->eigenvalues[0] = 0.0;
        eig->eigenvectors[0] = 1.0;
        eig->algebraic_connectivity = 0.0;
        eig->eigenratio = 0.0;
        return 0;
    }

    /* Use Jacobi eigenvalue algorithm for symmetric Laplacian */
    double *work = calloc(n * n, sizeof(double));
    if (!work) return -1;

    /* Copy Laplacian (symmetric) */
    for (size_t i = 0; i < n * n; i++) work[i] = g->L[i];

    /* Compute eigenvalues and eigenvectors via Jacobi method */
    if (jacobi_eigen(work, n, eig->eigenvalues, eig->eigenvectors, 100) != 0) {
        free(work);
        return -1;
    }

    /* Clamp near-zero eigenvalue to exactly 0 (Laplacian property: L*1 = 0) */
    for (size_t i = 0; i < n; i++) {
        if (fabs(eig->eigenvalues[i]) < 1e-10) {
            eig->eigenvalues[i] = 0.0;
        }
    }

    /* Re-sort after clamping */
    for (size_t i = 0; i < n - 1; i++) {
        size_t min_idx = i;
        for (size_t j = i + 1; j < n; j++) {
            if (eig->eigenvalues[j] < eig->eigenvalues[min_idx]) min_idx = j;
        }
        if (min_idx != i) {
            swap_double(&eig->eigenvalues[i], &eig->eigenvalues[min_idx]);
            for (size_t k = 0; k < n; k++) {
                swap_double(&eig->eigenvectors[k * n + i],
                            &eig->eigenvectors[k * n + min_idx]);
            }
        }
    }

    /* Extract algebraic connectivity */
    if (n > 1) {
        eig->algebraic_connectivity = eig->eigenvalues[1];  /* lambda_2 */
        if (fabs(eig->algebraic_connectivity) > CONSENSUS_EPS) {
            eig->eigenratio = eig->eigenvalues[n - 1] / eig->algebraic_connectivity;
        } else {
            eig->eigenratio = INFINITY;
        }
    }

    free(work);
    return 0;
}

double consensus_rayleigh_quotient(const consensus_graph *g,
                                    const double *x, size_t n)
{
    if (!g || !x || n == 0 || n != g->n) return NAN;

    double result = 0.0;
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            result += x[i] * g->L[i * n + j] * x[j];
        }
    }
    return result;
}

double consensus_average(const double *x, size_t n)
{
    if (!x || n == 0) return NAN;
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) sum += x[i];
    return sum / (double)n;
}

int consensus_degree_matrix(consensus_graph *g)
{
    if (!g) return -1;
    for (size_t i = 0; i < g->n; i++) {
        double di = 0.0;
        for (size_t j = 0; j < g->n; j++) {
            di += g->A[i * g->n + j];
        }
        g->D[i] = di;
    }
    return 0;
}

/* =====================================================================
 * L4 Fundamental Laws — Convergence theorems
 * ===================================================================== */

int consensus_check_convergence_condition(const consensus_graph *g,
                                           const consensus_protocol *protocol)
{
    if (!g || !protocol) return 0;

    /* Condition 1: Graph must be connected */
    int connected = consensus_graph_is_connected(g);
    if (connected <= 0) return 0;

    /* Condition 2: Eigenvalue analysis */
    consensus_laplacian_eigen *eig = consensus_laplacian_eigen_alloc(g->n);
    if (!eig) return 0;
    if (consensus_laplacian_eigen_compute(eig, g) != 0) {
        consensus_laplacian_eigen_free(eig);
        return 0;
    }

    int ok = 1;

    /* lambda_1 should be approximately 0 */
    if (fabs(eig->eigenvalues[0]) > CONSENSUS_EPS * 1000.0) ok = 0;

    /* lambda_2 should be positive (algebraic connectivity) */
    if (g->n > 1 && eig->eigenvalues[1] <= CONSENSUS_EPS) ok = 0;

    /* All eigenvalues should be non-negative */
    for (size_t i = 0; i < g->n; i++) {
        if (eig->eigenvalues[i] < -CONSENSUS_EPS * 100.0) ok = 0;
    }

    /* Condition 3: Step size for discrete time */
    if (protocol->time_domain == CONSENSUS_DISCRETE) {
        double lambda_max = eig->eigenvalues[g->n - 1];
        if (protocol->step_size <= 0 || protocol->step_size >= 2.0 / lambda_max) {
            ok = 0;
        }
    }

    consensus_laplacian_eigen_free(eig);
    return ok;
}

int consensus_perron_matrix(double *P, const consensus_graph *g, double epsilon)
{
    if (!P || !g || epsilon <= 0.0) return -1;
    size_t n = g->n;

    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            if (i == j) {
                P[i * n + j] = 1.0 - epsilon * g->L[i * n + j];
            } else {
                P[i * n + j] = -epsilon * g->L[i * n + j];
            }
        }
    }
    return 0;
}

double consensus_verify_average_invariance(const consensus_graph *g)
{
    if (!g) return -1.0;
    size_t n = g->n;

    double max_deviation = 0.0;
    for (size_t j = 0; j < n; j++) {
        double col_sum = 0.0;
        for (size_t i = 0; i < n; i++) {
            col_sum += g->L[i * n + j];  /* 1^T * L */
        }
        if (fabs(col_sum) > max_deviation) {
            max_deviation = fabs(col_sum);
        }
    }
    return max_deviation;
}

double consensus_estimate_convergence_rate(const consensus_graph *g,
                                            const consensus_protocol *protocol)
{
    if (!g || !protocol) return -1.0;

    consensus_laplacian_eigen *eig = consensus_laplacian_eigen_alloc(g->n);
    if (!eig) return -1.0;
    if (consensus_laplacian_eigen_compute(eig, g) != 0) {
        consensus_laplacian_eigen_free(eig);
        return -1.0;
    }

    double rate;
    if (g->n <= 1) {
        rate = INFINITY;
    } else if (protocol->time_domain == CONSENSUS_CONTINUOUS) {
        rate = eig->algebraic_connectivity;  /* lambda_2 */
    } else {
        /* Discrete: SLEM = max(|1 - epsilon*lambda_2|, |1 - epsilon*lambda_N|) */
        double lambda_N = eig->eigenvalues[g->n - 1];
        double eps = protocol->step_size;
        double mu2 = fabs(1.0 - eps * eig->algebraic_connectivity);
        double muN = fabs(1.0 - eps * lambda_N);
        double mu = (mu2 > muN) ? mu2 : muN;
        rate = -log(mu);  /* Asymptotic convergence exponent */
    }

    consensus_laplacian_eigen_free(eig);
    return rate;
}

/* =====================================================================
 * Graph topology generators
 * ===================================================================== */

int consensus_graph_complete(consensus_graph *g)
{
    if (!g) return -1;
    size_t n = g->n;
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            if (i != j) {
                g->A[i * n + j] = 1.0;
            }
        }
    }
    return consensus_graph_update_laplacian(g);
}

int consensus_graph_cycle(consensus_graph *g)
{
    if (!g) return -1;
    size_t n = g->n;
    if (n < 3) return -1;
    for (size_t i = 0; i < n; i++) {
        size_t j = (i + 1) % n;
        g->A[i * n + j] = 1.0;
        g->A[j * n + i] = 1.0;
    }
    return consensus_graph_update_laplacian(g);
}

int consensus_graph_path(consensus_graph *g)
{
    if (!g) return -1;
    size_t n = g->n;
    for (size_t i = 0; i < n - 1; i++) {
        g->A[i * n + (i + 1)] = 1.0;
        g->A[(i + 1) * n + i] = 1.0;
    }
    return consensus_graph_update_laplacian(g);
}

int consensus_graph_star(consensus_graph *g)
{
    if (!g) return -1;
    size_t n = g->n;
    if (n < 2) return -1;
    for (size_t i = 1; i < n; i++) {
        g->A[0 * n + i] = 1.0;
        g->A[i * n + 0] = 1.0;
    }
    return consensus_graph_update_laplacian(g);
}

int consensus_graph_random_geometric(consensus_graph *g, double radius)
{
    if (!g || radius <= 0) return -1;
    size_t n = g->n;

    /* Generate random positions in [0,1]^2 */
    double *posx = calloc(n, sizeof(double));
    double *posy = calloc(n, sizeof(double));
    if (!posx || !posy) { free(posx); free(posy); return -1; }

    for (size_t i = 0; i < n; i++) {
        posx[i] = ((double)rand()) / RAND_MAX;
        posy[i] = ((double)rand()) / RAND_MAX;
    }

    /* Connect nodes within radius */
    double r2 = radius * radius;
    for (size_t i = 0; i < n; i++) {
        for (size_t j = i + 1; j < n; j++) {
            double dx = posx[i] - posx[j];
            double dy = posy[i] - posy[j];
            if (dx * dx + dy * dy <= r2) {
                g->A[i * n + j] = 1.0;
                g->A[j * n + i] = 1.0;
            }
        }
    }

    free(posx);
    free(posy);
    return consensus_graph_update_laplacian(g);
}