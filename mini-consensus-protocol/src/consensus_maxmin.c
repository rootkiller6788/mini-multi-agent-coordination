/**
 * consensus_maxmin.c — Max-Consensus and Min-Consensus Implementation
 *
 * Implements maximum/minimum consensus protocols that converge in
 * finite time (at most graph diameter iterations).
 *
 * Also includes: graph diameter computation, eccentricity, distributed
 * median/quantile/range computation, clock synchronization, and
 * leader election.
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#include "consensus_maxmin.h"
#include "consensus_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef INFINITY
#define INFINITY (1.0/0.0)
#endif

/* =====================================================================
 * Internal helper: check if two vectors are equal within tolerance
 * ===================================================================== */

static int vec_equal(const double *a, const double *b, size_t n, double tol)
{
    for (size_t i = 0; i < n; i++) {
        if (fabs(a[i] - b[i]) > tol) return 0;
    }
    return 1;
}

/* =====================================================================
 * L2 Core Concepts — Max/Min consensus
 * ===================================================================== */

int consensus_max_step(double *x, size_t n, const consensus_graph *g)
{
    if (!x || !g || n == 0) return -1;

    double *x_old = calloc(n, sizeof(double));
    if (!x_old) return -1;
    memcpy(x_old, x, n * sizeof(double));

    for (size_t i = 0; i < n; i++) {
        double max_val = x_old[i];  /* Self included */
        for (size_t j = 0; j < n; j++) {
            if (g->A[i * n + j] > 0.0) {
                if (x_old[j] > max_val) max_val = x_old[j];
            }
        }
        x[i] = max_val;
    }

    free(x_old);
    return 0;
}

int consensus_min_step(double *x, size_t n, const consensus_graph *g)
{
    if (!x || !g || n == 0) return -1;

    double *x_old = calloc(n, sizeof(double));
    if (!x_old) return -1;
    memcpy(x_old, x, n * sizeof(double));

    for (size_t i = 0; i < n; i++) {
        double min_val = x_old[i];
        for (size_t j = 0; j < n; j++) {
            if (g->A[i * n + j] > 0.0) {
                if (x_old[j] < min_val) min_val = x_old[j];
            }
        }
        x[i] = min_val;
    }

    free(x_old);
    return 0;
}

int consensus_max_simulate(consensus_system *sys, size_t max_iters)
{
    if (!sys || max_iters == 0) return -1;
    size_t n = sys->n;

    double *x = calloc(n, sizeof(double));
    if (!x) return -1;
    for (size_t i = 0; i < n; i++) x[i] = sys->agents[i].state;

    size_t iter;
    for (iter = 0; iter < max_iters; iter++) {
        double *prev = calloc(n, sizeof(double));
        if (!prev) { free(x); return -1; }
        memcpy(prev, x, n * sizeof(double));

        consensus_max_step(x, n, &sys->graph);

        /* Check if converged (no state changes) */
        int changed = 0;
        for (size_t i = 0; i < n; i++) {
            if (fabs(x[i] - prev[i]) > 1e-15) { changed = 1; break; }
        }
        free(prev);

        if (!changed) break;
    }

    for (size_t i = 0; i < n; i++) sys->agents[i].state = x[i];
    sys->protocol.iterations_taken = iter;
    sys->protocol.final_consensus_value = x[0];  /* All agree */

    free(x);
    return (int)iter;
}

int consensus_min_simulate(consensus_system *sys, size_t max_iters)
{
    if (!sys || max_iters == 0) return -1;
    size_t n = sys->n;

    double *x = calloc(n, sizeof(double));
    if (!x) return -1;
    for (size_t i = 0; i < n; i++) x[i] = sys->agents[i].state;

    size_t iter;
    for (iter = 0; iter < max_iters; iter++) {
        double *prev = calloc(n, sizeof(double));
        if (!prev) { free(x); return -1; }
        memcpy(prev, x, n * sizeof(double));

        consensus_min_step(x, n, &sys->graph);

        int changed = 0;
        for (size_t i = 0; i < n; i++) {
            if (fabs(x[i] - prev[i]) > 1e-15) { changed = 1; break; }
        }
        free(prev);

        if (!changed) break;
    }

    for (size_t i = 0; i < n; i++) sys->agents[i].state = x[i];
    sys->protocol.iterations_taken = iter;
    sys->protocol.final_consensus_value = x[0];

    free(x);
    return (int)iter;
}

/* =====================================================================
 * L3 Mathematical Structures — Graph diameter and eccentricity
 * ===================================================================== */

int consensus_graph_diameter(const consensus_graph *g, size_t *diameter)
{
    if (!g || !diameter) return -1;
    size_t n = g->n;
    if (n == 0) return -1;

    /* Floyd-Warshall all-pairs shortest paths */
    /* Initialize distances */
    double *dist = calloc(n * n, sizeof(double));
    if (!dist) return -1;

    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            if (i == j) {
                dist[i * n + j] = 0.0;
            } else if (g->A[i * n + j] > 0.0) {
                dist[i * n + j] = 1.0;
            } else {
                dist[i * n + j] = INFINITY;
            }
        }
    }

    for (size_t k = 0; k < n; k++) {
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                double through_k = dist[i * n + k] + dist[k * n + j];
                if (through_k < dist[i * n + j]) {
                    dist[i * n + j] = through_k;
                }
            }
        }
    }

    /* Diameter = max distance */
    double max_dist = 0.0;
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            if (dist[i * n + j] > max_dist && dist[i * n + j] < INFINITY / 2.0) {
                max_dist = dist[i * n + j];
            }
        }
    }

    if (max_dist >= INFINITY / 2.0) {
        free(dist);
        return -1;  /* Disconnected graph */
    }

    *diameter = (size_t)max_dist;
    free(dist);
    return 0;
}

int consensus_graph_eccentricity(const consensus_graph *g,
                                  size_t *eccentricity, size_t *radius)
{
    if (!g || !eccentricity || !radius) return -1;
    size_t n = g->n;

    /* Compute all-pairs shortest paths */
    double *dist = calloc(n * n, sizeof(double));
    if (!dist) return -1;

    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            if (i == j) {
                dist[i * n + j] = 0.0;
            } else if (g->A[i * n + j] > 0.0) {
                dist[i * n + j] = 1.0;
            } else {
                dist[i * n + j] = INFINITY;
            }
        }
    }

    for (size_t k = 0; k < n; k++) {
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                double through_k = dist[i * n + k] + dist[k * n + j];
                if (through_k < dist[i * n + j]) {
                    dist[i * n + j] = through_k;
                }
            }
        }
    }

    /* Eccentricity of each vertex */
    size_t min_ecc = (size_t)-1;
    for (size_t i = 0; i < n; i++) {
        double max_dist = 0.0;
        for (size_t j = 0; j < n; j++) {
            if (dist[i * n + j] > max_dist && dist[i * n + j] < INFINITY / 2.0) {
                max_dist = dist[i * n + j];
            }
        }
        eccentricity[i] = (size_t)max_dist;
        if (eccentricity[i] < min_ecc) min_ecc = eccentricity[i];
    }
    *radius = min_ecc;

    free(dist);
    return 0;
}

/* =====================================================================
 * L5 Algorithms — Order statistics via max-min
 * ===================================================================== */

int consensus_median(double *states, size_t n,
                      const consensus_graph *g, size_t max_iters)
{
    if (!states || !g || n == 0) return -1;

    /* Distributed median via iterative max-min filtering */
    /* Maintain two variables: upper bound (initially max) and lower bound (initially min) */

    double *upper = calloc(n, sizeof(double));
    double *lower = calloc(n, sizeof(double));
    if (!upper || !lower) { free(upper); free(lower); return -1; }

    for (size_t i = 0; i < n; i++) {
        upper[i] = states[i];
        lower[i] = states[i];
    }

    /* Initialize: upper = max-consensus, lower = min-consensus */
    for (size_t iter = 0; iter < n; iter++) {
        consensus_max_step(upper, n, g);
        consensus_min_step(lower, n, g);
    }

    /* Iteratively narrow the interval [lower, upper] */
    size_t iter;
    for (iter = 0; iter < max_iters; iter++) {
        double *mid = calloc(n, sizeof(double));
        if (!mid) break;
        for (size_t i = 0; i < n; i++) {
            mid[i] = (upper[i] + lower[i]) / 2.0;
        }

        /* Count how many agents have initial value <= mid */
        /* (In distributed setting this requires a sum-consensus, approximated here) */
        double width = upper[0] - lower[0];
        if (width < 1e-10) {
            free(mid);
            break;
        }

        /* Simple bisection: move bounds based on rank */
        double median_approx = mid[0];
        int count_below = 0;
        for (size_t i = 0; i < n; i++) {
            /* Use initial states stored in the consensus system */
            if (states[i] <= median_approx) count_below++;
        }

        /* If count_below > n/2, median is below current mid, update upper bound */
        /* Else update lower bound */
        if (count_below > (int)n / 2) {
            for (size_t i = 0; i < n; i++) upper[i] = median_approx;
        } else {
            for (size_t i = 0; i < n; i++) lower[i] = median_approx;
        }

        /* Propagate new bounds via consensus */
        consensus_max_step(upper, n, g);
        consensus_min_step(lower, n, g);

        free(mid);
    }

    /* Result = midpoint of final bounds */
    for (size_t i = 0; i < n; i++) {
        states[i] = (upper[i] + lower[i]) / 2.0;
    }

    free(upper); free(lower);
    return (int)iter;
}

int consensus_quantile(double *states, size_t n,
                        const consensus_graph *g, double q, size_t max_iters)
{
    if (!states || !g || n == 0 || q < 0.0 || q > 1.0) return -1;

    /* Target rank */
    size_t target_rank = (size_t)(q * (double)(n - 1));
    if (target_rank >= n) target_rank = n - 1;

    double *upper = calloc(n, sizeof(double));
    double *lower = calloc(n, sizeof(double));
    if (!upper || !lower) { free(upper); free(lower); return -1; }

    for (size_t i = 0; i < n; i++) {
        upper[i] = states[i];
        lower[i] = states[i];
    }
    for (size_t iter = 0; iter < n; iter++) {
        consensus_max_step(upper, n, g);
        consensus_min_step(lower, n, g);
    }

    size_t iter;
    for (iter = 0; iter < max_iters; iter++) {
        double mid_val = (upper[0] + lower[0]) / 2.0;
        if (fabs(upper[0] - lower[0]) < 1e-10) break;

        /* Copy original states for ranking (would need distributed sum in practice) */
        int count_below = 0;

        /* Use the initial values stored to count */
        /* Note: this is a simplification; true distributed quantile needs sum consensus */
        for (size_t i = 0; i < n; i++) {
            if (states[i] <= mid_val) count_below++;
        }

        if ((size_t)count_below > target_rank) {
            for (size_t i = 0; i < n; i++) upper[i] = mid_val;
        } else {
            for (size_t i = 0; i < n; i++) lower[i] = mid_val;
        }

        consensus_max_step(upper, n, g);
        consensus_min_step(lower, n, g);
    }

    for (size_t i = 0; i < n; i++) {
        states[i] = (upper[i] + lower[i]) / 2.0;
    }

    free(upper); free(lower);
    return (int)iter;
}

int consensus_range(double *states, double *range_out,
                     size_t n, const consensus_graph *g)
{
    if (!states || !range_out || !g || n == 0) return -1;

    double *max_states = calloc(n, sizeof(double));
    double *min_states = calloc(n, sizeof(double));
    if (!max_states || !min_states) {
        free(max_states); free(min_states);
        return -1;
    }

    memcpy(max_states, states, n * sizeof(double));
    memcpy(min_states, states, n * sizeof(double));

    /* Propagate max and min */
    for (size_t iter = 0; iter < n; iter++) {
        consensus_max_step(max_states, n, g);
        consensus_min_step(min_states, n, g);
    }

    *range_out = max_states[0] - min_states[0];

    free(max_states); free(min_states);
    return 0;
}

/* =====================================================================
 * L7 Applications — Clock synchronization and leader election
 * ===================================================================== */

int consensus_clock_sync(double *clocks, const double *drift_rate,
                          size_t n, const consensus_graph *g,
                          double interval)
{
    if (!clocks || !drift_rate || !g || n == 0) return -1;

    /* Apply clock drift */
    for (size_t i = 0; i < n; i++) {
        clocks[i] += drift_rate[i] * interval;
    }

    /* Max-consensus to synchronize to fastest clock */
    for (size_t iter = 0; iter < n; iter++) {
        consensus_max_step(clocks, n, g);
    }

    return 0;
}

int consensus_leader_election(double *ids, size_t n,
                               const consensus_graph *g, double *leader_id)
{
    if (!ids || !g || !leader_id || n == 0) return -1;

    /* Max-consensus on IDs: the maximum ID becomes the leader */
    for (size_t iter = 0; iter < n; iter++) {
        consensus_max_step(ids, n, g);
    }

    *leader_id = ids[0];  /* All agents now have the maximum ID */
    return 0;
}