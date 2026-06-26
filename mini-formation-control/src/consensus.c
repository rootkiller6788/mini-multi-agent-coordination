/**
 * @file consensus.c
 * @brief Consensus protocol implementations for multi-agent coordination.
 * Knowledge Coverage: L2 Core Concepts, L5 Algorithms
 *
 * References:
 * - Olfati-Saber & Murray (2004) "Consensus problems in networks"
 * - Ren & Beard (2008) Distributed Consensus in Multi-vehicle Cooperative Control
 * - Mesbahi & Egerstedt (2010) Graph Theoretic Methods in Multiagent Networks
 */

#include "formation_types.h"
#include "consensus.h"
#include <string.h>
#include <stdio.h>
#include <math.h>

/* Continuous-time first-order consensus: x_dot = -L x.
 * Solved via forward Euler integration.
 * Convergence: O(e^{-lambda_2 t}) where lambda_2 = algebraic connectivity. */
void consensus_continuous_first_order(const FormationGraph *g,
    const double x0[], double t_max, double dt, double result[])
{
    int i, j, n;
    double x[FORM_MAX_AGENTS], x_dot[FORM_MAX_AGENTS];
    if (!g || !x0 || !result || g->num_agents <= 0) return;
    n = g->num_agents;
    for (i = 0; i < n; i++) x[i] = x0[i];
    double t;
    for (t = 0.0; t < t_max; t += dt) {
        /* Compute x_dot = -L x */
        for (i = 0; i < n; i++) {
            x_dot[i] = 0.0;
            for (j = 0; j < n; j++) {
                x_dot[i] -= g->laplacian[i][j] * x[j];
            }
        }
        /* Euler step */
        for (i = 0; i < n; i++) x[i] += x_dot[i] * dt;
    }
    for (i = 0; i < n; i++) result[i] = x[i];
}

/* Discrete-time consensus: x[k+1] = (I - epsilon L) x[k].
 * Perron matrix P = I - epsilon L.
 * Convergence condition: 0 < epsilon < 2 / lambda_n. */
void consensus_discrete_iteration(const FormationGraph *g,
    const double x0[], double epsilon, int max_steps, double result[])
{
    int i, j, n, step;
    double x_new[FORM_MAX_AGENTS];
    if (!g || !x0 || !result || g->num_agents <= 0) return;
    n = g->num_agents;
    for (i = 0; i < n; i++) result[i] = x0[i];
    for (step = 0; step < max_steps; step++) {
        for (i = 0; i < n; i++) {
            x_new[i] = result[i];
            for (j = 0; j < n; j++) {
                x_new[i] -= epsilon * g->laplacian[i][j] * result[j];
            }
        }
        /* Check convergence: max diff between iterations */
        double max_diff = 0.0;
        for (i = 0; i < n; i++) {
            double diff = fabs(x_new[i] - result[i]);
            if (diff > max_diff) max_diff = diff;
        }
        for (i = 0; i < n; i++) result[i] = x_new[i];
        if (max_diff < FORM_EPS) break;
    }
}

/* Second-order consensus: p_dot=v, v_dot=-L p - gamma L v.
 * Ren (2007): convergence requires spanning tree and gamma > gamma_c. */
void consensus_second_order(const FormationGraph *g,
    const double p0[], const double v0[],
    double gamma, double t_max, double dt,
    double p_result[], double v_result[])
{
    int i, j, n;
    double p[FORM_MAX_AGENTS], v[FORM_MAX_AGENTS];
    double p_dot[FORM_MAX_AGENTS], v_dot[FORM_MAX_AGENTS];
    if (!g || !p0 || !v0 || !p_result || !v_result || g->num_agents <= 0) return;
    n = g->num_agents;
    for (i = 0; i < n; i++) { p[i] = p0[i]; v[i] = v0[i]; }
    double t;
    for (t = 0.0; t < t_max; t += dt) {
        for (i = 0; i < n; i++) {
            p_dot[i] = v[i];
            v_dot[i] = 0.0;
            for (j = 0; j < n; j++) {
                v_dot[i] -= g->laplacian[i][j] * (p[j] + gamma * v[j]);
            }
        }
        for (i = 0; i < n; i++) {
            p[i] += p_dot[i] * dt;
            v[i] += v_dot[i] * dt;
        }
    }
    for (i = 0; i < n; i++) { p_result[i] = p[i]; v_result[i] = v[i]; }
}

/* Max-consensus: x_i[k+1] = max_{j in N_i U {i}} x_j[k].
 * Converges in at most diam(G) steps. */
void consensus_max(const FormationGraph *g,
    const double x0[], int max_steps, double result[])
{
    int i, j, n, step;
    double x_new[FORM_MAX_AGENTS];
    if (!g || !x0 || !result || g->num_agents <= 0) return;
    n = g->num_agents;
    for (i = 0; i < n; i++) result[i] = x0[i];
    for (step = 0; step < max_steps; step++) {
        int converged = 1;
        for (i = 0; i < n; i++) {
            x_new[i] = result[i];
            for (j = 0; j < n; j++) {
                if (g->adjacency[i][j] > 0.0 && result[j] > x_new[i])
                    x_new[i] = result[j];
            }
            if (fabs(x_new[i] - result[i]) > FORM_EPS) converged = 0;
        }
        for (i = 0; i < n; i++) result[i] = x_new[i];
        if (converged) break;
    }
}

/* Min-consensus: dual of max-consensus. */
void consensus_min(const FormationGraph *g,
    const double x0[], int max_steps, double result[])
{
    int i, j, n, step;
    double x_new[FORM_MAX_AGENTS];
    if (!g || !x0 || !result || g->num_agents <= 0) return;
    n = g->num_agents;
    for (i = 0; i < n; i++) result[i] = x0[i];
    for (step = 0; step < max_steps; step++) {
        int converged = 1;
        for (i = 0; i < n; i++) {
            x_new[i] = result[i];
            for (j = 0; j < n; j++) {
                if (g->adjacency[i][j] > 0.0 && result[j] < x_new[i])
                    x_new[i] = result[j];
            }
            if (fabs(x_new[i] - result[i]) > FORM_EPS) converged = 0;
        }
        for (i = 0; i < n; i++) result[i] = x_new[i];
        if (converged) break;
    }
}

/* Weighted consensus with reference input.
 * x_dot_i = -sum w_ij(x_i-x_j) + b_i(u_i-x_i).
 * Foundation of leader-follower formation control. */
void consensus_weighted_with_input(const FormationGraph *g,
    const double x0[], const double weights[],
    const double input[], const double input_gain[],
    double t_max, double dt, double result[])
{
    int i, j, n;
    double x[FORM_MAX_AGENTS];
    if (!g || !x0 || !result || g->num_agents <= 0) return;
    n = g->num_agents;
    for (i = 0; i < n; i++) x[i] = x0[i];
    double t;
    for (t = 0.0; t < t_max; t += dt) {
        double x_dot[FORM_MAX_AGENTS];
        for (i = 0; i < n; i++) {
            x_dot[i] = 0.0;
            for (j = 0; j < n; j++) {
                if (g->adjacency[i][j] > 0.0) {
                    double wij = (weights) ? weights[i * n + j] : g->adjacency[i][j];
                    x_dot[i] -= wij * (x[i] - x[j]);
                }
            }
            if (input && input_gain) {
                x_dot[i] += input_gain[i] * (input[i] - x[i]);
            }
        }
        for (i = 0; i < n; i++) x[i] += x_dot[i] * dt;
    }
    for (i = 0; i < n; i++) result[i] = x[i];
}

/* Convergence rate estimation using algebraic connectivity.
 * t_epsilon = (1/lambda_2) * ln(||x(0)-x_avg|| / epsilon). */
double consensus_estimate_convergence_rate(const FormationGraph *g, double epsilon)
{
    double lambda2;
    if (!g || g->num_agents < 2) return -1.0;
    lambda2 = formation_graph_algebraic_connectivity(g);
    if (lambda2 < FORM_EPS) return -1.0; /* Not connected */
    return log(1.0 / epsilon) / lambda2;
}

/* Laplacian flow / graph heat equation: x(t) = exp(-L t) x(0).
 * Simulated via matrix exponential approximation using Pade
 * or direct Euler with small steps. Here we use repeated
 * Euler steps with adaptive sub-stepping. */
void laplacian_flow(const FormationGraph *g,
    const double x0[], double t, double result[])
{
    int i, j, n;
    double x[FORM_MAX_AGENTS];
    if (!g || !x0 || !result || g->num_agents <= 0) return;
    n = g->num_agents;
    for (i = 0; i < n; i++) x[i] = x0[i];
    /* Use dt small enough for stability */
    double lambda_max = 0.0;
    for (i = 0; i < n; i++)
        if (g->degree[i] > lambda_max) lambda_max = g->degree[i];
    if (lambda_max < FORM_EPS) {
        for (i = 0; i < n; i++) result[i] = x0[i];
        return;
    }
    double dt = 0.5 / lambda_max;
    int steps = (int)(t / dt);
    if (steps < 1) steps = 1;
    dt = t / steps;
    int step;
    for (step = 0; step < steps; step++) {
        double x_dot[FORM_MAX_AGENTS];
        for (i = 0; i < n; i++) {
            x_dot[i] = 0.0;
            for (j = 0; j < n; j++)
                x_dot[i] -= g->laplacian[i][j] * x[j];
        }
        for (i = 0; i < n; i++) x[i] += x_dot[i] * dt;
    }
    for (i = 0; i < n; i++) result[i] = x[i];
}

/* Fiedler vector: eigenvector of lambda_2(L).
 * The sign pattern gives spectral graph bisection.
 * We use inverse power iteration on deflated Laplacian. */
int consensus_fiedler_vector(const FormationGraph *g, double fiedler[])
{
    int i, j, n;
    double v[FORM_MAX_AGENTS];
    if (!g || !fiedler || g->num_agents < 2) return -1;
    n = g->num_agents;
    /* Initialize with random vector orthogonal to 1 */
    for (i = 0; i < n; i++) v[i] = sin((double)i * 2.71828);
    double mean = 0.0;
    for (i = 0; i < n; i++) mean += v[i];
    mean /= n;
    for (i = 0; i < n; i++) v[i] -= mean;
    double norm = vec_norm(v, n);
    if (norm > FORM_EPS)
        for (i = 0; i < n; i++) v[i] /= norm;

    /* Power iteration on (I - (1/rho)L) to find lambda_2 eigenvector */
    double rho = 0.0;
    for (i = 0; i < n; i++)
        if (g->degree[i] > rho) rho = g->degree[i];
    rho = (rho < FORM_EPS) ? 1.0 : rho * 2.0;
    int iter;
    for (iter = 0; iter < 500; iter++) {
        double w[FORM_MAX_AGENTS];
        for (i = 0; i < n; i++) {
            w[i] = v[i];
            for (j = 0; j < n; j++)
                w[i] -= g->laplacian[i][j] * v[j] / rho;
        }
        /* Orthogonalize against ones */
        mean = 0.0;
        for (i = 0; i < n; i++) mean += w[i];
        mean /= n;
        for (i = 0; i < n; i++) w[i] -= mean;
        norm = vec_norm(w, n);
        if (norm < FORM_EPS) break;
        for (i = 0; i < n; i++) v[i] = w[i] / norm;
    }
    for (i = 0; i < n; i++) fiedler[i] = v[i];
    return 0;
}

/* Ratio consensus: works on directed time-varying graphs.
 * Each agent maintains (y_i, z_i), consensus value = y_i/z_i.
 * Requires column-stochastic matrix P. */
void consensus_ratio(const FormationGraph *g,
    const double x0[], int max_steps, double result[])
{
    int i, j, n, step;
    double y[FORM_MAX_AGENTS], z[FORM_MAX_AGENTS];
    if (!g || !x0 || !result || g->num_agents <= 0) return;
    n = g->num_agents;
    /* Initialize: y_i(0) = x_i(0), z_i(0) = 1 */
    for (i = 0; i < n; i++) { y[i] = x0[i]; z[i] = 1.0; }
    for (step = 0; step < max_steps; step++) {
        double y_new[FORM_MAX_AGENTS], z_new[FORM_MAX_AGENTS];
        for (i = 0; i < n; i++) {
            double out_degree = 0.0;
            for (j = 0; j < n; j++) out_degree += g->adjacency[i][j];
            if (out_degree < FORM_EPS) out_degree = 1.0;
            /* Column-stochastic weights: w_ji = a_ji / (1 + d_out(j)) */
            y_new[i] = y[i] / (1.0 + out_degree);
            z_new[i] = z[i] / (1.0 + out_degree);
            for (j = 0; j < n; j++) {
                if (g->adjacency[j][i] > 0.0) {
                    double d_out_j = 0.0;
                    int k;
                    for (k = 0; k < n; k++) d_out_j += g->adjacency[j][k];
                    double w = 1.0 / (1.0 + d_out_j);
                    y_new[i] += y[j] * w;
                    z_new[i] += z[j] * w;
                }
            }
        }
        double max_diff = 0.0;
        for (i = 0; i < n; i++) {
            double yi = y_new[i] / z_new[i];
            double yi_old = y[i] / z[i];
            double diff = fabs(yi - yi_old);
            if (diff > max_diff) max_diff = diff;
            y[i] = y_new[i];
            z[i] = z_new[i];
        }
        if (max_diff < FORM_EPS) break;
    }
    for (i = 0; i < n; i++) result[i] = y[i] / z[i];
}

/* Event-triggered consensus (Dimarogonas et al., 2012).
 * Agents only communicate when local measurement error
 * exceeds sigma * |sum a_ij (x_i_hat - x_j_hat)|.
 * Dramatically reduces communication while preserving
 * asymptotic convergence. */
void consensus_event_triggered(const FormationGraph *g,
    const double x0[], double sigma, double t_max,
    int *event_counts, double result[])
{
    int i, j, n;
    double x[FORM_MAX_AGENTS];
    double x_hat[FORM_MAX_AGENTS];      /* last broadcast value */
    double e[FORM_MAX_AGENTS];          /* measurement error */
    int events[FORM_MAX_AGENTS];
    if (!g || !x0 || !result || g->num_agents <= 0) return;
    n = g->num_agents;
    for (i = 0; i < n; i++) {
        x[i] = x0[i];
        x_hat[i] = x0[i];
        e[i] = 0.0;
        events[i] = 0;
    }
    double dt = 0.001;
    double t;
    for (t = 0.0; t < t_max; t += dt) {
        for (i = 0; i < n; i++) {
            /* Control based on last broadcast values */
            double u = 0.0;
            for (j = 0; j < n; j++) {
                if (g->adjacency[i][j] > 0.0)
                    u -= g->adjacency[i][j] * (x_hat[i] - x_hat[j]);
            }
            x[i] += u * dt;
            e[i] = x[i] - x_hat[i];
            /* Check trigger condition */
            double threshold = 0.0;
            for (j = 0; j < n; j++) {
                if (g->adjacency[i][j] > 0.0)
                    threshold += fabs(g->adjacency[i][j] *
                        (x_hat[i] - x_hat[j]));
            }
            if (fabs(e[i]) > sigma * threshold + FORM_EPS) {
                x_hat[i] = x[i];
                e[i] = 0.0;
                events[i]++;
            }
        }
    }
    for (i = 0; i < n; i++) result[i] = x[i];
    if (event_counts)
        for (i = 0; i < n; i++) event_counts[i] = events[i];
}

/* ================================================================
 * ConsensusProtocol wrapper functions
 * ================================================================ */

void consensus_protocol_init(ConsensusProtocol *cp, double alpha)
{
    int i, j;
    if (!cp) return;
    cp->alpha = alpha;
    cp->lambda2 = 0.0;
    cp->convergence_rate = 0.0;
    cp->is_averaging = 0;
    cp->is_max_consensus = 0;
    cp->is_discrete_time = 0;
    cp->step_size = 0.01;
    for (i = 0; i < FORM_MAX_AGENTS; i++)
        for (j = 0; j < FORM_MAX_AGENTS; j++)
            cp->weights[i][j] = 0.0;
}

void consensus_protocol_set_weights_from_graph(ConsensusProtocol *cp,
    const FormationGraph *g)
{
    int i, j;
    if (!cp || !g) return;
    for (i = 0; i < g->num_agents; i++)
        for (j = 0; j < g->num_agents; j++)
            cp->weights[i][j] = cp->alpha * g->adjacency[i][j];
    cp->lambda2 = formation_graph_algebraic_connectivity(g);
    cp->convergence_rate = cp->alpha * cp->lambda2;
}

void consensus_protocol_step(const ConsensusProtocol *cp,
    const double x[], int n, double *xdot)
{
    int i, j;
    if (!cp || !x || !xdot || n <= 0) return;
    if (cp->is_max_consensus) {
        for (i = 0; i < n; i++) {
            double max_val = x[i];
            for (j = 0; j < n; j++)
                if (cp->weights[i][j] > 0.0 && x[j] > max_val)
                    max_val = x[j];
            xdot[i] = cp->alpha * (max_val - x[i]);
        }
    } else {
        for (i = 0; i < n; i++) {
            xdot[i] = 0.0;
            for (j = 0; j < n; j++) {
                xdot[i] -= cp->weights[i][j] * (x[i] - x[j]);
            }
        }
    }
}

double consensus_protocol_convergence_time(const ConsensusProtocol *cp,
    double epsilon)
{
    if (!cp || cp->convergence_rate < FORM_EPS) return -1.0;
    return log(1.0 / epsilon) / cp->convergence_rate;
}

void consensus_average(const FormationGraph *g,
    const double init[], double conv[],
    double dt, int steps, double tol)
{
    int i, j, n, step;
    if (!g || !init || !conv || g->num_agents <= 0) return;
    n = g->num_agents;
    for (i = 0; i < n; i++) conv[i] = init[i];
    for (step = 0; step < steps; step++) {
        double x_new[FORM_MAX_AGENTS];
        double max_diff = 0.0;
        for (i = 0; i < n; i++) {
            x_new[i] = conv[i];
            for (j = 0; j < n; j++)
                x_new[i] -= dt * g->laplacian[i][j] * conv[j];
            double diff = fabs(x_new[i] - conv[i]);
            if (diff > max_diff) max_diff = diff;
        }
        for (i = 0; i < n; i++) conv[i] = x_new[i];
        if (max_diff < tol) break;
    }
}
