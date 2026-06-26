/**
 * consensus_continuous.c — Continuous-Time Consensus Implementation
 *
 * Implements continuous-time consensus protocols:
 *   dx/dt = -L x(t)
 *
 * Including Euler and RK4 integration, matrix exponential computation,
 * Lyapunov stability analysis, PI/PID consensus, formation control,
 * rendezvous, and flocking.
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#include "consensus_continuous.h"
#include "consensus_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#define CONSENSUS_EPS 1e-12

/* =====================================================================
 * L2 Core Concepts — Continuous-time consensus
 * ===================================================================== */

int consensus_continuous_step(double *x, size_t n, const double *L, double dt)
{
    if (!x || !L || n == 0 || dt <= 0.0) return -1;

    double *Lx = calloc(n, sizeof(double));
    if (!Lx) return -1;

    /* Lx = L * x */
    for (size_t i = 0; i < n; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n; j++) {
            sum += L[i * n + j] * x[j];
        }
        Lx[i] = sum;
    }

    /* x_next = x - dt * Lx  (Forward Euler) */
    for (size_t i = 0; i < n; i++) {
        x[i] -= dt * Lx[i];
    }

    free(Lx);
    return 0;
}

int consensus_continuous_rk4(double *x, size_t n, const double *L, double dt)
{
    if (!x || !L || n == 0 || dt <= 0.0) return -1;

    double *k1 = calloc(n, sizeof(double));
    double *k2 = calloc(n, sizeof(double));
    double *k3 = calloc(n, sizeof(double));
    double *k4 = calloc(n, sizeof(double));
    double *tmp = calloc(n, sizeof(double));
    if (!k1 || !k2 || !k3 || !k4 || !tmp) {
        free(k1); free(k2); free(k3); free(k4); free(tmp);
        return -1;
    }

    /* k1 = -L * x */
    for (size_t i = 0; i < n; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n; j++) sum += L[i * n + j] * x[j];
        k1[i] = -sum;
    }

    /* k2 = -L * (x + 0.5*dt*k1) */
    for (size_t i = 0; i < n; i++) tmp[i] = x[i] + 0.5 * dt * k1[i];
    for (size_t i = 0; i < n; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n; j++) sum += L[i * n + j] * tmp[j];
        k2[i] = -sum;
    }

    /* k3 = -L * (x + 0.5*dt*k2) */
    for (size_t i = 0; i < n; i++) tmp[i] = x[i] + 0.5 * dt * k2[i];
    for (size_t i = 0; i < n; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n; j++) sum += L[i * n + j] * tmp[j];
        k3[i] = -sum;
    }

    /* k4 = -L * (x + dt*k3) */
    for (size_t i = 0; i < n; i++) tmp[i] = x[i] + dt * k3[i];
    for (size_t i = 0; i < n; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n; j++) sum += L[i * n + j] * tmp[j];
        k4[i] = -sum;
    }

    /* x_next = x + (dt/6)*(k1 + 2*k2 + 2*k3 + k4) */
    for (size_t i = 0; i < n; i++) {
        x[i] += (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }

    free(k1); free(k2); free(k3); free(k4); free(tmp);
    return 0;
}

int consensus_continuous_simulate(consensus_system *sys,
                                   double dt, size_t max_steps)
{
    if (!sys || dt <= 0.0 || max_steps == 0) return -1;

    size_t n = sys->n;
    double *x = calloc(n, sizeof(double));
    if (!x) return -1;

    /* Copy initial states */
    for (size_t i = 0; i < n; i++) x[i] = sys->agents[i].state;

    size_t step;
    for (step = 0; step < max_steps; step++) {
        /* Check convergence */
        double max_err = 0.0;
        for (size_t i = 0; i < n; i++) {
            for (size_t j = i + 1; j < n; j++) {
                double diff = fabs(x[i] - x[j]);
                if (diff > max_err) max_err = diff;
            }
        }
        if (max_err < sys->protocol.convergence_threshold) break;

        /* RK4 step */
        if (consensus_continuous_rk4(x, n, sys->graph.L, dt) != 0) {
            free(x);
            return -1;
        }
    }

    /* Update agent states and metrics */
    for (size_t i = 0; i < n; i++) sys->agents[i].state = x[i];
    sys->protocol.iterations_taken = step;
    sys->protocol.final_consensus_value = consensus_average(x, n);

    /* Compute disagreement metrics */
    double avg = sys->protocol.final_consensus_value;
    double max_err = 0.0, mse = 0.0;
    for (size_t i = 0; i < n; i++) {
        double diff = fabs(x[i] - avg);
        if (diff > max_err) max_err = diff;
        mse += diff * diff;
    }
    sys->metrics.max_disagreement = max_err;
    sys->metrics.mse = mse / n;
    sys->metrics.disagreement_energy = consensus_rayleigh_quotient(
        &sys->graph, x, n);
    sys->metrics.converged = (max_err < sys->protocol.convergence_threshold);

    /* Time constant */
    double lambda2 = sys->graph.lambda2;
    if (lambda2 > CONSENSUS_EPS) {
        sys->metrics.tau = 1.0 / lambda2;
    } else {
        sys->metrics.tau = INFINITY;
    }

    free(x);
    return (int)step;
}

/* =====================================================================
 * L3 Mathematical Structures — Matrix exponential
 * ===================================================================== */

int consensus_matrix_exponential(double *expLt, const consensus_graph *g, double t)
{
    if (!expLt || !g || t < 0.0) return -1;
    size_t n = g->n;
    if (n == 0) return -1;

    /* Compute eigendecomposition */
    consensus_laplacian_eigen *eig = consensus_laplacian_eigen_alloc(n);
    if (!eig) return -1;
    if (consensus_laplacian_eigen_compute(eig, g) != 0) {
        consensus_laplacian_eigen_free(eig);
        return -1;
    }

    /* e^{-L t} = U * diag(e^{-lambda_i t}) * U^T */
    /* First compute U * diag(exp(-lambda*t)) */
    double *UD = calloc(n * n, sizeof(double));
    if (!UD) { consensus_laplacian_eigen_free(eig); return -1; }

    for (size_t i = 0; i < n; i++) {
        double exp_lambda = exp(-eig->eigenvalues[i] * t);
        for (size_t r = 0; r < n; r++) {
            UD[r * n + i] = eig->eigenvectors[r * n + i] * exp_lambda;
        }
    }

    /* Then multiply by U^T */
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            double sum = 0.0;
            for (size_t k = 0; k < n; k++) {
                sum += UD[i * n + k] * eig->eigenvectors[j * n + k];
            }
            expLt[i * n + j] = sum;
        }
    }

    free(UD);
    consensus_laplacian_eigen_free(eig);
    return 0;
}

int consensus_krylov_matrix_exp(double *result, const consensus_graph *g,
                                 const double *v, double t, size_t m)
{
    if (!result || !g || !v || m == 0 || m > g->n) return -1;
    size_t n = g->n;

    /* Arnoldi iteration to build orthonormal basis V_m and Hessenberg H_m */
    double *V = calloc(n * m, sizeof(double));
    double *H = calloc(m * m, sizeof(double));
    double *w = calloc(n, sizeof(double));
    if (!V || !H || !w) {
        free(V); free(H); free(w);
        return -1;
    }

    /* v_1 = v / ||v|| */
    double beta = 0.0;
    for (size_t i = 0; i < n; i++) beta += v[i] * v[i];
    beta = sqrt(beta);
    if (beta < CONSENSUS_EPS) {
        memset(result, 0, n * sizeof(double));
        free(V); free(H); free(w);
        return 0;
    }
    for (size_t i = 0; i < n; i++) V[i * m + 0] = v[i] / beta;

    size_t j;
    for (j = 0; j < m - 1; j++) {
        /* w = L * v_j */
        for (size_t i = 0; i < n; i++) {
            double sum = 0.0;
            for (size_t k = 0; k < n; k++) {
                sum += g->L[i * n + k] * V[k * m + j];
            }
            w[i] = sum;
        }

        /* Modified Gram-Schmidt */
        for (size_t i = 0; i <= j; i++) {
            double dot = 0.0;
            for (size_t k = 0; k < n; k++) dot += w[k] * V[k * m + i];
            H[i * m + j] = dot;
            for (size_t k = 0; k < n; k++) w[k] -= dot * V[k * m + i];
        }

        double w_norm = 0.0;
        for (size_t i = 0; i < n; i++) w_norm += w[i] * w[i];
        w_norm = sqrt(w_norm);
        H[(j + 1) * m + j] = w_norm;

        if (w_norm < CONSENSUS_EPS) break;

        for (size_t i = 0; i < n; i++) V[i * m + (j + 1)] = w[i] / w_norm;
    }
    size_t krylov_dim = j + 1;

    /* Compute e^{-t * H_krylov} * e_1 * beta */
    /* For small krylov_dim, use direct eigendecomposition of H */
    /* Approximate: use Pade approximant or truncated Taylor series */
    double *e1 = calloc(krylov_dim, sizeof(double));
    double *y  = calloc(krylov_dim, sizeof(double));
    if (!e1 || !y) {
        free(V); free(H); free(w); free(e1); free(y);
        return -1;
    }
    e1[0] = beta;

    /* Taylor series: y = e^{-t*H_krylov} * e1 */
    /* For consensus Laplacian (PSD), H_krylov is also PSD */
    double *Hpow_e1 = calloc(krylov_dim, sizeof(double));
    if (!Hpow_e1) {
        free(V); free(H); free(w); free(e1); free(y); free(Hpow_e1);
        return -1;
    }
    memcpy(Hpow_e1, e1, krylov_dim * sizeof(double));

    /* y = sum_{k=0}^{K} (-t)^k / k! * H^k * e1 */
    for (size_t i = 0; i < krylov_dim; i++) y[i] = e1[i];  /* k=0 term */

    double term_factor = 1.0;
    for (size_t k = 1; k <= 20; k++) {  /* 20 terms sufficient for moderate t */
        term_factor *= (-t) / (double)k;

        /* Hpow_e1 = H * Hpow_e1 */
        double *new_hpow = calloc(krylov_dim, sizeof(double));
        if (!new_hpow) break;
        for (size_t r = 0; r < krylov_dim; r++) {
            for (size_t c = 0; c < krylov_dim; c++) {
                new_hpow[r] += H[r * m + c] * Hpow_e1[c];
            }
        }
        memcpy(Hpow_e1, new_hpow, krylov_dim * sizeof(double));
        free(new_hpow);

        for (size_t i = 0; i < krylov_dim; i++) {
            y[i] += term_factor * Hpow_e1[i];
        }
    }

    /* result = V_krylov * y */
    for (size_t i = 0; i < n; i++) {
        double sum = 0.0;
        for (size_t k = 0; k < krylov_dim; k++) {
            sum += V[i * m + k] * y[k];
        }
        result[i] = sum;
    }

    free(V); free(H); free(w); free(e1); free(y); free(Hpow_e1);
    return 0;
}

/* =====================================================================
 * L4 Fundamental Laws — Lyapunov stability
 * ===================================================================== */

int consensus_lyapunov_function(const consensus_graph *g, const double *x,
                                 double *V_out, double *Vdot_out)
{
    if (!g || !x || !V_out || !Vdot_out) return -1;
    size_t n = g->n;

    /* V = x^T L x */
    double V = 0.0;
    double *Lx = calloc(n, sizeof(double));
    if (!Lx) return -1;

    for (size_t i = 0; i < n; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n; j++) sum += g->L[i * n + j] * x[j];
        Lx[i] = sum;
        V += x[i] * sum;
    }

    /* dV/dt = -2 x^T L^2 x = -2 ||Lx||^2 */
    double Lx_norm_sq = 0.0;
    for (size_t i = 0; i < n; i++) Lx_norm_sq += Lx[i] * Lx[i];

    *V_out = V;
    *Vdot_out = -2.0 * Lx_norm_sq;

    free(Lx);
    return 0;
}

int consensus_convergence_certificate(const consensus_laplacian_eigen *eig,
                                       const consensus_graph *g)
{
    if (!eig || !g || eig->n != g->n) return 0;

    /* Condition 1: lambda_1 = 0 */
    if (fabs(eig->eigenvalues[0]) > 1e-10) return 0;

    /* Condition 2: lambda_2 > 0 (connected) */
    if (g->n > 1 && eig->eigenvalues[1] <= 1e-10) return 0;

    /* Condition 3: PSD */
    for (size_t i = 0; i < g->n; i++) {
        if (eig->eigenvalues[i] < -1e-10) return 0;
    }

    return 1;
}

double consensus_synchronization_index(const consensus_graph *g)
{
    if (!g || g->n <= 1) return -1.0;

    consensus_laplacian_eigen *eig = consensus_laplacian_eigen_alloc(g->n);
    if (!eig) return -1.0;

    if (consensus_laplacian_eigen_compute(eig, g) != 0) {
        consensus_laplacian_eigen_free(eig);
        return -1.0;
    }

    double ratio = eig->eigenratio;
    consensus_laplacian_eigen_free(eig);
    return ratio;
}

/* =====================================================================
 * L5 Algorithms — Higher-order continuous consensus
 * ===================================================================== */

int consensus_continuous_pi(double *x, double *z, size_t n,
                             const double *L, double kp, double ki, double dt)
{
    if (!x || !z || !L || n == 0 || dt <= 0.0) return -1;

    double *Lx = calloc(n, sizeof(double));
    if (!Lx) return -1;

    for (size_t i = 0; i < n; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n; j++) sum += L[i * n + j] * x[j];
        Lx[i] = sum;
    }

    /* Update integral term: dz = -ki * Lx * dt */
    /* Update state: dx = (-kp * Lx + z) * dt */
    for (size_t i = 0; i < n; i++) {
        z[i] += -ki * Lx[i] * dt;
        x[i] += (-kp * Lx[i] + z[i]) * dt;
    }

    free(Lx);
    return 0;
}

int consensus_continuous_pid(double *x, double *z, double *dx,
                              size_t n, const double *L,
                              double kp, double ki, double kd, double dt)
{
    if (!x || !z || !dx || !L || n == 0 || dt <= 0.0) return -1;

    double *Lx = calloc(n, sizeof(double));
    double *Ldx = calloc(n, sizeof(double));
    if (!Lx || !Ldx) { free(Lx); free(Ldx); return -1; }

    for (size_t i = 0; i < n; i++) {
        double sum_x  = 0.0, sum_dx = 0.0;
        for (size_t j = 0; j < n; j++) {
            sum_x  += L[i * n + j] * x[j];
            sum_dx += L[i * n + j] * dx[j];
        }
        Lx[i] = sum_x;
        Ldx[i] = sum_dx;
    }

    for (size_t i = 0; i < n; i++) {
        z[i]  += -ki * Lx[i] * dt;
        dx[i]  = -kp * Lx[i] + z[i] - kd * Ldx[i];
        x[i]  += dx[i] * dt;
    }

    free(Lx); free(Ldx);
    return 0;
}

/* =====================================================================
 * Dynamic consensus and second-order
 * ===================================================================== */

int consensus_dynamic_average(double *x, const double *u, const double *du,
                               size_t n, const double *L, double dt)
{
    if (!x || !u || !du || !L || n == 0) return -1;

    double *Lx = calloc(n, sizeof(double));
    if (!Lx) return -1;

    for (size_t i = 0; i < n; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n; j++) sum += L[i * n + j] * x[j];
        Lx[i] = sum;
    }

    /* dx_i = -sum a_{ij}(x_i - x_j) * dt + du_i * dt */
    for (size_t i = 0; i < n; i++) {
        x[i] += (-Lx[i] + du[i]) * dt;
    }

    free(Lx);
    return 0;
}

int consensus_second_order(double *pos, double *vel, size_t n,
                            const double *L, double kp, double kv, double dt)
{
    if (!pos || !vel || !L || n == 0) return -1;

    double *Lpos = calloc(n, sizeof(double));
    double *Lvel = calloc(n, sizeof(double));
    if (!Lpos || !Lvel) { free(Lpos); free(Lvel); return -1; }

    for (size_t i = 0; i < n; i++) {
        double sum_pos = 0.0, sum_vel = 0.0;
        for (size_t j = 0; j < n; j++) {
            sum_pos += L[i * n + j] * pos[j];
            sum_vel += L[i * n + j] * vel[j];
        }
        Lpos[i] = sum_pos;
        Lvel[i] = sum_vel;
    }

    /* Second-order consensus: dv/dt = -kp*L*pos - kv*L*vel */
    for (size_t i = 0; i < n; i++) {
        vel[i] += (-kp * Lpos[i] - kv * Lvel[i]) * dt;
        pos[i] += vel[i] * dt;
    }

    free(Lpos); free(Lvel);
    return 0;
}

/* =====================================================================
 * L7 Applications — Formation control
 * ===================================================================== */

int consensus_formation_control(double *x, const double *delta,
                                 size_t ndim, size_t n,
                                 const consensus_graph *g, double dt)
{
    if (!x || !delta || !g || ndim == 0 || n == 0) return -1;

    for (size_t d = 0; d < ndim; d++) {
        double *x_dim = calloc(n, sizeof(double));
        double *delta_dim = calloc(n, sizeof(double));
        if (!x_dim || !delta_dim) { free(x_dim); free(delta_dim); return -1; }

        for (size_t i = 0; i < n; i++) {
            x_dim[i] = x[i * ndim + d];
            delta_dim[i] = delta[i * ndim + d];
        }

        /* Compute formation consensus update */
        double *dx = calloc(n, sizeof(double));
        if (!dx) { free(x_dim); free(delta_dim); return -1; }

        for (size_t i = 0; i < n; i++) {
            double sum = 0.0;
            for (size_t j = 0; j < n; j++) {
                double x_diff = x_dim[j] - x_dim[i];
                double delta_diff = delta_dim[j] - delta_dim[i];
                sum += g->A[i * n + j] * (x_diff - delta_diff);
            }
            dx[i] = sum;
        }

        for (size_t i = 0; i < n; i++) {
            x[i * ndim + d] += dx[i] * dt;
        }

        free(x_dim); free(delta_dim); free(dx);
    }

    return 0;
}

int consensus_rendezvous(double *x, size_t ndim, size_t n,
                          const consensus_graph *g, double dt, double gain)
{
    if (!x || !g || ndim == 0 || n == 0) return -1;

    /* Compute centroid */
    for (size_t d = 0; d < ndim; d++) {
        double centroid = 0.0;
        for (size_t i = 0; i < n; i++) centroid += x[i * ndim + d];
        centroid /= (double)n;

        /* Each agent moves toward centroid */
        for (size_t i = 0; i < n; i++) {
            double diff = centroid - x[i * ndim + d];
            x[i * ndim + d] += gain * diff * dt;
        }
    }

    return 0;
}

int consensus_flocking(double *pos, double *vel, size_t ndim, size_t n,
                        const consensus_graph *g, double dt,
                        double sep_gain, double align_gain, double coh_gain)
{
    if (!pos || !vel || !g || ndim == 0 || n == 0) return -1;

    /* Reynolds' rules: Separation, Alignment, Cohesion via consensus */
    for (size_t d = 0; d < ndim; d++) {
        double *pos_dim = calloc(n, sizeof(double));
        double *vel_dim = calloc(n, sizeof(double));
        if (!pos_dim || !vel_dim) { free(pos_dim); free(vel_dim); return -1; }

        for (size_t i = 0; i < n; i++) {
            pos_dim[i] = pos[i * ndim + d];
            vel_dim[i] = vel[i * ndim + d];
        }

        /* Alignment: velocity consensus */
        double *vel_consensus = calloc(n, sizeof(double));
        if (!vel_consensus) { free(pos_dim); free(vel_dim); return -1; }
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                vel_consensus[i] += g->A[i * n + j] * (vel_dim[j] - vel_dim[i]);
            }
        }

        /* Cohesion: position consensus attracts to centroid */
        double *pos_consensus = calloc(n, sizeof(double));
        if (!pos_consensus) {
            free(pos_dim); free(vel_dim); free(vel_consensus);
            return -1;
        }
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                pos_consensus[i] += g->A[i * n + j] * (pos_dim[j] - pos_dim[i]);
            }
        }

        /* Separation: push away from very close neighbors */
        double *sep_force = calloc(n, sizeof(double));
        if (sep_force) {
            for (size_t i = 0; i < n; i++) {
                for (size_t j = 0; j < n; j++) {
                    if (i != j && g->A[i * n + j] > CONSENSUS_EPS) {
                        double dist = fabs(pos_dim[i] - pos_dim[j]);
                        if (dist < 0.1 && dist > CONSENSUS_EPS) {
                            sep_force[i] += (pos_dim[i] - pos_dim[j]) / (dist * dist);
                        }
                    }
                }
            }
        }

        /* Apply with gains */
        for (size_t i = 0; i < n; i++) {
            vel[i * ndim + d] += (align_gain * vel_consensus[i] +
                                   coh_gain * pos_consensus[i] +
                                   sep_gain * (sep_force ? sep_force[i] : 0.0)) * dt;
            pos[i * ndim + d] += vel[i * ndim + d] * dt;
        }
        free(sep_force);

        free(pos_dim); free(vel_dim);
        free(vel_consensus); free(pos_consensus);
    }

    return 0;
}