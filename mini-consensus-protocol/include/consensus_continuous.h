/**
 * consensus_continuous.h ！ Continuous-Time Consensus Protocols
 *
 * In continuous time, the consensus dynamics are governed by:
 *   dx/dt = -L x(t)
 * where L is the graph Laplacian. The solution is:
 *   x(t) = e^{-L t} x(0)
 *
 * Convergence analysis uses the eigenvalue decomposition L = U Lambda U^T:
 *   x(t) = U e^{-Lambda t} U^T x(0)
 *
 * Since lambda_1 = 0 with u_1 = 1/sqrt(N), as t->infinity:
 *   x(t) -> (1/N) sum x_i(0) * 1  (average consensus)
 *
 * Key references:
 *   [1] Olfati-Saber & Murray (2004) "Consensus Problems in Networks of
 *       Agents with Switching Topology and Time-Delays" IEEE TAC 49(9).
 *   [2] Moreau L. (2005) "Stability of Multiagent Systems with
 *       Time-Dependent Communication Links" IEEE TAC 50(2).
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#ifndef CONSENSUS_CONTINUOUS_H
#define CONSENSUS_CONTINUOUS_H

#include "consensus_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L2 Core Concepts ！ Continuous-time consensus
 * ========================================================================= */

/** Single Euler step of dx/dt = -Lx. Complexity: O(N^2). */
int consensus_continuous_step(double *x, size_t n, const double *L, double dt);

/** RK4 integration of consensus dynamics. Complexity: O(N^2). */
int consensus_continuous_rk4(double *x, size_t n, const double *L, double dt);

/** Simulate continuous consensus to convergence. */
int consensus_continuous_simulate(consensus_system *sys, double dt, size_t max_steps);

/* =========================================================================
 * L3 Mathematical Structures ！ Matrix exponential
 * ========================================================================= */

/** Compute e^{-L t} via spectral decomposition. Complexity: O(N^3). */
int consensus_matrix_exponential(double *expLt, const consensus_graph *g, double t);

/** Krylov subspace approximation of e^{-L t} * v. Complexity: O(m*N^2 + m^3). */
int consensus_krylov_matrix_exp(double *result, const consensus_graph *g,
                                 const double *v, double t, size_t m);

/* =========================================================================
 * L4 Fundamental Laws ！ Stability theorems
 * ========================================================================= */

/** Compute Lyapunov function V(x)=x^T L x and dV/dt. */
int consensus_lyapunov_function(const consensus_graph *g, const double *x,
                                 double *V_out, double *Vdot_out);

/** Numerically verify consensus convergence conditions. */
int consensus_convergence_certificate(const consensus_laplacian_eigen *eig,
                                       const consensus_graph *g);

/** Compute synchronization index lambda_N/lambda_2. */
double consensus_synchronization_index(const consensus_graph *g);

/* =========================================================================
 * L5 Algorithms ！ Higher-order consensus
 * ========================================================================= */

/** PI consensus protocol: adds integral action. */
int consensus_continuous_pi(double *x, double *z, size_t n,
                             const double *L, double kp, double ki, double dt);

/** PID consensus protocol: full proportional-integral-derivative. */
int consensus_continuous_pid(double *x, double *z, double *dx,
                              size_t n, const double *L,
                              double kp, double ki, double kd, double dt);

/* =========================================================================
 * L5 ！ Dynamic consensus (tracking time-varying signals)
 * ========================================================================= */

/**
 * consensus_dynamic_average ！ Distributed tracking of time-varying average.
 *
 * Each agent i has a time-varying input signal u_i(t). The goal is for
 * each agent to track the instantaneous average:
 *   x_i(t) -> (1/N) sum_j u_j(t)
 *
 * The dynamic consensus protocol (Spanos et al., 2005):
 *   dx_i/dt = sum_{j in N_i} a_{ij} (x_j - x_i) + du_i/dt
 *
 * This is a Proportional-Integral consensus on the signal derivatives.
 *
 * Complexity: O(N^2) per step.
 */
int consensus_dynamic_average(double *x, const double *u, const double *du,
                               size_t n, const double *L, double dt);

/** High-order consensus: include velocity and acceleration states. */
int consensus_second_order(double *pos, double *vel, size_t n,
                            const double *L, double kp, double kv, double dt);

/* =========================================================================
 * L7 Applications ！ Formation control
 * ========================================================================= */

/** Formation control: achieve desired relative positions. */
int consensus_formation_control(double *x, const double *delta,
                                 size_t ndim, size_t n,
                                 const consensus_graph *g, double dt);

/** Rendezvous control: all agents meet at centroid. */
int consensus_rendezvous(double *x, size_t ndim, size_t n,
                          const consensus_graph *g, double dt, double gain);

/** Flocking control: Reynold's rules via consensus. */
int consensus_flocking(double *pos, double *vel, size_t ndim, size_t n,
                        const consensus_graph *g, double dt,
                        double sep_gain, double align_gain, double coh_gain);

#ifdef __cplusplus
}
#endif

#endif /* CONSENSUS_CONTINUOUS_H */
