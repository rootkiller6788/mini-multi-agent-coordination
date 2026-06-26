/**
 * @file flocking.h
 * @brief Flocking behaviors and collective motion (Reynolds rules).
 *
 * Knowledge Coverage: L5 Algorithms, L6 Canonical Problems, L7 Applications
 *
 * Reynolds (1987) three rules of flocking:
 * 1. Separation: steer to avoid crowding local flockmates
 * 2. Alignment: steer toward average heading of local flockmates
 * 3. Cohesion: steer toward average position of local flockmates
 *
 * Olfati-Saber (2006) unified flocking theory using:
 * - alpha-agent (flocking interaction)
 * - beta-agent (obstacle avoidance)
 * - gamma-agent (goal/navigation feedback)
 *
 * Curriculum:
 * - Stanford CS 224M Multi-Agent Systems
 * - MIT 6.832 Underactuated Robotics
 * - Oxford Complex Systems
 * - ETH 263-5900 Multi-Agent Systems
 */

#ifndef FLOCKING_H
#define FLOCKING_H

#include "formation_types.h"

/* L5: Reynold's three-rule flocking controller */

/*
 * Apply Reynolds rules to all agents.
 *
 * Separation force (short-range repulsion):
 *   f_i^sep = -k_sep * sum_{j: d_ij < r_sep} (r_sep - d_ij) * n_ij
 *
 * Alignment force:
 *   f_i^align = k_align * (v_avg^{N_i} - v_i)
 *
 * Cohesion force:
 *   f_i^coh = k_coh * (p_avg^{N_i} - p_i)
 *
 * Total: u_i = f_i^sep + f_i^align + f_i^coh
 */
void flocking_reynolds(
    const AgentState agents[], int n,
    double r_sep, double r_align, double r_coh,
    double k_sep, double k_align, double k_coh,
    double control_output[][FORM_DIM_3D]);

/*
 * Olfati-Saber alpha-lattice flocking (2006).
 *
 * Agents converge to an alpha-lattice: a quasi-regular
 * formation where all inter-agent distances equal d_desired.
 *
 * Collective potential:
 *   V(p) = sum_i sum_{j in N_i} psi_alpha(||p_j - p_i||_sigma)
 *
 * where psi_alpha(z) is a smooth pairwise potential with
 * minimum at z = d_desired, and ||.||_sigma is the sigma-norm
 * (smooth approximation to Euclidean norm).
 *
 * This achieves velocity consensus AND lattice formation
 * simultaneously (flocking + formation in one framework).
 */
void flocking_olfati_saber(
    const AgentState agents[], int n,
    const FormationGraph *g,
    double d_desired, double r_comm,
    double c1_alpha, double c2_alpha,
    double control_output[][FORM_DIM_3D]);

/*
 * Cucker-Smale flocking model (2007).
 *
 * Velocity alignment with distance-dependent weights:
 *   v_dot_i = (1/n) * sum_j psi(||p_j - p_i||) * (v_j - v_i)
 *
 * where psi(r) = K / (1 + r^2)^beta is a decreasing
 * communication weight function.
 *
 * Theorem (Cucker-Smale): For beta < 1/2, unconditional
 * flocking occurs (all velocities converge) from any
 * initial configuration. For beta >= 1/2, flocking is
 * conditional on initial positions and velocities.
 *
 * This is one of the few flocking models with rigorous
 * convergence proofs!
 */
void flocking_cucker_smale(
    const AgentState agents[], int n,
    double K, double beta,
    double control_output[][FORM_DIM_3D]);

/*
 * Vicsek model (1995) — discrete-time alignment-only model.
 *
 * Each agent aligns its velocity to the average of neighbors
 * within radius r, with added noise:
 *   theta_i[k+1] = <theta_j[k]>_{j: d_ij < r} + eta_i
 *
 * where eta_i ~ U[-eta/2, eta/2] is uniform noise.
 *
 * Phase transition: For high density / low noise,
 * global alignment emerges (kinetic phase transition).
 * This was a seminal model in active matter physics.
 */
void flocking_vicsek_2d(
    AgentState agents[], int n,
    double r_neighbor, double speed,
    double noise_amplitude);

/*
 * Collective navigation: steer flock toward goal while
 * maintaining flocking cohesion.
 *
 * Virtual leader approach: add a gamma-agent at the goal
 * that attracts all agents:
 *   u_i^gamma = c1 * (q_i - q_gamma) + c2 * (p_i - p_gamma)
 */
void flocking_navigate_to_goal(
    const AgentState agents[], int n,
    const double goal[FORM_DIM_3D],
    const FormationGraph *g,
    double c1_gamma, double c2_gamma,
    double control_output[][FORM_DIM_3D]);

/*
 * Obstacle avoidance in flocking via beta-agents.
 *
 * Project obstacles onto the alpha-lattice as virtual
 * beta-agents on the nearest obstacle boundary.
 * Beta-agents repel alpha-agents (the real ones).
 *
 * This creates a smooth collective obstacle avoidance
 * without splitting the flock (if parameters are tuned).
 */
void flocking_obstacle_avoidance(
    const AgentState agents[], int n,
    const double obstacles[][FORM_DIM_3D], int nobs,
    double r_avoid, double k_avoid,
    double control_output[][FORM_DIM_3D]);

/*
 * Measure flocking coherence metrics:
 * - Order parameter: phi = (1/n) * |sum_i v_i / |v_i||
 *   phi = 1: perfect alignment
 *   phi = 0: random directions (disordered)
 * - Group centroid velocity
 * - Mean nearest-neighbor distance
 * - Flock area (convex hull area approximation)
 */
void flocking_metrics(
    const AgentState agents[], int n,
    double *order_parameter,
    double *centroid_out,
    double *mean_nn_dist,
    double *flock_area);

#endif /* FLOCKING_H */
