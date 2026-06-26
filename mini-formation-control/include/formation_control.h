/**
 * @file formation_control.h
 * @brief Formation control strategies: gradient-based, distance-based,
 *        bearing-based, leader-follower, virtual structure.
 *
 * Knowledge Coverage: L5 Algorithms/Methods, L6 Canonical Problems
 *
 * Four classical approaches to formation control (Oh, Park, Ahn 2015):
 * 1. Leader-follower: hierarchy-based, simple but single point of failure
 * 2. Virtual structure: rigid virtual body, centralized reference
 * 3. Behavior-based: emergent from local rules (Reynolds, 1987)
 * 4. Consensus-based: distributed agreement on formation variables
 *
 * Modern unified view: All are instances of gradient descent on
 * appropriately defined potential functions with constraints.
 *
 * Curriculum:
 * - MIT 6.832 (formation control)
 * - Stanford AA 274A (multi-robot coordination)
 * - CMU 16-715 (advanced robot control)
 * - ETH 263-5900 (multi-agent systems)
 * - Cambridge 4F12 (multi-vehicle control)
 */

#ifndef FORMATION_CONTROL_H
#define FORMATION_CONTROL_H

#include "formation_types.h"

/* ================================================================
 * L5: Gradient-Based Formation Control
 * ================================================================ */

/*
 * Gradient descent formation controller (Krick et al., 2009):
 *
 *   u_i = -K_p * partial V / partial p_i - K_d * v_i
 *
 * where V is the formation potential and K_p, K_d are positive gains.
 * The damping term -K_d * v_i ensures asymptotic stability.
 *
 * This is a distributed controller: each agent only needs
 * relative position measurements of its graph neighbors.
 *
 * Convergence: Under gradient descent with damping, the n-agent
 * system converges to the set of critical points of V.
 * At the desired formation (V=0), the Hessian is positive
 * semidefinite with null space = rigid body motions.
 *
 * Oh & Ahn (2014): For undirected graphs, almost global convergence
 * to the desired formation if the graph is rigid.
 */
void formation_control_gradient_descent(
    const Framework *fw,
    const AgentState agents[],
    double K_p, double K_d,
    double control_output[][FORM_DIM_3D]);

/*
 * Distance-based formation control with estimated positions.
 *
 * Uses only inter-agent distance measurements (e.g., from
 * ultra-wideband (UWB) ranging, sonar, or RSSI).
 * No GPS or global coordinate frame required.
 *
 * Controller (Doerfler & Francis, 2010):
 *   u_i = - sum_{j in N_i} (||p_i - p_j||^2 - d_ij^{*2}) * (p_i - p_j)
 *
 * This is gradient descent on the same potential V, but applied
 * using relative position vectors (p_i - p_j) in local frames.
 */
void formation_control_distance_based(
    const Framework *fw,
    const AgentState agents[],
    double gain,
    double control_output[][FORM_DIM_3D]);

/*
 * Bearing-based formation control (Zhao & Zelazo, 2016).
 *
 * Uses only bearing (direction) measurements: g_ij = (p_j-p_i)/||p_j-p_i||
 * No distance information required.
 *
 * Orthogonal projector: P_{g_ij} = I_d - g_ij g_ij^T
 *
 * Controller:
 *   u_i = - sum_{j in N_i} P_{g_ij} g_ij^*
 *
 * where g_ij^* is the desired bearing. This aligns actual bearings
 * to desired ones without controlling scale.
 *
 * Requires bearing rigidity of the framework for stability.
 * Translations + scaling form the invariant subspace.
 */
void formation_control_bearing_based(
    const Framework *fw,
    const AgentState agents[],
    double gain,
    double control_output[][FORM_DIM_3D]);

/* ================================================================
 * L5: Leader-Follower Formation Control
 * ================================================================ */

/*
 * Leader-follower formation control (Wang, 1991).
 *
 * Architecture:
 * - One (or few) leader agent(s) track desired trajectory
 * - Followers maintain predetermined relative positions from leaders
 * - Hierarchy: l_1 -> {f_11, f_12} -> {f_111, f_112, ...}
 *
 * Control law for follower i tracking leader l:
 *   u_i = -K_p (p_i - p_l - d_il) - K_d (v_i - v_l)
 *
 * where d_il is the desired offset from leader to follower.
 *
 * Advantage: Simple, intuitive, well-understood.
 * Disadvantage: Leader failure cascades, poor scalability.
 *
 * For l-l (leader-to-leader) formations, each leader tracks
 * the formation trajectory AND broadcasts state to followers.
 */
void formation_control_leader_follower(
    const AgentState agents[], int n,
    const int leader_of[][FORM_MAX_AGENTS],
    const double offsets[][FORM_DIM_3D],
    double K_p, double K_d,
    double control_output[][FORM_DIM_3D]);

/* ================================================================
 * L5: Virtual Structure Formation Control
 * ================================================================ */

/*
 * Virtual structure control (Lewis & Tan, 1997; Ren & Beard, 2004).
 *
 * Each agent tracks a moving reference point on a virtual rigid body:
 *   p_i^d(t) = c(t) + s * R(t) * r_i
 *
 * where c(t) is the virtual center, R(t) the virtual orientation,
 * s the scale, and r_i the formation offset.
 *
 * The PD controller:
 *   u_i = -K_p (p_i - p_i^d) - K_d (v_i - v_i^d) + a_i^d
 *
 * with feedforward acceleration a_i^d for perfect tracking.
 *
 * When all agents perfectly track their virtual points,
 * the formation shape is maintained exactly.
 */
void formation_control_virtual_structure(
    const VirtualStructure *vs,
    const AgentState agents[],
    double K_p, double K_d,
    double control_output[][FORM_DIM_3D]);

/*
 * Formation reconfiguration: smoothly transition from one
 * virtual structure to another using time-varying weights:
 *
 *   r_i(t) = (1 - alpha(t)) * r_i^{old} + alpha(t) * r_i^{new}
 *
 * where alpha(t) is a smooth interpolation from 0 to 1.
 * This ensures collision-free reconfiguration when combined
 * with collision avoidance barriers.
 */
void formation_control_reconfigure(
    const VirtualStructure *vs_old,
    const VirtualStructure *vs_new,
    const AgentState agents[],
    double transition_time, double current_time,
    double K_p, double K_d,
    double control_output[][FORM_DIM_3D]);

/* ================================================================
 * L5: Behavior-Based Formation Control
 * ================================================================ */

/*
 * Behavior-based formation control (Balch & Arkin, 1998).
 *
 * Multiple behaviors compete/cooperate through weighted summation:
 *   u_i = w_formation * u_i^{form} + w_avoid * u_i^{avoid}
 *       + w_navigate * u_i^{nav} + w_center * u_i^{center}
 *
 * Behaviors:
 * - Formation keeping: maintain relative positions
 * - Obstacle avoidance: steer away from obstacles
 * - Goal seeking: move toward destination
 * - Formation centering: stay close to formation centroid
 *
 * The weights can be dynamically adjusted based on context
 * (e.g., increase w_avoid near obstacles).
 */
void formation_control_behavior_based(
    const AgentState agents[], int n,
    const double formation_ref[][FORM_DIM_3D],
    const double goal[FORM_DIM_3D],
    const double obstacles[][FORM_DIM_3D], int nobs,
    double w_form, double w_avoid, double w_nav, double w_center,
    double control_output[][FORM_DIM_3D]);

/* ================================================================
 * L6: Combined Formation Control with Safety
 * ================================================================ */

/*
 * Safety-critical formation control with Control Barrier
 * Functions (CBFs).
 *
 * Combines formation control with collision avoidance
 * through a quadratic program (QP):
 *
 *   minimize  ||u - u_nom||^2
 *   s.t.      h_dot(x) + alpha h(x) >= 0  (CBF constraint)
 *
 * where h(x) is a barrier function (e.g., inter-agent distance)
 * and u_nom is the nominal formation controller.
 *
 * This guarantees forward invariance of the safe set
 * (Ames et al., 2019 — Control Barrier Functions).
 */
void formation_control_safety_filter(
    const AgentState agents[], int n,
    const double u_nom[][FORM_DIM_3D],
    const CollisionBarrier *cb,
    double alpha_cbf,
    double control_output[][FORM_DIM_3D]);

/*
 * Decentralized formation control with connectivity maintenance.
 *
 * Ensures the communication graph remains connected by adding
 * a connectivity-preserving potential:
 *
 *   V_connect = sum_{(i,j) in E} 1 / ||p_i - p_j||^2
 *
 * This repulsive potential blows up as any edge length
 * approaches the maximum communication range, preventing
 * disconnection (Ji & Egerstedt, 2007).
 */
void formation_control_connectivity_preserving(
    const Framework *fw,
    const AgentState agents[],
    double comm_range,
    double K_form, double K_connect,
    double control_output[][FORM_DIM_3D]);

/*
 * Affine formation control (Lin et al., 2016 — L8 Advanced).
 *
 * Extends formation control to allow affine transformations
 * of the formation shape (translation, rotation, scaling, shear).
 *
 * Uses complex Laplacian (for 2D) or stress matrix for control.
 * The formation can dynamically scale, rotate, and shear
 * while maintaining shape quality.
 *
 * Key insight: The stress matrix Omega encodes all affine
 * motions of the framework. Under appropriate stress-based
 * control, the formation converges to an affine image of
 * the nominal configuration.
 */
void formation_control_affine(
    const Framework *fw,
    const AgentState agents[],
    const StressMatrix *target_stress,
    double gain,
    double control_output[][FORM_DIM_3D]);

/*
 * Distributed formation centroid estimation.
 *
 * Each agent estimates the formation centroid using
 * dynamic average consensus:
 *
 *   c_dot_i = gamma * sum_{j in N_i} (c_j - c_i) + p_dot_i
 *
 * This allows each agent to compute the centroid without
 * global knowledge — fundamental for decentralized
 * formation maneuver planning.
 */
void formation_centroid_estimate(
    const FormationGraph *g,
    const AgentState agents[],
    double gamma,
    double centroid_estimates[][FORM_DIM_3D]);

#endif /* FORMATION_CONTROL_H */
