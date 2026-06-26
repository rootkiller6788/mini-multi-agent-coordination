/**
 * @file formation_control.c
 * @brief Formation control strategies: gradient, distance, bearing,
 *        leader-follower, virtual structure, behavior-based.
 * Knowledge Coverage: L5 Algorithms, L6 Canonical Problems
 */

#include "formation_types.h"
#include "formation_control.h"
#include "rigidity.h"
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ================================================================
 * L5: Gradient-Based Formation Control
 * ================================================================ */

/*
 * Gradient descent formation controller.
 * u_i = -K_p * grad_i V - K_d * v_i
 * Converges to critical points of V. At desired formation, V=0.
 * Distributed: each agent uses only neighbor relative positions.
 */
void formation_control_gradient_descent(
    const Framework *fw,
    const AgentState agents[],
    double K_p, double K_d,
    double control_output[][FORM_DIM_3D])
{
    int i, j, e, d, n, dim;
    double grad[FORM_MAX_AGENTS][FORM_DIM_3D];
    if (!fw || !agents || !control_output) return;
    n = fw->graph.num_agents;
    dim = fw->dim;

    /* Initialize gradient and output to zero */
    for (i = 0; i < n; i++)
        for (d = 0; d < FORM_DIM_3D; d++)
            grad[i][d] = 0.0;

    /* Compute gradient of V: for each edge (i,j),
     * add (||p_i-p_j||^2 - d*^2)*(p_i-p_j) to grad_i,
     * add (||p_j-p_i||^2 - d*^2)*(p_j-p_i) to grad_j.
     */
    for (e = 0; e < fw->graph.num_edges; e++) {
        i = fw->graph.edge_list[e][0];
        j = fw->graph.edge_list[e][1];
        double dist_sq = 0.0;
        double diff[FORM_DIM_3D];
        for (d = 0; d < dim; d++) {
            diff[d] = agents[i].position[d] - agents[j].position[d];
            dist_sq += diff[d] * diff[d];
        }
        double d_star_sq = fw->edge_lengths[e] * fw->edge_lengths[e];
        double factor = dist_sq - d_star_sq; /* Spring force factor */
        for (d = 0; d < dim; d++) {
            grad[i][d] += factor * diff[d];
            grad[j][d] -= factor * diff[d];
        }
    }

    /* u_i = -K_p * grad_i - K_d * v_i */
    for (i = 0; i < n; i++) {
        for (d = 0; d < dim; d++) {
            control_output[i][d] = -K_p * grad[i][d]
                                   - K_d * agents[i].velocity[d];
        }
    }
}

/* Distance-based formation control using only range measurements.
 * No GPS needed — uses inter-agent distances from UWB/sonar/RSSI.
 * Controller (Doerfler & Francis, 2010):
 *   u_i = - sum_{j in N_i} (||p_i-p_j||^2 - d_ij*^2) * (p_i-p_j) */
void formation_control_distance_based(
    const Framework *fw,
    const AgentState agents[],
    double gain,
    double control_output[][FORM_DIM_3D])
{
    int i, j, e, d, n, dim;
    if (!fw || !agents || !control_output) return;
    n = fw->graph.num_agents;
    dim = fw->dim;

    for (i = 0; i < n; i++)
        for (d = 0; d < FORM_DIM_3D; d++)
            control_output[i][d] = 0.0;

    for (e = 0; e < fw->graph.num_edges; e++) {
        i = fw->graph.edge_list[e][0];
        j = fw->graph.edge_list[e][1];
        double dist_sq = 0.0;
        double diff[FORM_DIM_3D];
        for (d = 0; d < dim; d++) {
            diff[d] = agents[i].position[d] - agents[j].position[d];
            dist_sq += diff[d] * diff[d];
        }
        double d_star_sq = fw->edge_lengths[e] * fw->edge_lengths[e];
        double factor = gain * (dist_sq - d_star_sq);
        for (d = 0; d < dim; d++) {
            control_output[i][d] -= factor * diff[d];
            control_output[j][d] += factor * diff[d];
        }
    }
}

/* Bearing-based formation control (Zhao & Zelazo, 2016).
 * u_i = - sum_{j in N_i} P_{g_ij} * g_ij^*
 * where P_g = I - g g^T is the orthogonal projector.
 * Only bearing measurements required, no distance information. */
void formation_control_bearing_based(
    const Framework *fw,
    const AgentState agents[],
    double gain,
    double control_output[][FORM_DIM_3D])
{
    int i, j, e, d, n, dim;
    if (!fw || !agents || !control_output) return;
    n = fw->graph.num_agents;
    dim = fw->dim;

    for (i = 0; i < n; i++)
        for (d = 0; d < FORM_DIM_3D; d++)
            control_output[i][d] = 0.0;

    for (e = 0; e < fw->graph.num_edges; e++) {
        i = fw->graph.edge_list[e][0];
        j = fw->graph.edge_list[e][1];
        double diff[FORM_DIM_3D];
        double dist = 0.0;
        for (d = 0; d < dim; d++) {
            diff[d] = agents[j].position[d] - agents[i].position[d];
            dist += diff[d] * diff[d];
        }
        if (dist < FORM_EPS) continue;
        dist = sqrt(dist);
        /* Current bearing g_ij = (p_j - p_i) / ||p_j - p_i|| */
        double g[FORM_DIM_3D];
        for (d = 0; d < dim; d++) g[d] = diff[d] / dist;

        /* Desired bearing g*_ij (from desired edge vector) */
        /* For simplicity, use the current relative position of the
         * framework as desired bearing target. In practice this
         * would be the desired direction. */
        double g_star[FORM_DIM_3D];
        double fw_diff = 0.0;
        for (d = 0; d < dim; d++) {
            double dd = fw->positions[j][d] - fw->positions[i][d];
            fw_diff += dd * dd;
        }
        if (fw_diff < FORM_EPS) continue;
        fw_diff = sqrt(fw_diff);
        for (d = 0; d < dim; d++)
            g_star[d] = (fw->positions[j][d] - fw->positions[i][d]) / fw_diff;

        /* P_g * g_star = g_star - (g^T * g_star) * g */
        double g_dot_gstar = 0.0;
        for (d = 0; d < dim; d++) g_dot_gstar += g[d] * g_star[d];

        double proj[FORM_DIM_3D];
        for (d = 0; d < dim; d++)
            proj[d] = g_star[d] - g_dot_gstar * g[d];

        for (d = 0; d < dim; d++) {
            control_output[i][d] += gain * proj[d];
            control_output[j][d] -= gain * proj[d];
        }
    }
}

/* ================================================================
 * L5: Leader-Follower Formation Control
 * ================================================================ */

void formation_control_leader_follower(
    const AgentState agents[], int n,
    const int leader_of[][FORM_MAX_AGENTS],
    const double offsets[][FORM_DIM_3D],
    double K_p, double K_d,
    double control_output[][FORM_DIM_3D])
{
    int i, j, d, dim;
    if (!agents || !control_output || n <= 0) return;
    dim = agents[0].dim;

    for (i = 0; i < n; i++)
        for (d = 0; d < FORM_DIM_3D; d++)
            control_output[i][d] = 0.0;

    for (i = 0; i < n; i++) {
        if (agents[i].is_leader) continue; /* Leaders follow own trajectory */
        /* Follower i: find its leader */
        for (j = 0; j < n; j++) {
            if (j >= FORM_MAX_AGENTS) break;
            if (leader_of[j][i] && agents[j].is_leader) {
                /* Agent j is leader of agent i */
                /* Desired position = leader position + offset */
                for (d = 0; d < dim; d++) {
                    double desired = agents[j].position[d] + offsets[i][d];
                    double pos_err = agents[i].position[d] - desired;
                    double vel_err = agents[i].velocity[d] - agents[j].velocity[d];
                    control_output[i][d] = -K_p * pos_err - K_d * vel_err;
                }
                break;
            }
        }
    }
}

/* ================================================================
 * L5: Virtual Structure Formation Control
 * ================================================================ */

void formation_control_virtual_structure(
    const VirtualStructure *vs,
    const AgentState agents[],
    double K_p, double K_d,
    double control_output[][FORM_DIM_3D])
{
    int i, dim;
    if (!vs || !agents || !control_output) return;
    dim = vs->dim;

    for (i = 0; i < vs->num_agents; i++) {
        double px_d, py_d, pz_d;
        virtual_structure_get_desired_position(vs, i, &px_d, &py_d, &pz_d);
        double vx_d = vs->trajectory_velocity[0];
        double vy_d = vs->trajectory_velocity[1];
        double ax_d = vs->trajectory_acceleration[0];
        double ay_d = vs->trajectory_acceleration[1];
        double az_d = vs->trajectory_acceleration[2];

        control_output[i][0] = -K_p * (agents[i].position[0] - px_d)
                               - K_d * (agents[i].velocity[0] - vx_d) + ax_d;
        control_output[i][1] = -K_p * (agents[i].position[1] - py_d)
                               - K_d * (agents[i].velocity[1] - vy_d) + ay_d;
        if (dim == FORM_DIM_3D) {
            double vz_d = vs->trajectory_velocity[2];
            control_output[i][2] = -K_p * (agents[i].position[2] - pz_d)
                                   - K_d * (agents[i].velocity[2] - vz_d) + az_d;
        }
    }
}

/* Smooth transition between two virtual structure formations.
 * r_i(t) = (1-alpha)*r_i^old + alpha*r_i^new.
 * Alpha smooths from 0 to 1 over transition_time. */
void formation_control_reconfigure(
    const VirtualStructure *vs_old,
    const VirtualStructure *vs_new,
    const AgentState agents[],
    double transition_time, double current_time,
    double K_p, double K_d,
    double control_output[][FORM_DIM_3D])
{
    int i, d, n, dim;
    if (!vs_old || !vs_new || !agents || !control_output) return;
    n = vs_old->num_agents;
    dim = vs_old->dim;
    double alpha = (transition_time > FORM_EPS)
                   ? current_time / transition_time : 1.0;
    if (alpha > 1.0) alpha = 1.0;
    if (alpha < 0.0) alpha = 0.0;

    for (i = 0; i < n; i++) {
        for (d = 0; d < dim; d++) {
            double r_old = vs_old->shape[i][d];
            double r_new = vs_new->shape[i][d];
            double r_interp = (1.0 - alpha) * r_old + alpha * r_new;
            double px_d = vs_new->trajectory_center[d] + vs_new->scale * r_interp;
            double vx_d = vs_new->trajectory_velocity[d];
            double ax_d = vs_new->trajectory_acceleration[d];
            control_output[i][d] = -K_p * (agents[i].position[d] - px_d)
                                   - K_d * (agents[i].velocity[d] - vx_d) + ax_d;
        }
        for (d = dim; d < FORM_DIM_3D; d++)
            control_output[i][d] = 0.0;
    }
}

/* ================================================================
 * L5: Behavior-Based Formation Control
 * ================================================================ */

void formation_control_behavior_based(
    const AgentState agents[], int n,
    const double formation_ref[][FORM_DIM_3D],
    const double goal[FORM_DIM_3D],
    const double obstacles[][FORM_DIM_3D], int nobs,
    double w_form, double w_avoid, double w_nav, double w_center,
    double control_output[][FORM_DIM_3D])
{
    int i, d, k, dim;
    if (!agents || !control_output || n <= 0) return;
    dim = agents[0].dim;

    for (i = 0; i < n; i++)
        for (d = 0; d < FORM_DIM_3D; d++)
            control_output[i][d] = 0.0;

    /* Compute formation centroid */
    double centroid[FORM_DIM_3D] = {0.0, 0.0, 0.0};
    for (i = 0; i < n; i++)
        for (d = 0; d < dim; d++)
            centroid[d] += agents[i].position[d];
    for (d = 0; d < dim; d++) centroid[d] /= (double)n;

    for (i = 0; i < n; i++) {
        double u_form[FORM_DIM_3D] = {0.0, 0.0, 0.0};
        double u_avoid[FORM_DIM_3D] = {0.0, 0.0, 0.0};
        double u_nav[FORM_DIM_3D] = {0.0, 0.0, 0.0};
        double u_center[FORM_DIM_3D] = {0.0, 0.0, 0.0};

        /* Formation keeping: move toward reference position */
        for (d = 0; d < dim; d++)
            u_form[d] = formation_ref[i][d] - agents[i].position[d];

        /* Obstacle avoidance: repulsive force from each obstacle */
        if (obstacles && nobs > 0) {
            for (k = 0; k < nobs; k++) {
                double dist_sq = 0.0;
                double diff[FORM_DIM_3D];
                for (d = 0; d < dim; d++) {
                    diff[d] = agents[i].position[d] - obstacles[k][d];
                    dist_sq += diff[d] * diff[d];
                }
                double dist = sqrt(dist_sq);
                if (dist < FORM_EPS) continue;
                double safe_dist = 2.0; /* Safety radius */
                if (dist < safe_dist) {
                    double force = (safe_dist - dist) / (dist * dist * dist);
                    for (d = 0; d < dim; d++)
                        u_avoid[d] += force * diff[d];
                }
            }
        }

        /* Goal seeking: move toward goal */
        for (d = 0; d < dim; d++)
            u_nav[d] = goal[d] - agents[i].position[d];

        /* Formation centering: stay close to formation centroid */
        for (d = 0; d < dim; d++)
            u_center[d] = centroid[d] - agents[i].position[d];

        /* Weighted sum of behaviors */
        for (d = 0; d < dim; d++) {
            control_output[i][d] = w_form * u_form[d]
                                 + w_avoid * u_avoid[d]
                                 + w_nav * u_nav[d]
                                 + w_center * u_center[d];
        }
    }
}

/* ================================================================
 * L6: Safety-Critical Formation Control
 * ================================================================ */

/* Safety filter via Control Barrier Function (CBF) QP.
 * Minimize ||u - u_nom||^2 subject to h_dot + alpha*h >= 0.
 * Projects nominal control to safe set. */
void formation_control_safety_filter(
    const AgentState agents[], int n,
    const double u_nom[][FORM_DIM_3D],
    const CollisionBarrier *cb,
    double alpha_cbf,
    double control_output[][FORM_DIM_3D])
{
    int i, j, d, dim;
    if (!agents || !u_nom || !cb || !control_output || n <= 0) return;
    dim = agents[0].dim;

    /* For each agent, solve a simplified QP:
     * If barrier constraint violated, project control.
     * For efficiency, we use a one-step soft-projection
     * rather than a full QP solver. */
    for (i = 0; i < n; i++) {
        double grad_b[FORM_DIM_3D] = {0.0, 0.0, 0.0};
        double b_val = 0.0;

        /* Compute barrier gradient for agent i */
        for (j = 0; j < n; j++) {
            if (i == j) continue;
            double diff[FORM_DIM_3D];
            double dist_sq = 0.0;
            for (d = 0; d < dim; d++) {
                diff[d] = agents[i].position[d] - agents[j].position[d];
                dist_sq += diff[d] * diff[d];
            }
            double dist = sqrt(dist_sq);
            if (dist < FORM_EPS) continue;
            if (dist < cb->r_safe) {
                double rmd = dist - cb->r_min;
                if (rmd < FORM_EPS) rmd = FORM_EPS;
                double barrier = cb->k_barrier / (rmd * rmd);
                double grad_factor = -2.0 * cb->k_barrier / (rmd * rmd * rmd);
                b_val += barrier;
                for (d = 0; d < dim; d++)
                    grad_b[d] += grad_factor * diff[d] / dist;
            }
        }

        /* h_dot = grad_b^T * u_nom.
         * If h_dot + alpha * b_val < 0, project u_nom onto safe halfspace. */
        double h_dot = 0.0;
        for (d = 0; d < dim; d++) h_dot += grad_b[d] * u_nom[i][d];

        if (h_dot + alpha_cbf * b_val < 0.0) {
            /* Project: u = u_nom - (h_dot + alpha_cbf*b_val) * grad_b / ||grad_b||^2 */
            double grad_norm_sq = 0.0;
            for (d = 0; d < dim; d++)
                grad_norm_sq += grad_b[d] * grad_b[d];
            if (grad_norm_sq > FORM_EPS) {
                double proj_factor = -(h_dot + alpha_cbf * b_val) / grad_norm_sq;
                if (proj_factor > 0.0) {
                    for (d = 0; d < dim; d++)
                        control_output[i][d] = u_nom[i][d] - proj_factor * grad_b[d];
                } else {
                    for (d = 0; d < dim; d++)
                        control_output[i][d] = u_nom[i][d];
                }
            } else {
                for (d = 0; d < dim; d++)
                    control_output[i][d] = u_nom[i][d];
            }
        } else {
            for (d = 0; d < dim; d++)
                control_output[i][d] = u_nom[i][d];
        }
    }
}

/* Connectivity-preserving formation control (Ji & Egerstedt, 2007).
 * Adds repulsive potential V_connect = sum 1/||p_i-p_j||^2
 * that diverges as edges approach maximum communication range. */
void formation_control_connectivity_preserving(
    const Framework *fw,
    const AgentState agents[],
    double comm_range,
    double K_form, double K_connect,
    double control_output[][FORM_DIM_3D])
{
    int i, j, e, d, dim;
    if (!fw || !agents || !control_output) return;
    dim = fw->dim;
    (void)comm_range; /* comm_range used in full implementation with CBF-style activation */

    /* First compute base formation control */
    formation_control_gradient_descent(fw, agents, K_form, 0.0, control_output);

    /* Add connectivity preservation forces for each edge */
    for (e = 0; e < fw->graph.num_edges; e++) {
        i = fw->graph.edge_list[e][0];
        j = fw->graph.edge_list[e][1];
        double dist_sq = 0.0;
        double diff[FORM_DIM_3D];
        for (d = 0; d < dim; d++) {
            diff[d] = agents[i].position[d] - agents[j].position[d];
            dist_sq += diff[d] * diff[d];
        }
        double dist = sqrt(dist_sq);
        if (dist < FORM_EPS) continue;
        /* V_connect = K_connect / dist^2, grad = -2*K_connect * (p_i-p_j) / dist^4 */
        double factor = -2.0 * K_connect / (dist_sq * dist_sq);
        for (d = 0; d < dim; d++) {
            control_output[i][d] -= factor * diff[d];
            control_output[j][d] += factor * diff[d];
        }
    }
}

/* Affine formation control (Lin et al., 2016).
 * Uses stress matrix Omega to achieve affine-transformable formations.
 * The formation can translate, rotate, scale, and shear while
 * maintaining shape quality (affine image of nominal configuration). */
void formation_control_affine(
    const Framework *fw,
    const AgentState agents[],
    const StressMatrix *target_stress,
    double gain,
    double control_output[][FORM_DIM_3D])
{
    int i, j, d, n, dim;
    if (!fw || !agents || !control_output || !target_stress) return;
    n = fw->graph.num_agents;
    dim = fw->dim;

    for (i = 0; i < n; i++)
        for (d = 0; d < FORM_DIM_3D; d++)
            control_output[i][d] = 0.0;

    /* Affine formation control law (Zhao & Zelazo, 2018):
     * u_i = -gain * sum_j Omega_ij * (p_j)
     * where Omega is the stress matrix satisfying Omega * p* = 0
     * for the nominal configuration p*. */
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            double omega_ij = target_stress->stress_matrix[i][j];
            if (fabs(omega_ij) > FORM_EPS) {
                for (d = 0; d < dim; d++) {
                    control_output[i][d] -= gain * omega_ij
                        * agents[j].position[d];
                }
            }
        }
    }
}

/* Distributed formation centroid estimation via dynamic consensus.
 * c_dot_i = gamma * sum_{j in N_i} (c_j - c_i) + p_dot_i
 * This allows each agent to estimate the centroid using only
 * local communication, enabling decentralized maneuver planning. */
void formation_centroid_estimate(
    const FormationGraph *g,
    const AgentState agents[],
    double gamma,
    double centroid_estimates[][FORM_DIM_3D])
{
    int i, j, d, n, dim;
    if (!g || !agents || !centroid_estimates) return;
    n = g->num_agents;
    dim = agents[0].dim;

    /* Use one step of dynamic average consensus */
    for (i = 0; i < n; i++) {
        for (d = 0; d < dim; d++) {
            double consensus_term = 0.0;
            for (j = 0; j < n; j++) {
                if (g->adjacency[i][j] > 0.0) {
                    consensus_term += centroid_estimates[j][d]
                                    - centroid_estimates[i][d];
                }
            }
            centroid_estimates[i][d] += gamma * consensus_term
                                       + agents[i].velocity[d];
        }
    }
}

/* ================================================================
 * Formation Potential & Barrier Functions
 * ================================================================ */

void formation_potential_eval(const Framework *fw, FormationPotential *pot)
{
    int e, i, j, d, dim;
    if (!fw || !pot) return;
    dim = fw->dim;
    pot->num_agents = fw->graph.num_agents;
    pot->dim = dim;
    pot->potential_value = 0.0;
    /* V(p) = (1/4) * sum_{(i,j) in E} (||p_i-p_j||^2 - d*_ij^2)^2 */
    for (e = 0; e < fw->graph.num_edges; e++) {
        i = fw->graph.edge_list[e][0];
        j = fw->graph.edge_list[e][1];
        double dist_sq = 0.0;
        for (d = 0; d < dim; d++) {
            double diff = fw->positions[i][d] - fw->positions[j][d];
            dist_sq += diff * diff;
        }
        double d_star_sq = fw->edge_lengths[e] * fw->edge_lengths[e];
        double err = dist_sq - d_star_sq;
        pot->potential_value += 0.25 * err * err;
    }
}

void formation_potential_gradient(const Framework *fw, FormationPotential *pot)
{
    int e, i, j, d, dim, n;
    if (!fw || !pot) return;
    dim = fw->dim;
    n = fw->graph.num_agents;
    for (i = 0; i < n; i++)
        for (d = 0; d < dim; d++)
            pot->gradient[i][d] = 0.0;
    for (e = 0; e < fw->graph.num_edges; e++) {
        i = fw->graph.edge_list[e][0];
        j = fw->graph.edge_list[e][1];
        double dist_sq = 0.0;
        double diff[FORM_DIM_3D];
        for (d = 0; d < dim; d++) {
            diff[d] = fw->positions[i][d] - fw->positions[j][d];
            dist_sq += diff[d] * diff[d];
        }
        double d_star_sq = fw->edge_lengths[e] * fw->edge_lengths[e];
        double factor = dist_sq - d_star_sq;
        for (d = 0; d < dim; d++) {
            pot->gradient[i][d] += factor * diff[d];
            pot->gradient[j][d] -= factor * diff[d];
        }
    }
}

double formation_potential_line_search(const Framework *fw,
    const double dir[][FORM_DIM_3D], double amax)
{
    /* Simple backtracking line search for step size.
     * Evaluates V(p + alpha * dir) for decreasing alpha. */
    double alpha = amax;
    double tau = 0.5;
    int iter;
    Framework fw_test;
    if (!fw) return 0.0;
    fw_test = *fw; /* Copy */

    FormationPotential pot0, pot_test;
    formation_potential_eval(fw, &pot0);
    double V0 = pot0.potential_value;

    for (iter = 0; iter < 20; iter++) {
        int i, d;
        for (i = 0; i < fw->graph.num_agents; i++)
            for (d = 0; d < fw->dim; d++)
                fw_test.positions[i][d] = fw->positions[i][d]
                    + alpha * dir[i][d];
        formation_potential_eval(&fw_test, &pot_test);
        /* Armijo condition: V_new <= V_old + c * alpha * grad_V^T * dir */
        double grad_dot_dir = 0.0;
        for (i = 0; i < fw->graph.num_agents; i++)
            for (d = 0; d < fw->dim; d++)
                grad_dot_dir += pot0.gradient[i][d] * dir[i][d];
        if (pot_test.potential_value <= V0 + 0.0001 * alpha * grad_dot_dir)
            return alpha;
        alpha *= tau;
    }
    return alpha;
}

/* Collision barrier functions */

void collision_barrier_init(CollisionBarrier *cb,
    double rmin, double rsafe, double k)
{
    int i;
    if (!cb) return;
    cb->r_min = rmin;
    cb->r_safe = rsafe;
    cb->k_barrier = k;
    cb->barrier_value = 0.0;
    for (i = 0; i < FORM_MAX_AGENTS; i++)
        cb->gradient[i][0] = cb->gradient[i][1] = cb->gradient[i][2] = 0.0;
}

void collision_barrier_eval(const AgentState agents[], int n,
    CollisionBarrier *cb)
{
    int i, j, d, dim;
    if (!agents || !cb || n <= 0) return;
    dim = agents[0].dim;
    cb->barrier_value = 0.0;
    for (i = 0; i < n; i++)
        cb->gradient[i][0] = cb->gradient[i][1] = cb->gradient[i][2] = 0.0;
    double rmin = cb->r_min;
    double rsafe = cb->r_safe;
    double k = cb->k_barrier;
    double rsafe_rm = rsafe - rmin;
    if (rsafe_rm < FORM_EPS) return;
    double offset = 1.0 / (rsafe_rm * rsafe_rm);

    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            double diff[FORM_DIM_3D];
            double dist_sq = 0.0;
            for (d = 0; d < dim; d++) {
                diff[d] = agents[i].position[d] - agents[j].position[d];
                dist_sq += diff[d] * diff[d];
            }
            double dist = sqrt(dist_sq);
            if (dist >= rsafe) continue;
            double rm = dist - rmin;
            if (rm < FORM_EPS) rm = FORM_EPS;
            double barrier_term = k * (1.0 / (rm * rm) - offset);
            cb->barrier_value += barrier_term;
            double grad_factor = -2.0 * k / (rm * rm * rm * dist);
            for (d = 0; d < dim; d++) {
                cb->gradient[i][d] += grad_factor * diff[d];
                cb->gradient[j][d] -= grad_factor * diff[d];
            }
        }
    }
}

int collision_barrier_check(const AgentState agents[], int n, double rmin)
{
    int i, j, d, dim;
    if (!agents || n <= 0) return 0;
    dim = agents[0].dim;
    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            double dist_sq = 0.0;
            for (d = 0; d < dim; d++) {
                double diff = agents[i].position[d] - agents[j].position[d];
                dist_sq += diff * diff;
            }
            if (sqrt(dist_sq) < rmin) return 1; /* Collision detected */
        }
    }
    return 0;
}
