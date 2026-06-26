/**
 * @file flocking.c
 * @brief Flocking behaviors: Reynolds, Olfati-Saber, Cucker-Smale, Vicsek.
 * Knowledge Coverage: L5 Algorithms, L6 Canonical Problems, L7 Applications
 *
 * References:
 * - Reynolds (1987) "Flocks, herds, and schools"
 * - Olfati-Saber (2006) "Flocking for multi-agent dynamic systems"
 * - Cucker & Smale (2007) "Emergent behavior in flocks"
 * - Vicsek et al. (1995) "Novel type of phase transition"
 */

#include "formation_types.h"
#include "flocking.h"
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <stdlib.h>

/* ================================================================
 * Reynolds Three-Rule Flocking (1987)
 * ================================================================ */

void flocking_reynolds(
    const AgentState agents[], int n,
    double r_sep, double r_align, double r_coh,
    double k_sep, double k_align, double k_coh,
    double control_output[][FORM_DIM_3D])
{
    int i, j, d, dim;
    if (!agents || !control_output || n <= 0) return;
    dim = agents[0].dim;

    for (i = 0; i < n; i++)
        for (d = 0; d < FORM_DIM_3D; d++)
            control_output[i][d] = 0.0;

    for (i = 0; i < n; i++) {
        double sep_force[FORM_DIM_3D] = {0.0, 0.0, 0.0};
        double align_force[FORM_DIM_3D] = {0.0, 0.0, 0.0};
        double coh_force[FORM_DIM_3D] = {0.0, 0.0, 0.0};
        int n_sep = 0, n_align = 0, n_coh = 0;
        double avg_v[FORM_DIM_3D] = {0.0, 0.0, 0.0};
        double avg_p[FORM_DIM_3D] = {0.0, 0.0, 0.0};

        for (j = 0; j < n; j++) {
            if (i == j) continue;
            double dist_sq = 0.0;
            double diff[FORM_DIM_3D];
            for (d = 0; d < dim; d++) {
                diff[d] = agents[j].position[d] - agents[i].position[d];
                dist_sq += diff[d] * diff[d];
            }
            double dist = sqrt(dist_sq);
            if (dist < FORM_EPS) continue;

            /* Separation: short-range repulsion */
            if (dist < r_sep) {
                double force = (r_sep - dist);
                for (d = 0; d < dim; d++)
                    sep_force[d] -= force * diff[d] / dist;
                n_sep++;
            }

            /* Alignment: velocity matching */
            if (dist < r_align) {
                for (d = 0; d < dim; d++)
                    avg_v[d] += agents[j].velocity[d];
                n_align++;
            }

            /* Cohesion: move toward center of neighbors */
            if (dist < r_coh) {
                for (d = 0; d < dim; d++)
                    avg_p[d] += agents[j].position[d];
                n_coh++;
            }
        }

        /* Compute alignment force */
        if (n_align > 0) {
            for (d = 0; d < dim; d++) {
                avg_v[d] /= (double)n_align;
                align_force[d] = avg_v[d] - agents[i].velocity[d];
            }
        }

        /* Compute cohesion force */
        if (n_coh > 0) {
            for (d = 0; d < dim; d++) {
                avg_p[d] /= (double)n_coh;
                coh_force[d] = avg_p[d] - agents[i].position[d];
            }
        }

        /* Combine forces */
        for (d = 0; d < dim; d++) {
            control_output[i][d] = k_sep * sep_force[d]
                                 + k_align * align_force[d]
                                 + k_coh * coh_force[d];
        }
    }
}

/* ================================================================
 * Olfati-Saber Alpha-Lattice Flocking (2006)
 * ================================================================ */

/* Sigma-norm: ||z||_sigma = (1/epsilon)*(sqrt(1+epsilon*||z||^2) - 1) */
static double sigma_norm(const double *z, int dim, double eps)
{
    double sq = 0.0;
    int d;
    for (d = 0; d < dim; d++) sq += z[d] * z[d];
    return (sqrt(1.0 + eps * sq) - 1.0) / eps;
}

/* Gradient of sigma-norm: grad_z ||z||_sigma = z / sqrt(1+eps*||z||^2) */
static void sigma_gradient(const double *z, int dim, double eps, double *grad)
{
    double sq = 0.0;
    int d;
    for (d = 0; d < dim; d++) sq += z[d] * z[d];
    double denom = sqrt(1.0 + eps * sq);
    for (d = 0; d < dim; d++) grad[d] = z[d] / denom;
}

/* Derivative of psi_alpha w.r.t. z (quadratic well: psi_alpha(z) = 0.5*(z-d)^2).
 * psi_alpha_deriv(z) = z - d_desired. */
static double psi_alpha_deriv(double z, double d_desired)
{
    return z - d_desired;
}

void flocking_olfati_saber(
    const AgentState agents[], int n,
    const FormationGraph *g,
    double d_desired, double r_comm,
    double c1_alpha, double c2_alpha,
    double control_output[][FORM_DIM_3D])
{
    int i, j, e, d, dim;
    double eps = 0.1; /* Sigma-norm parameter */
    if (!agents || !g || !control_output || n <= 0) return;
    dim = agents[0].dim;

    for (i = 0; i < n; i++)
        for (d = 0; d < FORM_DIM_3D; d++)
            control_output[i][d] = 0.0;

    /* Alpha-agent interaction (formation + velocity consensus) */
    for (e = 0; e < g->num_edges; e++) {
        i = g->edge_list[e][0];
        j = g->edge_list[e][1];
        double z[FORM_DIM_3D];
        double dist = 0.0;
        for (d = 0; d < dim; d++) {
            z[d] = agents[j].position[d] - agents[i].position[d];
            dist += z[d] * z[d];
        }
        dist = sqrt(dist);
        if (dist < FORM_EPS) continue;

        double sigma_z = sigma_norm(z, dim, eps);
        double phi_deriv = psi_alpha_deriv(sigma_z, d_desired);

        /* n_ij = sigma_gradient(z) = z / sqrt(1+eps*|z|^2) */
        double n_ij[FORM_DIM_3D];
        sigma_gradient(z, dim, eps, n_ij);

        double a_ij = (dist < r_comm) ? 1.0 : 0.0;

        for (d = 0; d < dim; d++) {
            double u_form = c1_alpha * phi_deriv * n_ij[d];
            double u_vel  = c2_alpha * a_ij
                          * (agents[j].velocity[d] - agents[i].velocity[d]);
            control_output[i][d] += u_form + u_vel;
            control_output[j][d] -= u_form + u_vel;
        }
    }
}

/* ================================================================
 * Cucker-Smale Flocking Model (2007)
 * ================================================================ */

void flocking_cucker_smale(
    const AgentState agents[], int n,
    double K, double beta,
    double control_output[][FORM_DIM_3D])
{
    int i, j, d, dim;
    if (!agents || !control_output || n <= 0) return;
    dim = agents[0].dim;

    for (i = 0; i < n; i++)
        for (d = 0; d < FORM_DIM_3D; d++)
            control_output[i][d] = 0.0;

    /* v_dot_i = (K/n) * sum_j psi(||p_j-p_i||) * (v_j - v_i)
     * where psi(r) = 1 / (1 + r^2)^beta
     *
     * Theorem (Cucker-Smale): If beta < 1/2, unconditional flocking
     * occurs from any initial configuration. */
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            if (i == j) continue;
            double dist_sq = 0.0;
            for (d = 0; d < dim; d++) {
                double diff = agents[i].position[d] - agents[j].position[d];
                dist_sq += diff * diff;
            }
            double psi = 1.0 / pow(1.0 + dist_sq, beta);
            for (d = 0; d < dim; d++) {
                control_output[i][d] += (K / (double)n) * psi
                    * (agents[j].velocity[d] - agents[i].velocity[d]);
            }
        }
    }
}

/* ================================================================
 * Vicsek Model (1995) — Discrete-Time Alignment
 * ================================================================ */

void flocking_vicsek_2d(
    AgentState agents[], int n,
    double r_neighbor, double speed,
    double noise_amplitude)
{
    int i, j, d;
    double new_theta[FORM_MAX_AGENTS];
    if (!agents || n <= 0) return;

    /* Absolute velocity = speed constant, direction = average of neighbors */
    for (i = 0; i < n; i++) {
        double sum_cos = 0.0, sum_sin = 0.0;
        int n_neighbors = 0;
        for (j = 0; j < n; j++) {
            double dist_sq = 0.0;
            for (d = 0; d < 2; d++) {
                double diff = agents[i].position[d] - agents[j].position[d];
                dist_sq += diff * diff;
            }
            if (sqrt(dist_sq) < r_neighbor) {
                /* Agent j's direction: orientation[0]=cos(theta), orientation[1]=sin(theta) */
                sum_cos += agents[j].orientation[0];
                sum_sin += agents[j].orientation[1];
                n_neighbors++;
            }
        }
        if (n_neighbors > 0) {
            double avg_theta = atan2(sum_sin / n_neighbors, sum_cos / n_neighbors);
            /* Add noise uniformly distributed in [-eta/2, eta/2] */
            double noise = noise_amplitude * ((double)rand() / RAND_MAX - 0.5);
            new_theta[i] = avg_theta + noise;
        } else {
            new_theta[i] = atan2(agents[i].orientation[1],
                                 agents[i].orientation[0]);
        }
    }

    /* Update positions and orientations */
    for (i = 0; i < n; i++) {
        agents[i].orientation[0] = cos(new_theta[i]);
        agents[i].orientation[1] = sin(new_theta[i]);
        agents[i].position[0] += speed * agents[i].orientation[0];
        agents[i].position[1] += speed * agents[i].orientation[1];
        agents[i].velocity[0] = speed * agents[i].orientation[0];
        agents[i].velocity[1] = speed * agents[i].orientation[1];
    }
}

/* ================================================================
 * Collective Navigation & Obstacle Avoidance
 * ================================================================ */

void flocking_navigate_to_goal(
    const AgentState agents[], int n,
    const double goal[FORM_DIM_3D],
    const FormationGraph *g,
    double c1_gamma, double c2_gamma,
    double control_output[][FORM_DIM_3D])
{
    int i, d, dim;
    if (!agents || !goal || !g || !control_output || n <= 0) return;
    dim = agents[0].dim;

    for (i = 0; i < n; i++) {
        for (d = 0; d < dim; d++) {
            double pos_err = agents[i].position[d] - goal[d];
            double vel_term = agents[i].velocity[d];
            control_output[i][d] -= c1_gamma * pos_err + c2_gamma * vel_term;
        }
    }
}

void flocking_obstacle_avoidance(
    const AgentState agents[], int n,
    const double obstacles[][FORM_DIM_3D], int nobs,
    double r_avoid, double k_avoid,
    double control_output[][FORM_DIM_3D])
{
    int i, k, d, dim;
    if (!agents || !obstacles || !control_output || n <= 0 || nobs <= 0) return;
    dim = agents[0].dim;

    for (i = 0; i < n; i++) {
        for (k = 0; k < nobs; k++) {
            double diff[FORM_DIM_3D];
            double dist_sq = 0.0;
            for (d = 0; d < dim; d++) {
                diff[d] = agents[i].position[d] - obstacles[k][d];
                dist_sq += diff[d] * diff[d];
            }
            double dist = sqrt(dist_sq);
            if (dist < FORM_EPS) continue;
            if (dist < r_avoid) {
                /* Repulsive force: F = k_avoid * (r_avoid - dist) / dist */
                double force = k_avoid * (r_avoid - dist) / dist;
                for (d = 0; d < dim; d++)
                    control_output[i][d] += force * diff[d] / dist;
            }
        }
    }
}

/* ================================================================
 * Flocking Metrics
 * ================================================================ */

void flocking_metrics(
    const AgentState agents[], int n,
    double *order_parameter,
    double *centroid_out,
    double *mean_nn_dist,
    double *flock_area)
{
    int i, j, d, dim;
    if (!agents || n <= 0) return;
    dim = agents[0].dim;

    /* Order parameter: phi = (1/n) * ||sum_i v_i / |v_i||| */
    double sum_v_dir[FORM_DIM_3D] = {0.0, 0.0, 0.0};
    int valid = 0;
    for (i = 0; i < n; i++) {
        double speed = 0.0;
        for (d = 0; d < dim; d++)
            speed += agents[i].velocity[d] * agents[i].velocity[d];
        speed = sqrt(speed);
        if (speed > FORM_EPS) {
            for (d = 0; d < dim; d++)
                sum_v_dir[d] += agents[i].velocity[d] / speed;
            valid++;
        }
    }
    if (order_parameter && valid > 0) {
        double norm = 0.0;
        for (d = 0; d < dim; d++) norm += sum_v_dir[d] * sum_v_dir[d];
        *order_parameter = sqrt(norm) / (double)valid;
    }

    /* Group centroid */
    if (centroid_out) {
        for (d = 0; d < dim; d++) {
            centroid_out[d] = 0.0;
            for (i = 0; i < n; i++)
                centroid_out[d] += agents[i].position[d];
            centroid_out[d] /= (double)n;
        }
    }

    /* Mean nearest-neighbor distance */
    if (mean_nn_dist) {
        double total_min_dist = 0.0;
        for (i = 0; i < n; i++) {
            double min_dist = 1e10;
            for (j = 0; j < n; j++) {
                if (i == j) continue;
                double dist_sq = 0.0;
                for (d = 0; d < dim; d++) {
                    double diff = agents[i].position[d] - agents[j].position[d];
                    dist_sq += diff * diff;
                }
                double dist = sqrt(dist_sq);
                if (dist < min_dist) min_dist = dist;
            }
            total_min_dist += min_dist;
        }
        *mean_nn_dist = total_min_dist / (double)n;
    }

    /* Flock area: approximate using bounding box */
    if (flock_area) {
        double min_x = agents[0].position[0], max_x = min_x;
        double min_y = agents[0].position[1], max_y = min_y;
        for (i = 1; i < n; i++) {
            if (agents[i].position[0] < min_x) min_x = agents[i].position[0];
            if (agents[i].position[0] > max_x) max_x = agents[i].position[0];
            if (agents[i].position[1] < min_y) min_y = agents[i].position[1];
            if (agents[i].position[1] > max_y) max_y = agents[i].position[1];
        }
        *flock_area = (max_x - min_x) * (max_y - min_y);
    }
}
