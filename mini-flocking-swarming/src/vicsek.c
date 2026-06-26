/**
 * mini-flocking-swarming: Vicsek Model (L5 Algorithms, L6 Canonical Problem)
 *
 * Implements the Vicsek et al. (1995) model of self-propelled particles.
 * This is a minimal model that exhibits a non-equilibrium phase transition
 * from disordered motion to ordered collective motion as noise decreases.
 *
 * Knowledge Points:
 *   L2: Non-equilibrium phase transitions
 *   L5: Vicsek update rule
 *   L6: Vicsek phase transition (canonical problem)
 *   L8: Finite-size scaling analysis
 *
 * The Vicsek model (1995):
 *   N particles move with constant speed v0 on a 2D plane with periodic BC.
 *   At each time step, particle i updates its direction to the average
 *   direction of particles within radius R (including itself), plus noise.
 *
 *   theta_i(t+1) = arctan( <sin(theta_j)>_{R}, <cos(theta_j)>_{R} ) + Delta_theta
 *   x_i(t+1) = x_i(t) + v0 * (cos(theta_i), sin(theta_i)) * dt
 *
 * Phase transition:
 *   - Low noise (eta < eta_c): ordered phase, phi ~ 1
 *   - High noise (eta > eta_c): disordered phase, phi ~ 0
 *   - eta_c depends on density rho = N/L^2 and speed v0
 *
 * References:
 *   Vicsek et al. (1995) PRL 75:1226-1229
 *   Gregoire & Chate (2004) PRL 92:025702 - Onset of collective motion
 *   Toner & Tu (1995) PRL 75:4326 - Hydrodynamic theory
 */

#include "flocking.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ===== Vicsek Update Step (L5 Algorithms) ===== */

/* Simple LCG random number generator for reproducibility */
static double vicsek_random_uniform(unsigned int *state) {
    *state = *state * 1103515245 + 12345;
    return (double)((*state) & 0x7FFFFFFF) / (double)0x7FFFFFFF;
}

void vicsek_update_step(swarm_state_t *swarm,
                        const vicsek_params_t *params,
                        unsigned int *rng_state) {
    /* Single time step of the Vicsek model.
     *
     * Algorithm (per agent i):
     *   1. Find neighbors j such that ||x_i - x_j|| <= interaction_radius
     *   2. Compute average direction:
     *        sin_avg = sum_j sin(theta_j), cos_avg = sum_j cos(theta_j)
     *        theta_bar = atan2(sin_avg, cos_avg)
     *   3. Add noise: theta_new = theta_bar + eta * (2*rand() - 1) * pi
     *   4. Update position: x_i += v0 * (cos(theta_new), sin(theta_new)) * dt
     *
     * The direction averaging uses sin/cos to correctly handle
     * the circular nature of angles (avoiding the 0/2pi discontinuity).
     *
     * Complexity: O(N^2) per step
     */
    double *new_theta;
    int i, j;
    double interaction_r_sq;
    double v0, noise_eta;

    if (swarm == NULL || params == NULL || rng_state == NULL) return;
    if (swarm->agents == NULL) return;

    interaction_r_sq = params->interaction_radius * params->interaction_radius;
    v0 = params->speed;
    noise_eta = params->noise_amplitude;

    new_theta = (double *)malloc(swarm->config.num_agents * sizeof(double));
    if (new_theta == NULL) return;

    /* Step 1: Compute new directions for all agents */
    for (i = 0; i < swarm->config.num_agents; i++) {
        double sin_sum = 0.0, cos_sum = 0.0;
        int neighbor_count = 0;

        /* Include self in average (standard Vicsek convention) */
        sin_sum += sin(swarm->agents[i].heading);
        cos_sum += cos(swarm->agents[i].heading);
        neighbor_count = 1;

        for (j = 0; j < swarm->config.num_agents; j++) {
            if (i == j) continue;

            double d_sq = vec2d_distance_sq(swarm->agents[i].pos,
                                            swarm->agents[j].pos);
            if (d_sq <= interaction_r_sq) {
                sin_sum += sin(swarm->agents[j].heading);
                cos_sum += cos(swarm->agents[j].heading);
                neighbor_count++;
            }
        }

        /* Average direction using atan2 for correct circular averaging */
        double avg_theta = atan2(sin_sum / neighbor_count,
                                 cos_sum / neighbor_count);

        /* Add uniform noise: Delta_theta in [-eta*pi, eta*pi] */
        double noise = noise_eta * M_PI * (2.0 * vicsek_random_uniform(rng_state) - 1.0);
        new_theta[i] = avg_theta + noise;

        /* Normalize to [-pi, pi] */
        while (new_theta[i] > M_PI)  new_theta[i] -= 2.0 * M_PI;
        while (new_theta[i] < -M_PI) new_theta[i] += 2.0 * M_PI;
    }

    /* Step 2: Update positions and velocities */
    for (i = 0; i < swarm->config.num_agents; i++) {
        swarm->agents[i].heading = new_theta[i];
        swarm->agents[i].speed = v0;
        swarm->agents[i].vel.x = v0 * cos(new_theta[i]);
        swarm->agents[i].vel.y = v0 * sin(new_theta[i]);

        /* Update position */
        swarm->agents[i].pos.x += swarm->agents[i].vel.x * params->time_step;
        swarm->agents[i].pos.y += swarm->agents[i].vel.y * params->time_step;
    }

    /* Apply periodic boundary conditions (standard for Vicsek) */
    swarm_apply_boundary(swarm);

    /* Update swarm statistics */
    swarm->order_parameter = swarm_compute_order_parameter(swarm);
    swarm->centroid = swarm_compute_centroid(swarm);
    swarm->step++;
    swarm->time += params->time_step;

    free(new_theta);
}

void vicsek_simulate(swarm_state_t *swarm,
                     const vicsek_params_t *params,
                     int num_steps,
                     unsigned int *rng_state,
                     double *order_history) {
    /* Run Vicsek simulation, recording order parameter at each step.
     *
     * The order parameter time series can be used to:
     *   - Detect the phase transition (steady-state phi)
     *   - Study relaxation dynamics
     *   - Compute Binder cumulant for finite-size scaling
     *
     * Usually, the first ~50% of steps are discarded as transient
     * before computing steady-state averages.
     */
    int step;

    if (swarm == NULL || params == NULL || rng_state == NULL) return;

    for (step = 0; step < num_steps; step++) {
        vicsek_update_step(swarm, params, rng_state);

        if (order_history != NULL) {
            order_history[step] = swarm->order_parameter;
        }
    }
}

void vicsek_phase_diagram(const swarm_config_t *config,
                          const double *noise_range, int num_noise,
                          const double *density_range, int num_density,
                          int steps_per_trial, int trials_per_point,
                          double *results) {
    /* Compute Vicsek phase diagram by sweeping noise and density.
     *
     * L6 Canonical Problem: Vicsek Phase Transition
     *
     * For each (noise, density) point:
     *   1. Create swarm of appropriate size N = density * L^2
     *   2. Run trials_per_point independent simulations
     *   3. Discard first half of steps as transient
     *   4. Average order parameter over second half
     *   5. Store mean in results[noise_idx * num_density + density_idx]
     *
     * Expected behavior:
     *   For small noise: phi ~ 1 (ordered flock)
     *   For large noise: phi ~ 1/sqrt(N) ~ 0 (disordered gas)
     *   Transition sharpens with increasing system size (N -> infinity)
     *
     * This is computationally intensive: O(num_noise * num_density *
     *   trials_per_point * steps_per_trial * N^2)
     */
    int ni, di, trial, step;
    double L = config->boundary_width;

    if (config == NULL || noise_range == NULL || density_range == NULL ||
        results == NULL) return;

    for (ni = 0; ni < num_noise; ni++) {
        for (di = 0; di < num_density; di++) {
            double eta = noise_range[ni];
            double rho = density_range[di];
            int N = (int)(rho * L * L);
            if (N < 2) N = 2;
            if (N > 10000) N = 10000;

            double mean_order = 0.0;

            for (trial = 0; trial < trials_per_point; trial++) {
                swarm_config_t cfg = *config;
                cfg.num_agents = N;
                swarm_state_t *swarm = swarm_init(&cfg);
                if (swarm == NULL) continue;

                vicsek_params_t vp;
                vp.speed = 1.0;
                vp.noise_amplitude = eta;
                vp.interaction_radius = 1.0;
                vp.time_step = config->time_step;

                unsigned int rng = 42 + trial * 997 + ni * 1009 + di * 1013;
                double *history = (double *)malloc(steps_per_trial * sizeof(double));
                if (history == NULL) {
                    swarm_free(swarm);
                    continue;
                }

                vicsek_simulate(swarm, &vp, steps_per_trial, &rng, history);

                /* Average over second half (steady state) */
                int half = steps_per_trial / 2;
                double trial_avg = 0.0;
                for (step = half; step < steps_per_trial; step++) {
                    trial_avg += history[step];
                }
                trial_avg /= (steps_per_trial - half);
                mean_order += trial_avg;

                free(history);
                swarm_free(swarm);
            }

            mean_order /= trials_per_point;
            results[ni * num_density + di] = mean_order;
        }
    }
}
