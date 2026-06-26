#ifndef FLOCKING_H
#define FLOCKING_H

/**
 * mini-flocking-swarming: Flocking Algorithms (L2 Core Concepts, L5 Algorithms)
 *
 * Implements the three canonical flocking models:
 *   1. Reynolds Boids (1987) - separation, alignment, cohesion
 *   2. Vicsek Model (1995) - self-propelled particles, phase transition
 *   3. Cucker-Smale (2007) - emergent alignment with communication weights
 *
 * References:
 *   Reynolds, C.W. (1987) "Flocks, herds, and schools" SIGGRAPH 21:25-34
 *   Vicsek et al. (1995) "Novel type of phase transition..." PRL 75:1226-1229
 *   Cucker & Smale (2007) "Emergent behavior in flocks" IEEE TAC 52:852-862
 *
 * Course Mapping:
 *   Princeton COS 522 - Computational aspects of flocking
 *   ETH 263-4650 - Swarm intelligence and distributed algorithms
 *   Cambridge Part III - Collective behavior in autonomous systems
 */

#include "agent.h"

/* ===== Reynolds Flocking Parameters ===== */

/**
 * struct reynolds_params - Parameters for Reynolds boids model
 * @separation_weight: Weight of separation force (collision avoidance)
 * @alignment_weight: Weight of alignment force (velocity matching)
 * @cohesion_weight: Weight of cohesion force (flock centering)
 * @separation_range: Distance threshold for separation
 * @alignment_range: Distance threshold for alignment
 * @cohesion_range: Distance threshold for cohesion
 * @max_force: Maximum steering force magnitude
 *
 * Reynolds (1987) Three Rules:
 *   1. Separation: steer to avoid crowding local flockmates
 *   2. Alignment: steer towards the average heading of local flockmates
 *   3. Cohesion: steer to move toward the average position of local flockmates
 */
typedef struct {
    double separation_weight;
    double alignment_weight;
    double cohesion_weight;
    double separation_range;
    double alignment_range;
    double cohesion_range;
    double max_force;
} reynolds_params_t;

/* ===== Vicsek Model Parameters ===== */

/**
 * struct vicsek_params - Parameters for Vicsek model
 * @speed: Constant absolute velocity |v_i| = v0 for all agents
 * @noise_amplitude: Amplitude eta of angular noise in [-eta*pi, eta*pi]
 * @interaction_radius: Radius R within which agents interact
 * @time_step: Discrete time step
 *
 * Vicsek update rule (1995):
 *   theta_i(t+1) = <theta_j(t)>_{j in N_i(t)} + Delta_theta
 *   x_i(t+1) = x_i(t) + v0 * (cos(theta_i), sin(theta_i)) * dt
 *
 * where <theta_j> is the average direction of neighbors within radius R,
 * and Delta_theta is uniform noise in [-eta*pi, eta*pi].
 */
typedef struct {
    double speed;
    double noise_amplitude;
    double interaction_radius;
    double time_step;
} vicsek_params_t;

/* ===== Cucker-Smale Parameters ===== */

/**
 * struct cucker_smale_params - Parameters for Cucker-Smale model
 * @beta: Exponent in communication weight psi(r) = K/(sigma^2 + r^2)^beta
 * @K: Coupling strength
 * @sigma: Regularization parameter (prevents singularity at r=0)
 * @time_step: Time step for Euler integration
 *
 * Cucker-Smale dynamics (2007):
 *   dv_i/dt = (K/N) * sum_j psi(||x_j - x_i||) * (v_j - v_i)
 *
 * Communication weight:
 *   psi(r) = K / (sigma^2 + r^2)^beta
 *
 * Theorem (Cucker-Smale 2007): If beta < 1/2, unconditional flocking occurs
 *   (all agents converge to common velocity for any initial conditions).
 *   If beta >= 1/2, flocking occurs only under certain initial conditions.
 */
typedef struct {
    double beta;
    double K;
    double sigma;
    double time_step;
} cucker_smale_params_t;

/* ===== Reynolds Flocking Functions (L5 Algorithms) ===== */

/**
 * reynolds_separation - Compute separation steering force
 * @agent: The agent being steered
 * @neighborhood: Detected neighbors
 * @params: Reynolds parameters
 * @returns: Separation steering vector
 *
 * F_sep = sum_j (x_i - x_j) / ||x_i - x_j||^2  for ||x_i - x_j|| < r_sep
 * Only considers neighbors within separation_range.
 */
vec2d_t reynolds_separation(const agent_state_t *agent,
                            const agent_neighborhood_t *neighborhood,
                            const reynolds_params_t *params);

/**
 * reynolds_alignment - Compute alignment steering force
 * @agent: The agent being steered
 * @neighborhood: Detected neighbors
 * @params: Reynolds parameters
 * @returns: Alignment steering vector
 *
 * F_align = (avg neighbor velocity) - v_i
 * Only considers neighbors within alignment_range.
 */
vec2d_t reynolds_alignment(const agent_state_t *agent,
                           const agent_neighborhood_t *neighborhood,
                           const reynolds_params_t *params);

/**
 * reynolds_cohesion - Compute cohesion steering force
 * @agent: The agent being steered
 * @neighborhood: Detected neighbors
 * @params: Reynolds parameters
 * @returns: Cohesion steering vector
 *
 * F_coh = (avg neighbor position) - x_i
 * Only considers neighbors within cohesion_range.
 */
vec2d_t reynolds_cohesion(const agent_state_t *agent,
                          const agent_neighborhood_t *neighborhood,
                          const reynolds_params_t *params);

/**
 * reynolds_flocking_step - Single Reynolds flocking update step
 * @swarm: Full swarm state (all agents updated in place)
 * @params: Reynolds parameters
 *
 * For each agent i:
 *   1. Detect neighbors (separation/alignment/cohesion ranges)
 *   2. Compute combined steering force F = w_sep*F_sep + w_align*F_align + w_coh*F_coh
 *   3. Clamp to max_force
 *   4. Update velocity and position (double integrator)
 *
 * Complexity: O(N^2) per step for N agents (all-pairs neighbor detection)
 */
void reynolds_flocking_step(swarm_state_t *swarm, const reynolds_params_t *params);

/**
 * reynolds_flocking_simulate - Run full Reynolds flocking simulation
 * @swarm: Swarm state (modified in place)
 * @params: Reynolds parameters
 * @num_steps: Number of simulation steps
 * @callback: Optional callback called after each step (NULL to skip)
 * @callback_data: User data passed to callback
 *
 * Returns order parameter history if provided, tracks convergence.
 */
void reynolds_flocking_simulate(swarm_state_t *swarm,
                                const reynolds_params_t *params,
                                int num_steps,
                                void (*callback)(const swarm_state_t*, int step, void*),
                                void *callback_data);

/* ===== Vicsek Model Functions (L5 Algorithms) ===== */

/**
 * vicsek_update_step - Single Vicsek model update
 * @swarm: Swarm state
 * @params: Vicsek parameters
 * @rng_state: Random number generator state (pointer to seed/state)
 *
 * For each agent i:
 *   1. Find neighbors within interaction_radius
 *   2. Compute average neighbor direction <theta>
 *   3. Add uniform noise in [-eta*pi, eta*pi]
 *   4. Update position: x_i += v0 * (cos(theta), sin(theta)) * dt
 *
 * Reference: Vicsek et al. (1995) PRL 75:1226
 */
void vicsek_update_step(swarm_state_t *swarm,
                        const vicsek_params_t *params,
                        unsigned int *rng_state);

/**
 * vicsek_simulate - Run Vicsek model simulation
 * @swarm: Swarm state
 * @params: Vicsek parameters
 * @num_steps: Number of steps
 * @rng_state: RNG state
 * @order_history: Output array (size num_steps) for order parameter history
 *
 * Returns order parameter at each step for phase transition analysis.
 */
void vicsek_simulate(swarm_state_t *swarm,
                     const vicsek_params_t *params,
                     int num_steps,
                     unsigned int *rng_state,
                     double *order_history);

/**
 * vicsek_phase_diagram - Compute phase diagram by sweeping noise and density
 * @config: Base swarm configuration
 * @noise_range: Array of noise values to test
 * @num_noise: Number of noise values
 * @density_range: Array of density values to test
 * @num_density: Number of density values
 * @steps_per_trial: Simulation steps per trial
 * @trials_per_point: Number of independent trials
 * @results: Output matrix [num_noise x num_density] of mean order parameter
 *
 * L6 Canonical Problem: Vicsek Phase Transition
 * Identifies the order-disorder transition as function of noise and density.
 */
void vicsek_phase_diagram(const swarm_config_t *config,
                          const double *noise_range, int num_noise,
                          const double *density_range, int num_density,
                          int steps_per_trial, int trials_per_point,
                          double *results);

/* ===== Cucker-Smale Functions (L5 Algorithms) ===== */

/**
 * cucker_smale_communication_weight - Compute psi(r)
 * @distance_sq: Squared inter-agent distance
 * @params: Cucker-Smale parameters
 * @returns: Communication weight psi = K/(sigma^2 + r^2)^beta
 *
 * The exponent beta determines convergence properties:
 *   beta < 1/2: Unconditional flocking
 *   beta >= 1/2: Conditional flocking
 */
double cucker_smale_communication_weight(double distance_sq,
                                         const cucker_smale_params_t *params);

/**
 * cucker_smale_update_step - Single Cucker-Smale update
 * @swarm: Swarm state (modified in place)
 * @params: Cucker-Smale parameters
 *
 * For each agent i:
 *   dv_i/dt = (1/N) * sum_j psi(||x_j - x_i||) * (v_j - v_i)
 *   dx_i/dt = v_i
 *
 * Integrates using forward Euler with time_step.
 */
void cucker_smale_update_step(swarm_state_t *swarm,
                              const cucker_smale_params_t *params);

/**
 * cucker_smale_simulate - Run Cucker-Smale simulation
 * @swarm: Swarm state
 * @params: Parameters
 * @num_steps: Number of steps
 * @velocity_dispersion: Output array of velocity dispersion at each step
 *
 * Velocity dispersion D(t) = max_{i,j} ||v_i - v_j|| measures convergence.
 */
void cucker_smale_simulate(swarm_state_t *swarm,
                           const cucker_smale_params_t *params,
                           int num_steps,
                           double *velocity_dispersion);

#endif /* FLOCKING_H */
