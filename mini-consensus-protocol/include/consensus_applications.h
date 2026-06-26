/**
 * consensus_applications.h — Consensus Applications in Multi-Agent Systems
 *
 * Real-world applications of consensus protocols spanning:
 *   - UAV formation flight and swarm robotics
 *   - Smart grid distributed control
 *   - Sensor network data fusion
 *   - Distributed optimization
 *   - Vehicle platooning (connected autonomous vehicles)
 *
 * Each application demonstrates how the abstract consensus framework
 * maps to concrete engineering problems with physical constraints.
 *
 * Key references:
 *   [1] Ren W., Beard R.W., Atkins E.M. (2007) "Information Consensus
 *       in Multivehicle Cooperative Control" IEEE Control Systems 27(2).
 *   [2] Murray R.M. (2007) "Recent Research in Cooperative Control of
 *       Multivehicle Systems" J. Dyn. Sys. Meas. Control 129(5).
 *   [3] Dorfler F., Simpson-Porco J.W., Bullo F. (2016) "Breaking the
 *       Hierarchy: Distributed Control & Economic Optimality in
 *       Microgrids" IEEE TCNS 3(3).
 *   [4] Li S.E. et al. (2017) "Dynamical Modeling and Distributed
 *       Control of Connected and Automated Vehicles" IEEE TIV 2(1).
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#ifndef CONSENSUS_APPLICATIONS_H
#define CONSENSUS_APPLICATIONS_H

#include "consensus_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L7 — Application-specific data structures
 * ========================================================================= */

/**
 * consensus_uav_params — UAV agent parameters for formation flight.
 *
 * Each UAV is modeled as a point mass with autopilot:
 *   dx/dt = v * cos(theta)
 *   dy/dt = v * sin(theta)
 *   dtheta/dt = omega
 *
 * Consensus is used to coordinate: altitude, speed, heading, formation shape.
 */
typedef struct {
    double  position[3];     /**< [x, y, z] in world frame (m) */
    double  velocity[3];     /**< [vx, vy, vz] (m/s) */
    double  heading;         /**< Yaw angle (rad) */
    double  speed;           /**< Airspeed (m/s) */
    double  max_speed;       /**< Maximum airspeed constraint (m/s) */
    double  min_speed;       /**< Minimum/stall speed (m/s) */
    double  max_turn_rate;   /**< Maximum turn rate (rad/s) */
    double  altitude;        /**< Current altitude (m) */
    double  battery;         /**< Remaining battery (0-1) */
    size_t  id;              /**< UAV identifier */
} consensus_uav_params;

/**
 * consensus_smartgrid_params — Smart grid node parameters.
 *
 * Each node represents a bus in the power distribution network.
 * Consensus coordinates: voltage regulation, frequency control,
 * power sharing among distributed generators.
 *
 * Droop control via consensus:
 *   f_i = f_nom - m_i * (P_i - P_i^*)
 *   V_i = V_nom - n_i * (Q_i - Q_i^*)
 *
 * where P_i^*, Q_i^* are setpoints determined by consensus.
 */
typedef struct {
    double  frequency;       /**< Local frequency (Hz) */
    double  voltage;         /**< Local voltage magnitude (p.u.) */
    double  active_power;    /**< Generated active power (W) */
    double  reactive_power;  /**< Generated reactive power (VAR) */
    double  freq_nominal;    /**< Nominal frequency (50 or 60 Hz) */
    double  volt_nominal;    /**< Nominal voltage (p.u.) */
    double  m_droop;         /**< Frequency droop coefficient */
    double  n_droop;         /**< Voltage droop coefficient */
    double  cost_coeff;      /**< Generation cost coefficient */
    double  load;            /**< Local load (W) */
} consensus_smartgrid_params;

/**
 * consensus_vehicular_params — Connected autonomous vehicle parameters.
 *
 * Vehicle platooning: N vehicles maintain a desired inter-vehicle
 * distance while following a lead vehicle. Consensus coordinates:
 * speed harmonization and gap maintenance.
 *
 * CACC (Cooperative Adaptive Cruise Control):
 *   dx_i/dt = v_i
 *   dv_i/dt = k_p * (v_{i-1} - v_i) + k_d * (d_{i,i-1} - d_desired)
 *
 * Consensus generalizes this to arbitrary communication topologies.
 */
typedef struct {
    double  position;        /**< Longitudinal position (m) */
    double  velocity;        /**< Longitudinal speed (m/s) */
    double  acceleration;    /**< Acceleration (m/s^2) */
    double  desired_gap;     /**< Desired inter-vehicle gap (m) */
    double  headway_time;    /**< Time headway (s) */
    double  max_accel;       /**< Maximum acceleration (m/s^2) */
    double  max_decel;       /**< Maximum deceleration (m/s^2) */
    double  vehicle_length;  /**< Vehicle length (m) */
    double  reaction_delay;  /**< Communication/actuation delay (s) */
} consensus_vehicular_params;

/**
 * consensus_sensor_params — Wireless sensor network node parameters.
 *
 * Sensors collaboratively estimate an environmental field f(x,y,t)
 * through consensus-based data fusion.
 *
 * Each sensor measures: z_i = f(p_i) + noise_i
 * Consensus fuses local estimates: x_i -> (1/N) sum z_i
 */
typedef struct {
    double  position[2];     /**< Sensor location [x, y] */
    double  measurement;     /**< Current measurement */
    double  estimate;        /**< Fused estimate via consensus */
    double  noise_variance;  /**< Measurement noise variance */
    double  battery;         /**< Remaining energy (0-1) */
    double  comm_range;      /**< Communication range (m) */
    double  sample_rate;     /**< Sampling rate (Hz) */
    size_t  id;              /**< Sensor identifier */
} consensus_sensor_params;

/* =========================================================================
 * L7 Applications — UAV formation flight
 * ========================================================================= */

/**
 * consensus_uav_formation — Coordinate UAV formation via consensus.
 *
 * Implements the consensus-based formation control from Ren (2007):
 * Each UAV adjusts its velocity based on neighbors' positions:
 *   v_i = -sum_{j in N_i} a_{ij} [(r_i - r_j) - (delta_i - delta_j)]
 *
 * where delta_i is the desired offset from formation centroid.
 *
 * Used in: quadrotor swarms (ETH Zurich), fixed-wing formations (MIT),
 *   satellite constellations (Stanford/NASA).
 *
 * Complexity: O(N^2 * ndim) per iteration.
 *
 * @param uavs        UAV parameter array
 * @param formation   Desired offsets [n * ndim]
 * @param ndim        Spatial dimension (2 or 3)
 * @param n           Number of UAVs
 * @param g           Communication graph
 * @param dt          Time step
 * @return 0 on success
 */
int consensus_uav_formation(consensus_uav_params *uavs,
                              const double *formation,
                              size_t ndim, size_t n,
                              const consensus_graph *g, double dt);

/* =========================================================================
 * L7 Applications — Smart grid
 * ========================================================================= */

/**
 * consensus_economic_dispatch — Distributed economic dispatch via consensus.
 *
 * Solves the economic dispatch problem: minimize sum C_i(P_i)
 * subject to sum P_i = P_load and P_i_min <= P_i <= P_i_max.
 *
 * Consensus-based approach (Yang et al., 2008):
 * Incremental cost lambda_i converges via consensus to the
 * optimal Lagrange multiplier lambda*.
 *
 * Reference: Yang S., Tan S., Xu J.X. (2008) "Consensus Based
 *   Approach for Economic Dispatch Problem in a Smart Grid"
 *   IEEE Trans. Power Systems 28(4).
 *
 * @param power_setpoints  Agent power outputs (input/output)
 * @param cost_coeffs      Quadratic cost coefficients [a_i, b_i, c_i]
 * @param p_min            Minimum power per agent
 * @param p_max            Maximum power per agent
 * @param p_load           Total power demand
 * @param n                Number of generators
 * @param g                Communication graph
 * @param max_iters        Maximum consensus iterations
 * @return 0 on success
 */
int consensus_economic_dispatch(double *power_setpoints,
                                 const double *cost_coeffs,
                                 const double *p_min,
                                 const double *p_max,
                                 double p_load, size_t n,
                                 const consensus_graph *g,
                                 size_t max_iters);

/* =========================================================================
 * L7 Applications — Vehicle platooning
 * ========================================================================= */

/**
 * consensus_vehicle_platoon — Vehicle platooning via consensus.
 *
 * Maintains inter-vehicle distance while following leader's speed.
 * Consensus on: speed, gap error, acceleration.
 *
 * Reference: di Bernardo M., Salvi A., Santini S. (2015)
 *   "Distributed Consensus Strategy for Platooning of Vehicles
 *   in the Presence of Time-Varying Heterogeneous Communication
 *   Delays" IEEE TITS 16(1).
 *
 * @param vehicles    Vehicle parameter array
 * @param leader_speed Reference speed from lead vehicle
 * @param n           Number of following vehicles
 * @param g           Communication graph
 * @param dt          Time step
 * @return 0 on success
 */
int consensus_vehicle_platoon(consensus_vehicular_params *vehicles,
                               double leader_speed, size_t n,
                               const consensus_graph *g, double dt);

/* =========================================================================
 * L7 Applications — Sensor fusion
 * ========================================================================= */

/**
 * consensus_sensor_fusion — Distributed sensor fusion via consensus.
 *
 * Each sensor measures z_i = f(pos_i) + noise. Consensus averages
 * measurements to estimate f. After convergence, each sensor has
 * the best linear unbiased estimate (BLUE) of the field value.
 *
 * Reference: Xiao L., Boyd S., Lall S. (2005) "A Scheme for Robust
 *   Distributed Sensor Fusion Based on Average Consensus"
 *   IPSN 2005.
 *
 * @param sensors   Sensor array
 * @param n         Number of sensors
 * @param g         Communication graph
 * @param max_iters Consensus iterations
 * @return 0 on success
 */
int consensus_sensor_fusion(consensus_sensor_params *sensors,
                              size_t n, const consensus_graph *g,
                              size_t max_iters);

/* =========================================================================
 * L8 Advanced — Resilient and secure consensus
 * ========================================================================= */

/**
 * consensus_resilient_msr — Mean-Subsequence-Reduced (MSR) resilient consensus.
 *
 * Protects against Byzantine (malicious) agents. Each normal agent:
 * 1. Collects neighbors' states
 * 2. Removes the F largest and F smallest values (F = max malicious count)
 * 3. Updates using average of remaining values
 *
 * Condition: (2F+1)-robust graph required for convergence.
 *
 * Reference: LeBlanc H.J. et al. (2013) "Resilient Asymptotic
 *   Consensus in Robust Networks" IEEE JSAC 31(4).
 *
 * @param x        Agent states (input/output)
 * @param is_faulty Markers for faulty agents (1=faulty, 0=normal)
 * @param n        Number of agents
 * @param g        Graph
 * @param F        Upper bound on faulty agents per neighborhood
 * @param epsilon  Step size
 * @return 0 on success
 */
int consensus_resilient_msr(double *x, const int *is_faulty,
                             size_t n, const consensus_graph *g,
                             size_t F, double epsilon);

/**
 * consensus_privacy_preserving — Privacy-preserving consensus.
 *
 * Agents add correlated noise that cancels out in the aggregate:
 *   x_i[k+1] = x_i[k] + epsilon * sum_j w_{ij} (x_j - x_i) + theta_{ij}
 *
 * where theta_{ij} are pairwise random offsets: theta_{ij} = -theta_{ji}.
 * The noise sum over all edges is zero, preserving the average while
 * hiding individual values.
 *
 * Reference: Mo Y., Murray R.M. (2017) "Privacy Preserving Average
 *   Consensus" IEEE TAC 62(2).
 *
 * @param x      Agent states (input/output)
 * @param n      Number of agents
 * @param g      Graph
 * @param eps    Step size
 * @param noise_std Standard deviation of privacy noise
 * @param seed   RNG seed
 * @return 0 on success
 */
int consensus_privacy_preserving(double *x, size_t n,
                                  const consensus_graph *g,
                                  double eps, double noise_std,
                                  unsigned int *seed);

#ifdef __cplusplus
}
#endif

#endif /* CONSENSUS_APPLICATIONS_H */