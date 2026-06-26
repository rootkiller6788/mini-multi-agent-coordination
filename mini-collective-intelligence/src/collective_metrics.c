/*
 * collective_metrics.c - Collective Intelligence Metrics and Measurements
 *
 * L2 Core Concepts: Quantifying collective intelligence through various
 * metrics: diversity, synergy, emergence, collective IQ.
 *
 * L1 Definitions:
 *   - Group IQ (Woolley et al., 2010): c-factor not predicted by individual IQ
 *   - Diversity index: Shannon entropy of individual estimates
 *   - Agreement: degree of consensus among agents
 *   - Adaptability: rate of collective response to environmental change
 *   - Robustness: resilience to agent failure or perturbation
 *
 * Reference:
 *   Woolley, Chabris, Pentland et al. (2010) "Evidence for a Collective
 *     Intelligence Factor in the Performance of Human Groups", Science
 *   Page (2007) "The Difference: How the Power of Diversity Creates
 *     Better Groups, Firms, Schools, and Societies"
 *   Hong, Page (2004) "Groups of diverse problem solvers", PNAS
 *
 * Courses: MIT MAS 961 (Collective Intelligence), Stanford CS278,
 *          Berkeley CS294 (Human-AI Interaction), CMU 15-494,
 *          Cambridge Part II Complex Systems, Oxford AIMS
 */

#include "collective_intelligence.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* =========================================================================
 * Group Performance Metrics
 * ========================================================================= */

/*
 * Compute group accuracy advantage: (group_error / avg_individual_error)
 * Values < 1: group outperforms average individual (wisdom of crowds)
 * Values > 1: group underperforms (groupthink, information cascade)
 */
double ci_group_accuracy_ratio(const CIWisdomOfCrowds* woc) {
    if (!woc || woc->avg_individual_error < 1e-15) return 1.0;
    return woc->crowd_error / woc->avg_individual_error;
}

/*
 * Compute group synergy:
 *   synergy = individual_best - group_result
 * Positive: group beats best individual (strong synergy)
 * Negative: best individual beats group
 */
double ci_group_synergy(const CIWisdomOfCrowds* woc) {
    if (!woc || woc->n_individuals == 0) return 0.0;
    double best_err = 1e308;
    for (int i = 0; i < woc->n_individuals; i++) {
        double err = fabs(woc->individual_estimates[i] - woc->true_value);
        if (err < best_err) best_err = err;
    }
    return best_err - woc->crowd_error;
}

/* =========================================================================
 * Agent Agreement Metrics (Consensus Quality)
 * ========================================================================= */

/*
 * Compute pairwise agreement: fraction of agent pairs within epsilon of each other
 */
double ci_pairwise_agreement(const double* states, int n, double epsilon) {
    if (!states || n < 2) return 1.0;
    int agreements = 0, total = 0;
    for (int i = 0; i < n; i++)
        for (int j = i+1; j < n; j++) {
            if (fabs(states[i] - states[j]) < epsilon) agreements++;
            total++;
        }
    return total > 0 ? (double)agreements / total : 0.0;
}

/*
 * Compute Gini coefficient of agent estimates (inequality measure)
 * Gini = 0: perfect equality; Gini = 1: one agent has everything
 */
double ci_gini_coefficient(const double* values, int n) {
    if (!values || n < 2) return 0.0;
    /* Compute mean */
    double mean = 0.0;
    for (int i = 0; i < n; i++) mean += values[i];
    mean /= n;
    if (mean < 1e-15) return 0.0;

    /* Mean absolute difference */
    double mad = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            mad += fabs(values[i] - values[j]);
    mad /= (2.0 * n * n * mean);

    return mad;
}

/* =========================================================================
 * Adaptability Metric
 *
 * How quickly does the collective respond to environmental changes?
 * Measured as: time to re-converge after perturbation.
 * ========================================================================= */

typedef struct {
    double* pre_change_states;
    double* post_change_states;
    int     n_agents;
    double  change_magnitude;
    int     steps_to_reconverge;
    double  adaptability_score;  /* 1/recovery_time, normalized */
} AdaptabilityMetric;

AdaptabilityMetric* ci_adaptability_create(int n_agents) {
    AdaptabilityMetric* am = (AdaptabilityMetric*)malloc(sizeof(AdaptabilityMetric));
    if (!am) return NULL;
    am->n_agents = n_agents;
    am->pre_change_states = (double*)calloc(n_agents, sizeof(double));
    am->post_change_states = (double*)calloc(n_agents, sizeof(double));
    if (!am->pre_change_states || !am->post_change_states) {
        free(am->pre_change_states); free(am->post_change_states); free(am);
        return NULL;
    }
    am->change_magnitude = 0.0;
    am->steps_to_reconverge = 0;
    am->adaptability_score = 0.0;
    return am;
}

double ci_adaptability_score(AdaptabilityMetric* am) {
    if (!am || am->steps_to_reconverge <= 0) return 0.0;
    /* Score = 1 / (1 + recovery_steps) * (1 - change_magnitude clamp) */
    double recovery = 1.0 / (1.0 + (double)am->steps_to_reconverge);
    double magnitude_penalty = am->change_magnitude > 1.0 ? 1.0 / am->change_magnitude : 1.0;
    am->adaptability_score = recovery * magnitude_penalty;
    return am->adaptability_score;
}

void ci_adaptability_free(AdaptabilityMetric* am) {
    if (!am) return;
    free(am->pre_change_states);
    free(am->post_change_states);
    free(am);
}

/* =========================================================================
 * Robustness Metric
 *
 * How resilient is the collective to agent failures?
 * Measure: performance degradation when fraction of agents are removed.
 * ========================================================================= */

typedef struct {
    double  full_performance;      /* system performance with all agents */
    double  degraded_performance;  /* performance after agent removal */
    double  removed_fraction;      /* fraction of agents removed */
    double  robustness_index;      /* 1 - (|degraded - full| / full) */
} RobustnessMetric;

RobustnessMetric* ci_robustness_create(void) {
    RobustnessMetric* rm = (RobustnessMetric*)malloc(sizeof(RobustnessMetric));
    if (!rm) return NULL;
    rm->full_performance = 0.0;
    rm->degraded_performance = 0.0;
    rm->removed_fraction = 0.0;
    rm->robustness_index = 0.0;
    return rm;
}

double ci_robustness_compute(RobustnessMetric* rm) {
    if (!rm) return 0.0;
    if (rm->full_performance < 1e-15) {
        rm->robustness_index = 1.0; /* no degradation from zero */
    } else {
        double degradation = fabs(rm->degraded_performance - rm->full_performance)
                           / rm->full_performance;
        rm->robustness_index = 1.0 - degradation;
        if (rm->robustness_index < 0.0) rm->robustness_index = 0.0;
    }
    return rm->robustness_index;
}

void ci_robustness_free(RobustnessMetric* rm) { free(rm); }

/* =========================================================================
 * Swarm Cohesion Metric
 *
 * Measures how tightly clustered a swarm is.
 * Cohesion = average distance from each agent to swarm centroid.
 * Lower values = higher cohesion.
 * ========================================================================= */

double ci_swarm_cohesion(const CISwarm* swarm) {
    if (!swarm || swarm->population_size == 0) return 0.0;
    /* Compute centroid */
    double* centroid = (double*)calloc(swarm->dimension, sizeof(double));
    if (!centroid) return 0.0;
    int active = 0;
    for (int i = 0; i < swarm->population_size; i++)
        if (swarm->agents[i].active) {
            for (int d = 0; d < swarm->dimension; d++)
                centroid[d] += swarm->agents[i].position[d];
            active++;
        }
    if (active == 0) { free(centroid); return 0.0; }
    for (int d = 0; d < swarm->dimension; d++) centroid[d] /= active;

    double total_dist = 0.0;
    for (int i = 0; i < swarm->population_size; i++)
        if (swarm->agents[i].active) {
            double d2 = 0.0;
            for (int d = 0; d < swarm->dimension; d++) {
                double diff = swarm->agents[i].position[d] - centroid[d];
                d2 += diff * diff;
            }
            total_dist += sqrt(d2);
        }
    free(centroid);
    return active > 0 ? total_dist / active : 0.0;
}

/* =========================================================================
 * Swarm Velocity Alignment (Order Parameter)
 *
 * Measures directional alignment of agent velocities.
 * Alignment = ||sum v_i|| / (sum ||v_i||) in [0, 1]
 * 0 = completely random, 1 = perfect alignment.
 * ========================================================================= */

double ci_swarm_alignment(const CISwarm* swarm) {
    if (!swarm || swarm->population_size == 0) return 0.0;
    double* sum_v = (double*)calloc(swarm->dimension, sizeof(double));
    if (!sum_v) return 0.0;
    double sum_mag = 0.0;
    int active = 0;

    for (int i = 0; i < swarm->population_size; i++)
        if (swarm->agents[i].active) {
            double mag2 = 0.0;
            for (int d = 0; d < swarm->dimension; d++) {
                sum_v[d] += swarm->agents[i].velocity[d];
                mag2 += swarm->agents[i].velocity[d]
                      * swarm->agents[i].velocity[d];
            }
            sum_mag += sqrt(mag2);
            active++;
        }

    double sum_norm = 0.0;
    for (int d = 0; d < swarm->dimension; d++)
        sum_norm += sum_v[d] * sum_v[d];
    sum_norm = sqrt(sum_norm);

    free(sum_v);
    if (sum_mag < 1e-15) return 0.0;
    double alignment = sum_norm / sum_mag;
    return alignment > 1.0 ? 1.0 : alignment;
}

/* =========================================================================
 * Diversity Metrics
 * ========================================================================= */

/*
 * Shannon diversity index for agent states.
 * Bins continuous values and computes H = -sum p_i * ln(p_i)
 */
double ci_shannon_diversity(const double* values, int n, int n_bins) {
    if (!values || n < 2 || n_bins < 2) return 0.0;
    double min_v = values[0], max_v = values[0];
    for (int i = 1; i < n; i++) {
        if (values[i] < min_v) min_v = values[i];
        if (values[i] > max_v) max_v = values[i];
    }
    if (max_v - min_v < 1e-10) return 0.0;

    int* counts = (int*)calloc(n_bins, sizeof(int));
    if (!counts) return 0.0;
    for (int i = 0; i < n; i++) {
        int b = (int)((values[i] - min_v) / (max_v - min_v) * n_bins);
        if (b >= n_bins) b = n_bins - 1;
        if (b < 0) b = 0;
        counts[b]++;
    }

    double H = 0.0;
    for (int b = 0; b < n_bins; b++)
        if (counts[b] > 0) {
            double p = (double)counts[b] / n;
            H -= p * log(p);
        }
    free(counts);
    return H;
}

/*
 * Simpson diversity index: D = 1 - sum p_i^2
 * D = 0: no diversity; D approaches 1: maximum diversity
 */
double ci_simpson_diversity(const double* values, int n, int n_bins) {
    if (!values || n < 2 || n_bins < 2) return 0.0;
    double min_v = values[0], max_v = values[0];
    for (int i = 1; i < n; i++) {
        if (values[i] < min_v) min_v = values[i];
        if (values[i] > max_v) max_v = values[i];
    }
    if (max_v - min_v < 1e-10) return 0.0;

    int* counts = (int*)calloc(n_bins, sizeof(int));
    if (!counts) return 0.0;
    for (int i = 0; i < n; i++) {
        int b = (int)((values[i] - min_v) / (max_v - min_v) * n_bins);
        if (b >= n_bins) b = n_bins - 1;
        if (b < 0) b = 0;
        counts[b]++;
    }

    double D = 1.0;
    for (int b = 0; b < n_bins; b++) {
        double p = (double)counts[b] / n;
        D -= p * p;
    }
    free(counts);
    return D;
}

/* =========================================================================
 * Convergence Diagnostics
 * ========================================================================= */

/*
 * Check if swarm has converged based on:
 *   1. Best fitness hasn't improved significantly
 *   2. Agent diversity has collapsed below threshold
 *   3. Average velocity is near zero
 */
int ci_swarm_has_converged(const CISwarm* swarm, double fitness_tol,
                            double diversity_tol, double velocity_tol) {
    if (!swarm) return 0;
    if (swarm->history_len < 10) return 0;

    /* Fitness stagnation */
    double recent_best = swarm->fitness_history[swarm->history_len - 1];
    double earlier_best = swarm->fitness_history[swarm->history_len - 10];
    int fitness_stagnant = (fabs(recent_best - earlier_best) < fitness_tol);

    /* Diversity collapse */
    double diversity = ci_swarm_diversity(swarm);
    int diversity_low = (diversity < diversity_tol);

    /* Velocity collapse */
    double avg_vel = 0.0;
    int active = 0;
    for (int i = 0; i < swarm->population_size; i++)
        if (swarm->agents[i].active) {
            double v2 = 0.0;
            for (int d = 0; d < swarm->dimension; d++)
                v2 += swarm->agents[i].velocity[d] * swarm->agents[i].velocity[d];
            avg_vel += sqrt(v2);
            active++;
        }
    avg_vel /= (active > 0 ? active : 1);
    int velocity_low = (avg_vel < velocity_tol);

    return (fitness_stagnant && diversity_low && velocity_low) ? 1 : 0;
}

/* =========================================================================
 * Comprehensive Swarm Health Report
 * ========================================================================= */

void ci_swarm_health_report(const CISwarm* swarm) {
    if (!swarm) return;
    printf("=== Swarm Health Report: %s ===\n",
           swarm->name ? swarm->name : "unnamed");
    printf("  Population:  %d (dim=%d, iter=%d)\n",
           swarm->population_size, swarm->dimension, swarm->iteration);
    printf("  Best fitness:  %.8e\n", ci_swarm_best_fitness(swarm));
    printf("  Avg fitness:   %.8e\n", ci_swarm_avg_fitness(swarm));
    printf("  Diversity:     %.6f\n", ci_swarm_diversity(swarm));
    printf("  Cohesion:      %.6f\n", ci_swarm_cohesion(swarm));
    printf("  Alignment:     %.4f\n", ci_swarm_alignment(swarm));

    if (swarm->history_len > 0) {
        double first = swarm->fitness_history[0];
        double last = swarm->fitness_history[swarm->history_len - 1];
        printf("  Improvement:   %.2e (%.1f%%)\n",
               first - last, first > 1e-15 ? 100.0*(first-last)/first : 0.0);
    }

    int converged = ci_swarm_has_converged(swarm, 1e-6, 1e-4, 1e-6);
    printf("  Converged:     %s\n", converged ? "YES" : "NO");
    printf("========================================\n");
}

