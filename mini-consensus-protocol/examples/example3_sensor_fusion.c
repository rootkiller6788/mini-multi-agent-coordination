/**
 * example3_sensor_fusion.c — Distributed Sensor Fusion Example
 *
 * Demonstrates consensus-based sensor fusion for environmental monitoring.
 * 15 sensors distributed over a 120m x 80m area measure temperature.
 * Through consensus, each sensor obtains the best linear unbiased
 * estimate (BLUE) of the average temperature.
 *
 * Applications: Precision agriculture (CMU), environmental monitoring
 * (Berkeley), industrial IoT (ETH Zurich), smart building control (MIT).
 *
 * SPDX-License-Identifier: MIT
 * Copyright (c) 2026 nano-everything
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "consensus_core.h"
#include "consensus_applications.h"

int main(void) {
    printf("=== Example 3: Distributed Sensor Fusion ===\n\n");

    size_t n = 15;
    double true_temperature = 23.5;  /* Ground truth */
    double area_width = 120.0;
    double area_height = 80.0;
    double comm_range = 40.0;  /* Communication range in meters */

    /* Set up sensors with random positions and noisy measurements */
    consensus_sensor_params sensors[15];
    consensus_graph *g = consensus_graph_alloc(n, 0);

    printf("Sensor network: %zu nodes, %.0fm x %.0fm area\n", n, area_width, area_height);
    printf("Communication range: %.0fm\n", comm_range);
    printf("True temperature: %.2f C\n\n", true_temperature);

    /* Place sensors and take measurements */
    printf("%4s %8s %8s %10s %10s\n", "ID", "X(m)", "Y(m)", "Meas(C)", "Noise");
    printf("-------------------------------------------------\n");

    srand(42);  /* Fixed seed for reproducibility */
    for (size_t i = 0; i < n; i++) {
        sensors[i].id = i;
        sensors[i].position[0] = ((double)rand() / RAND_MAX) * area_width;
        sensors[i].position[1] = ((double)rand() / RAND_MAX) * area_height;
        sensors[i].noise_variance = 0.5 + ((double)rand() / RAND_MAX) * 2.0;
        sensors[i].sample_rate = 10.0;
        sensors[i].comm_range = comm_range;
        sensors[i].battery = 0.8 + ((double)rand() / RAND_MAX) * 0.2;

        /* Noisy measurement */
        double noise = sensors[i].noise_variance *
            ((double)rand() / RAND_MAX - 0.5) * 2.0;
        sensors[i].measurement = true_temperature + noise;
        sensors[i].estimate = sensors[i].measurement;

        printf("%4zu %8.1f %8.1f %10.2f %10.2f\n",
               i, sensors[i].position[0], sensors[i].position[1],
               sensors[i].measurement, sensors[i].noise_variance);
    }

    /* Build geometric graph based on communication range */
    for (size_t i = 0; i < n; i++) {
        for (size_t j = i + 1; j < n; j++) {
            double dx = sensors[i].position[0] - sensors[j].position[0];
            double dy = sensors[i].position[1] - sensors[j].position[1];
            double dist = sqrt(dx * dx + dy * dy);
            if (dist <= comm_range) {
                consensus_graph_add_edge(g, i, j, 1.0);
            }
        }
    }
    consensus_graph_update_laplacian(g);

    int connected = consensus_graph_is_connected(g);
    printf("\nGraph connected: %s\n", connected ? "YES" : "NO (fusion may be incomplete)");

    /* Raw measurement statistics */
    double raw_avg = 0.0, raw_max_err = 0.0;
    for (size_t i = 0; i < n; i++) {
        raw_avg += sensors[i].measurement;
        double err = fabs(sensors[i].measurement - true_temperature);
        if (err > raw_max_err) raw_max_err = err;
    }
    raw_avg /= n;
    printf("Raw average: %.4f C (error: %.4f C)\n", raw_avg, fabs(raw_avg - true_temperature));
    printf("Max raw error: %.4f C\n\n", raw_max_err);

    /* Run consensus fusion */
    printf("Running consensus fusion (200 iterations)...\n");
    consensus_sensor_fusion(sensors, n, g, 200);

    /* Fusion results */
    printf("\nFinal estimates:\n");
    printf("%4s %12s %10s\n", "ID", "Estimate(C)", "Error(C)");
    printf("--------------------------------\n");

    double fused_max_err = 0.0, fused_avg = 0.0;
    for (size_t i = 0; i < n; i++) {
        double err = fabs(sensors[i].estimate - true_temperature);
        printf("%4zu %12.4f %10.4f\n", i, sensors[i].estimate, err);
        fused_avg += sensors[i].estimate;
        if (err > fused_max_err) fused_max_err = err;
    }
    fused_avg /= n;

    printf("\nFused average: %.4f C (error: %.4f C)\n",
           fused_avg, fabs(fused_avg - true_temperature));
    printf("Max fused error: %.4f C\n", fused_max_err);
    printf("Improvement: %.1f%% reduction in max error\n",
           100.0 * (1.0 - fused_max_err / raw_max_err));
    printf("Consensus standard deviation among sensors: ");
    double consensus_std = 0.0;
    for (size_t i = 0; i < n; i++)
        consensus_std += (sensors[i].estimate - fused_avg) *
                         (sensors[i].estimate - fused_avg);
    consensus_std = sqrt(consensus_std / n);
    printf("%.6f C\n", consensus_std);

    consensus_graph_free(g);
    free(g);
    return 0;
}