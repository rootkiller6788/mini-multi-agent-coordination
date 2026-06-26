/**
 * mini-flocking-swarming: Voronoi Coverage Control (L5 Algorithms, L7 Applications)
 *
 * Coverage control using Voronoi partitions (Lloyd algorithm).
 * Agents deploy to optimally cover a region by minimizing the
 * expected distance from any point to the nearest agent.
 *
 * Knowledge Points:
 *   L3: Voronoi tessellation, centroidal Voronoi
 *   L5: Lloyd algorithm for coverage optimization
 *   L7: Sensor network deployment, surveillance coverage
 *
 * Coverage cost function (locational optimization):
 *   H(x) = sum_i int_{V_i} f(||q - x_i||) * phi(q) dq
 *
 * where V_i is the Voronoi cell of agent i, f is a performance
 * function, and phi(q) is a spatial density weighting.
 *
 * Lloyd algorithm:
 *   1. Compute Voronoi partition for current agent positions
 *   2. Move each agent to the centroid of its Voronoi cell
 *   3. Repeat until convergence
 *
 * Theorem (Cortes et al. 2004):
 *   Under Lloyd descent, the coverage cost H(x) decreases
 *   monotonically to a local minimum (centroidal Voronoi configuration).
 *
 * References:
 *   Cortes, Martinez, Karatas, Bullo (2004) IEEE TRA 20:243-255
 *   Lloyd (1982) IEEE Trans. Info. Theory 28:129-137
 *   Du, Faber, Gunzburger (1999) SIAM Review 41:637-676
 */

#include "agent.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct {
    double cx, cy;
    double area;
    double sx, sy;
} voronoi_cell_t;

static int coverage_find_owner(double px, double py,
                               const agent_state_t *agents, int N) {
    int i, owner = 0;
    double min_dist_sq = 1e100;
    for (i = 0; i < N; i++) {
        double dx = px - agents[i].pos.x;
        double dy = py - agents[i].pos.y;
        double d_sq = dx * dx + dy * dy;
        if (d_sq < min_dist_sq) {
            min_dist_sq = d_sq;
            owner = i;
        }
    }
    return owner;
}

void coverage_voronoi_partition(const swarm_state_t *swarm,
                                voronoi_cell_t *cells) {
    int N, nx = 100, ny = 100, i, ix, iy;
    double min_x, max_x, min_y, max_y, dx, dy;

    if (swarm == NULL || cells == NULL) return;
    N = swarm->config.num_agents;
    if (N <= 0) return;

    memset(cells, 0, N * sizeof(voronoi_cell_t));

    min_x = 0.0; max_x = swarm->config.boundary_width;
    min_y = 0.0; max_y = swarm->config.boundary_height;
    dx = (max_x - min_x) / nx;
    dy = (max_y - min_y) / ny;

    for (ix = 0; ix < nx; ix++) {
        for (iy = 0; iy < ny; iy++) {
            double px = min_x + (ix + 0.5) * dx;
            double py = min_y + (iy + 0.5) * dy;
            int owner = coverage_find_owner(px, py, swarm->agents, N);
            cells[owner].area += 1.0;
            cells[owner].sx += px;
            cells[owner].sy += py;
        }
    }

    for (i = 0; i < N; i++) {
        if (cells[i].area > 0.5) {
            cells[i].cx = cells[i].sx / cells[i].area;
            cells[i].cy = cells[i].sy / cells[i].area;
        } else {
            cells[i].cx = swarm->agents[i].pos.x;
            cells[i].cy = swarm->agents[i].pos.y;
        }
    }
}

void coverage_lloyd_step(swarm_state_t *swarm, double gain) {
    int N, i;
    if (swarm == NULL) return;
    N = swarm->config.num_agents;
    if (N <= 0) return;

    voronoi_cell_t *cells = (voronoi_cell_t *)calloc(N, sizeof(voronoi_cell_t));
    if (cells == NULL) return;

    coverage_voronoi_partition(swarm, cells);

    for (i = 0; i < N; i++) {
        double dx = cells[i].cx - swarm->agents[i].pos.x;
        double dy = cells[i].cy - swarm->agents[i].pos.y;
        swarm->agents[i].vel.x = dx * gain;
        swarm->agents[i].vel.y = dy * gain;
        swarm->agents[i].pos.x += swarm->agents[i].vel.x * swarm->config.time_step;
        swarm->agents[i].pos.y += swarm->agents[i].vel.y * swarm->config.time_step;
    }

    free(cells);
    swarm->step++;
    swarm->time += swarm->config.time_step;
}

double coverage_cost_function(const swarm_state_t *swarm) {
    int N, i, nx = 100, ny = 100, ix, iy;
    double total = 0.0;
    double min_x = 0.0, max_x, min_y = 0.0, max_y, dx, dy;

    if (swarm == NULL) return 0.0;
    N = swarm->config.num_agents;
    if (N <= 0) return 0.0;

    max_x = swarm->config.boundary_width;
    max_y = swarm->config.boundary_height;
    dx = (max_x - min_x) / nx;
    dy = (max_y - min_y) / ny;

    for (ix = 0; ix < nx; ix++) {
        for (iy = 0; iy < ny; iy++) {
            double px = min_x + (ix + 0.5) * dx;
            double py = min_y + (iy + 0.5) * dy;
            double min_d_sq = 1e100;
            for (i = 0; i < N; i++) {
                double ddx = px - swarm->agents[i].pos.x;
                double ddy = py - swarm->agents[i].pos.y;
                double d_sq = ddx * ddx + ddy * ddy;
                if (d_sq < min_d_sq) min_d_sq = d_sq;
            }
            total += min_d_sq;
        }
    }
    return total / (nx * ny);
}

void coverage_simulate(swarm_state_t *swarm, double gain, int num_steps,
                       double *cost_history) {
    int step;
    if (swarm == NULL) return;
    for (step = 0; step < num_steps; step++) {
        coverage_lloyd_step(swarm, gain);
        if (cost_history != NULL)
            cost_history[step] = coverage_cost_function(swarm);
    }
}

double coverage_pairwise_cost(const vec2d_t *positions, int N,
                              const double *weights) {
    double total = 0.0;
    int i, j;
    (void)weights; /* Reserved for weighted coverage */
    if (positions == NULL) return 0.0;
    for (i = 0; i < N; i++) {
        for (j = i + 1; j < N; j++) {
            double d_sq = vec2d_distance_sq(positions[i], positions[j]);
            total += 1.0 / (d_sq + 1e-12);
        }
    }
    return total;
}

void coverage_optimal_deployment(int num_agents, double width, double height,
                                 vec2d_t *positions) {
    int i;
    if (positions == NULL || num_agents <= 0) return;
    int cols = (int)ceil(sqrt(num_agents * width / height));
    if (cols < 1) cols = 1;
    int rows = (num_agents + cols - 1) / cols;
    double cell_w = width / cols;
    double cell_h = height / rows;
    for (i = 0; i < num_agents; i++) {
        int col = i % cols;
        int row = i / cols;
        positions[i].x = (col + 0.5) * cell_w;
        positions[i].y = (row + 0.5) * cell_h;
    }
}
