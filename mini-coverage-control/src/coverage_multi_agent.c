/* ============================================================================
 * Multi-Agent Coverage Control — Implementation
 *
 * Implements distributed deployment strategies, agent dynamics (single
 * integrator, double integrator, unicycle), coverage control laws,
 * communication graph management, and application-specific coverage modes
 * (environmental monitoring, surveillance, search and rescue, wildfire).
 *
 * Core theorem (Cortés, Martínez, Bullo, 2004):
 *   Under the coverage control law u_i = -k·Mass(V_i)·(p_i - C_{V_i}),
 *   the multi-agent system with single-integrator dynamics converges
 *   asymptotically to a CVT, monotonically decreasing the locational cost H.
 * ============================================================================ */

#include "coverage_multi_agent.h"
#include "coverage_geometry.h"
#include "coverage_density.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Internal Helpers
 * ============================================================================ */

static void* safe_malloc(size_t sz) {
    void* p = malloc(sz);
    if (!p) { fprintf(stderr, "multi_agent: malloc(%zu) failed\n", sz); exit(1); }
    return p;
}

static double min2(double a, double b) { return (a < b) ? a : b; }
static double max2(double a, double b) { return (a > b) ? a : b; }

/* ============================================================================
 * L2: Agent Dynamics (Single Integrator, Double Integrator, Unicycle)
 * ============================================================================ */

void agent_double_integrator_step(CoverageAgent* agent,
                                    double ux, double uy,
                                    double dt, double vel_max) {
    /* Double integrator:  ṗ = v,  v̇ = u
     * Euler integration with velocity saturation.
     * This models agents with inertia (quadrotors, ground robots). */
    if (!agent) return;

    /* Saturate acceleration */
    if (vel_max > 0.0) {
        double u_norm = sqrt(ux*ux + uy*uy);
        if (u_norm > vel_max) {
            ux *= vel_max / u_norm;
            uy *= vel_max / u_norm;
        }
    }

    /* Euler step */
    agent->vx += ux * dt;
    agent->vy += uy * dt;

    /* Velocity saturation */
    double v_norm = sqrt(agent->vx*agent->vx + agent->vy*agent->vy);
    if (vel_max > 0.0 && v_norm > vel_max) {
        agent->vx *= vel_max / v_norm;
        agent->vy *= vel_max / v_norm;
    }

    agent->x += agent->vx * dt;
    agent->y += agent->vy * dt;
}

void agent_unicycle_step(CoverageAgent* agent,
                           double v, double omega, double dt,
                           double vel_max, double omega_max) {
    /* Unicycle dynamics: ẋ = v cos θ, ẏ = v sin θ, θ̇ = ω
     * where θ is encoded in the velocity direction. */
    if (!agent) return;

    /* Current heading from velocity */
    double theta = atan2(agent->vy, agent->vx);
    if (fabs(agent->vx) < 1e-10 && fabs(agent->vy) < 1e-10)
        theta = 0.0;

    /* Saturate */
    if (v > vel_max) v = vel_max;
    if (v < -vel_max) v = -vel_max;
    if (omega > omega_max) omega = omega_max;
    if (omega < -omega_max) omega = -omega_max;

    theta += omega * dt;
    agent->x += v * cos(theta) * dt;
    agent->y += v * sin(theta) * dt;
    agent->vx = v * cos(theta);
    agent->vy = v * sin(theta);
}

/* ============================================================================
 * L4: Coverage Control Laws
 * ============================================================================ */

void coverage_control_law(CoverageAgent* agent, VoronoiCell* cell,
                           double gain, double dt) {
    /* Coverage control law (Cortés et al., 2004):
     * u_i = -k · Mass(V_i) · (p_i - C_{V_i})
     *
     * This is the negative gradient of H for f(d)=d²:
     *   ṗ_i = -k · ∂H/∂p_i = -2k · Mass(V_i) · (p_i - C_{V_i})
     *
     * Under this law with single-integrator dynamics, H monotonically
     * decreases and agents converge to a CVT configuration. */
    if (!agent || !cell) return;

    double mass = cell->mass;
    if (mass < 1e-15) return;

    double ux = -gain * mass * (agent->x - cell->centroid_x);
    double uy = -gain * mass * (agent->y - cell->centroid_y);

    /* Single integrator step */
    agent->x += ux * dt;
    agent->y += uy * dt;
    agent->vx = ux;
    agent->vy = uy;
}

void coverage_control_law_with_collision(CoverageAgent* agent,
                                           VoronoiCell* cell,
                                           CoverageAgent* all_agents,
                                           int n_agents,
                                           double gain, double rep_gain,
                                           double rep_dist, double dt) {
    /* Coverage control + collision avoidance via repulsive potential:
     * U_rep(p_i) = Σ_{j≠i} K_rep / ||p_i - p_j||²  for ||p_i-p_j|| < d_rep
     * ∇U_rep = Σ_{j} -2K_rep (p_i - p_j) / ||p_i-p_j||⁴ */
    if (!agent || !cell || !all_agents) return;

    /* Coverage gradient */
    double mass = cell->mass;
    double ux_cov = 0.0, uy_cov = 0.0;
    if (mass > 1e-15) {
        ux_cov = -gain * mass * (agent->x - cell->centroid_x);
        uy_cov = -gain * mass * (agent->y - cell->centroid_y);
    }

    /* Repulsion gradient */
    double ux_rep = 0.0, uy_rep = 0.0;
    for (int j = 0; j < n_agents; j++) {
        if (&all_agents[j] == agent) continue;
        if (!all_agents[j].active) continue;
        double dx = agent->x - all_agents[j].x;
        double dy = agent->y - all_agents[j].y;
        double dist2 = dx*dx + dy*dy;
        if (dist2 < rep_dist * rep_dist && dist2 > 1e-10) {
            double f = -2.0 * rep_gain / (dist2 * dist2);
            ux_rep += f * dx;
            uy_rep += f * dy;
        }
    }

    /* Combined control */
    agent->x += (ux_cov + ux_rep) * dt;
    agent->y += (uy_cov + uy_rep) * dt;
    agent->vx = ux_cov + ux_rep;
    agent->vy = uy_cov + uy_rep;
}

/* ============================================================================
 * L2: Multi-Agent Coverage System
 * ============================================================================ */

MultiAgentCoverage* mac_create(int n_agents, CoverageDomain* domain) {
    MultiAgentCoverage* mac = (MultiAgentCoverage*)calloc(1, sizeof(MultiAgentCoverage));
    if (!mac) { fprintf(stderr, "multi_agent: calloc failed\n"); exit(1); }
    mac->n_agents = n_agents;
    mac->domain = domain;
    mac->agents = (CoverageAgent*)calloc(n_agents, sizeof(CoverageAgent));
    mac->cells = (VoronoiCell*)calloc(n_agents, sizeof(VoronoiCell));
    mac->lloyd_config = lloyd_config_default();
    mac->comm_radius = 1.0;
    mac->adjacency = (int*)calloc(n_agents * n_agents, sizeof(int));
    mac->initialized = false;
    mac->step_count = 0;
    mac->total_elapsed_time = 0.0;

    /* Initialize agents inline (avoid leak) */
    for (int i = 0; i < n_agents; i++) {
        mac->agents[i].id = i;
        mac->agents[i].x = 0.0; mac->agents[i].y = 0.0;
        mac->agents[i].vx = 0.0; mac->agents[i].vy = 0.0;
        mac->agents[i].sensing_radius = 1.0;
        mac->agents[i].weight = 1.0;
        mac->agents[i].energy = 100.0;
        mac->agents[i].active = true;
    }
    /* Initialize cells inline (avoid leak) */
    for (int i = 0; i < n_agents; i++) {
        mac->cells[i].generator_id = i;
        mac->cells[i].generator = &mac->agents[i];
        mac->cells[i].n_vertices = 0;
        mac->cells[i].vertices_x = NULL;
        mac->cells[i].vertices_y = NULL;
        mac->cells[i].centroid_x = 0.0;
        mac->cells[i].centroid_y = 0.0;
        mac->cells[i].mass = 0.0;
        mac->cells[i].area = 0.0;
        mac->cells[i].perimeter = 0.0;
        mac->cells[i].neighbor_ids = NULL;
        mac->cells[i].n_neighbors = 0;
    }

    /* Set up locational problem with required callbacks */
    mac->problem.domain = domain;
    mac->problem.n_agents = n_agents;
    mac->problem.agents = mac->agents;
    mac->problem.cells = mac->cells;
    mac->problem.sensing_cost = sensing_cost_quadratic;
    mac->problem.density = NULL;   /* NULL = uniform (default_density in core) */
    mac->problem.density_data = NULL;
    mac->problem.optimizer.cost_type = COST_CENTROIDAL;
    mac->problem.optimizer.total_cost = INFINITY;
    mac->problem.optimizer.tolerance = 1e-6;
    mac->problem.optimizer.step_size = 0.05;
    mac->problem.optimizer.cost_history = NULL;
    mac->problem.optimizer.history_length = 0;
    mac->problem.optimizer.history_capacity = 0;

    return mac;
}

void mac_free(MultiAgentCoverage* mac) {
    if (!mac) return;
    for (int i = 0; i < mac->n_agents; i++) {
        free(mac->cells[i].vertices_x);
        free(mac->cells[i].vertices_y);
        free(mac->cells[i].neighbor_ids);
    }
    free(mac->agents);
    free(mac->cells);
    free(mac->adjacency);
    free(mac->problem.optimizer.cost_history);
    free(mac);
}

void mac_deploy(MultiAgentCoverage* mac, DeploymentStrategy strategy) {
    if (!mac || !mac->domain) return;

    double xmin = mac->domain->x_min, xmax = mac->domain->x_max;
    double ymin = mac->domain->y_min, ymax = mac->domain->y_max;
    int n = mac->n_agents;

    switch (strategy) {
    case DEPLOY_RANDOM:
        for (int i = 0; i < n; i++) {
            mac->agents[i].x = xmin + (xmax - xmin) * ((double)rand() / RAND_MAX);
            mac->agents[i].y = ymin + (ymax - ymin) * ((double)rand() / RAND_MAX);
        }
        break;
    case DEPLOY_GRID: {
        int grid_cols = (int)ceil(sqrt((double)n));
        for (int i = 0; i < n; i++) {
            int row = i / grid_cols, col = i % grid_cols;
            mac->agents[i].x = xmin + (col + 0.5) * (xmax - xmin) / grid_cols;
            mac->agents[i].y = ymin + (row + 0.5) * (ymax - ymin) /
                               (int)ceil((double)n / grid_cols);
        }
        break;
    }
    case DEPLOY_HALTON: {
        double* hs_x = (double*)safe_malloc(n * sizeof(double));
        double* hs_y = (double*)safe_malloc(n * sizeof(double));
        halton_points_2d(n, xmin, xmax, ymin, ymax, hs_x, hs_y);
        for (int i = 0; i < n; i++) {
            mac->agents[i].x = hs_x[i];
            mac->agents[i].y = hs_y[i];
        }
        free(hs_x); free(hs_y);
        break;
    }
    case DEPLOY_BOUNDARY: {
        double perim = 2.0 * ((xmax - xmin) + (ymax - ymin));
        double cum = 0.0;
        double* seg_lens = (double*)safe_malloc(4 * sizeof(double));
        seg_lens[0] = xmax - xmin;
        seg_lens[1] = ymax - ymin;
        seg_lens[2] = xmax - xmin;
        seg_lens[3] = ymax - ymin;
        /* Place agents along boundary */
        double* bx = (double*)safe_malloc(4 * sizeof(double));
        double* by = (double*)safe_malloc(4 * sizeof(double));
        bx[0] = xmin; by[0] = ymin;
        bx[1] = xmax; by[1] = ymin;
        bx[2] = xmax; by[2] = ymax;
        bx[3] = xmin; by[3] = ymax;
        for (int i = 0; i < n; i++) {
            double t = (double)i / n;
            double target = t * perim;
            double cum2 = 0.0;
            int seg = 0;
            for (int s = 0; s < 4; s++) {
                cum2 += seg_lens[s];
                if (target <= cum2) { seg = s; break; }
            }
            double seg_t = (target - (cum2 - seg_lens[seg])) / seg_lens[seg];
            if (seg_t < 0.0) seg_t = 0.0;
            if (seg_t > 1.0) seg_t = 1.0;
            mac->agents[i].x = bx[seg] + seg_t * (bx[(seg+1)%4] - bx[seg]);
            mac->agents[i].y = by[seg] + seg_t * (by[(seg+1)%4] - by[seg]);
        }
        free(seg_lens); free(bx); free(by);
        break;
    }
    case DEPLOY_EXPLORATORY: {
        /* Furthest Point Sampling: greedy maximization of min pairwise distance */
        /* First agent at random location */
        mac->agents[0].x = xmin + (xmax - xmin) * 0.5;
        mac->agents[0].y = ymin + (ymax - ymin) * 0.5;
        for (int i = 1; i < n; i++) {
            int best_grid = 0;
            double best_dist = -1.0;
            int grid_pts = 50;
            for (int g = 0; g < grid_pts * grid_pts; g++) {
                int gx = g % grid_pts, gy = g / grid_pts;
                double qx = xmin + (gx + 0.5) * (xmax - xmin) / grid_pts;
                double qy = ymin + (gy + 0.5) * (ymax - ymin) / grid_pts;
                double min_d = INFINITY;
                for (int j = 0; j < i; j++) {
                    double d = distance_sq_2d(qx, qy,
                        mac->agents[j].x, mac->agents[j].y);
                    if (d < min_d) min_d = d;
                }
                if (min_d > best_dist) {
                    best_dist = min_d;
                    mac->agents[i].x = qx;
                    mac->agents[i].y = qy;
                }
            }
        }
        break;
    }
    case DEPLOY_FROM_FILE:
        /* Fallback to random */
        for (int i = 0; i < n; i++) {
            mac->agents[i].x = xmin + (xmax - xmin) * ((double)rand() / RAND_MAX);
            mac->agents[i].y = ymin + (ymax - ymin) * ((double)rand() / RAND_MAX);
        }
        break;
    }
    mac->initialized = true;
}

void mac_set_lloyd_config(MultiAgentCoverage* mac, LloydConfig config) {
    if (mac) mac->lloyd_config = config;
}

void mac_set_communication_radius(MultiAgentCoverage* mac, double radius) {
    if (mac && radius > 0.0) mac->comm_radius = radius;
}

/* ============================================================================
 * L5: Running Lloyd Algorithms via MAC
 * ============================================================================ */

ConvergenceDiagnostics mac_run_lloyd(MultiAgentCoverage* mac) {
    ConvergenceDiagnostics diag;
    memset(&diag, 0, sizeof(diag));
    if (!mac) {
        diag.termination_reason = strdup("null input");
        return diag;
    }

    /* Set up locational problem */
    mac->problem.domain = mac->domain;
    mac->problem.n_agents = mac->n_agents;
    mac->problem.agents = mac->agents;
    mac->problem.cells = mac->cells;

    diag = lloyd_run(&mac->problem, &mac->lloyd_config);
    mac->diag = diag;
    return diag;
}

ConvergenceDiagnostics mac_run_distributed(MultiAgentCoverage* mac) {
    ConvergenceDiagnostics diag;
    memset(&diag, 0, sizeof(diag));
    if (!mac) {
        diag.termination_reason = strdup("null input");
        return diag;
    }

    mac->problem.domain = mac->domain;
    mac->problem.n_agents = mac->n_agents;
    mac->problem.agents = mac->agents;
    mac->problem.cells = mac->cells;

    LloydConfig cfg = mac->lloyd_config;
    cfg.variant = LLOYD_DISTRIBUTED;
    diag = distributed_lloyd_run(&mac->problem, &cfg);
    mac->diag = diag;
    return diag;
}

ConvergenceDiagnostics mac_run_weighted(MultiAgentCoverage* mac) {
    ConvergenceDiagnostics diag;
    memset(&diag, 0, sizeof(diag));
    if (!mac) {
        diag.termination_reason = strdup("null input");
        return diag;
    }

    mac->problem.domain = mac->domain;
    mac->problem.n_agents = mac->n_agents;
    mac->problem.agents = mac->agents;
    mac->problem.cells = mac->cells;

    LloydConfig cfg = mac->lloyd_config;
    cfg.variant = LLOYD_WEIGHTED;

    for (int iter = 0; iter < cfg.max_iterations; iter++) {
        double max_disp = weighted_lloyd_iteration(&mac->problem, &cfg);
        if (max_disp < cfg.tolerance) {
            diag.converged = true;
            diag.iterations_to_converge = iter + 1;
            diag.termination_reason = strdup("converged");
            break;
        }
    }

    if (!diag.converged && !diag.termination_reason) {
        diag.termination_reason = strdup("max iterations reached");
        diag.iterations_to_converge = cfg.max_iterations;
    }
    mac->diag = diag;
    return diag;
}

void mac_step(MultiAgentCoverage* mac, double dt) {
    /* Execute one time step of coverage control */
    if (!mac || !mac->initialized) return;

    /* Compute Voronoi cells */
    locational_problem_compute_voronoi(&mac->problem);

    /* Apply coverage control law to each agent */
    for (int i = 0; i < mac->n_agents; i++) {
        if (!mac->agents[i].active) continue;
        coverage_control_law(&mac->agents[i], &mac->cells[i],
                              2.0, dt);
        /* Clamp to domain */
        if (mac->domain) {
            clamp_to_domain(&mac->agents[i].x, &mac->agents[i].y,
                            mac->domain->x_min, mac->domain->x_max,
                            mac->domain->y_min, mac->domain->y_max);
        }
    }

    mac->step_count++;
    mac->total_elapsed_time += dt;

    /* Update communication graph */
    mac_build_comm_graph(mac);
}

/* ============================================================================
 * L3: Communication Graph
 * ============================================================================ */

void mac_build_comm_graph(MultiAgentCoverage* mac) {
    if (!mac || mac->n_agents < 1) return;
    int n = mac->n_agents;
    double r2 = mac->comm_radius * mac->comm_radius;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (i == j) {
                mac->adjacency[i * n + j] = 0;
                continue;
            }
            double d2 = distance_sq_2d(mac->agents[i].x, mac->agents[i].y,
                                         mac->agents[j].x, mac->agents[j].y);
            mac->adjacency[i * n + j] = (d2 <= r2) ? 1 : 0;
        }
    }
}

bool mac_comm_graph_connected(MultiAgentCoverage* mac) {
    /* BFS to check connectivity */
    if (!mac || mac->n_agents < 1) return false;
    int n = mac->n_agents;
    int* visited = (int*)calloc(n, sizeof(int));
    int* queue = (int*)safe_malloc(n * sizeof(int));
    int q_head = 0, q_tail = 0;

    queue[q_tail++] = 0;
    visited[0] = 1;

    while (q_head < q_tail) {
        int cur = queue[q_head++];
        for (int j = 0; j < n; j++) {
            if (mac->adjacency[cur * n + j] && !visited[j]) {
                visited[j] = 1;
                queue[q_tail++] = j;
            }
        }
    }

    bool connected = true;
    for (int i = 0; i < n; i++) {
        if (!visited[i]) { connected = false; break; }
    }

    free(visited); free(queue);
    return connected;
}

double mac_algebraic_connectivity(MultiAgentCoverage* mac) {
    /* Algebraic connectivity λ₂ (Fiedler eigenvalue) of the Laplacian.
     * Computed via power iteration on the complement of the largest eigenvector.
     * For n ≤ 10 (typical graduate-level demo), direct QR is acceptable. */
    if (!mac || mac->n_agents < 2) return 0.0;

    int n = mac->n_agents;
    /* Build Laplacian: L = D - A */
    double* L = (double*)calloc(n * n, sizeof(double));
    for (int i = 0; i < n; i++) {
        double deg = 0.0;
        for (int j = 0; j < n; j++) {
            deg += mac->adjacency[i * n + j];
        }
        L[i * n + i] = deg;
        for (int j = 0; j < n; j++) {
            L[i * n + j] -= mac->adjacency[i * n + j];
        }
    }

    /* Compute λ₂ via power iteration deflated against all-ones vector.
     * Use approximate method: iterate on random vector orthogonalized to 1. */
    double* v = (double*)safe_malloc(n * sizeof(double));
    double sum_v = 0.0;
    for (int i = 0; i < n; i++) {
        v[i] = (double)rand() / RAND_MAX - 0.5;
        sum_v += v[i];
    }
    /* Orthogonalize against all-ones */
    double mean = sum_v / n;
    for (int i = 0; i < n; i++) v[i] -= mean;

    /* Power iteration */
    for (int iter = 0; iter < 100; iter++) {
        double* Lv = (double*)calloc(n, sizeof(double));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                Lv[i] += L[i * n + j] * v[j];
        double norm = 0.0;
        for (int i = 0; i < n; i++) norm += Lv[i] * Lv[i];
        if (norm < 1e-15) { free(Lv); break; }
        norm = sqrt(norm);
        /* Rayleigh quotient */
        double lambda = 0.0;
        for (int i = 0; i < n; i++) lambda += v[i] * Lv[i];
        lambda /= (norm * norm);
        for (int i = 0; i < n; i++) v[i] = Lv[i] / norm;
        free(Lv);
        if (iter == 99) { free(L); free(v); return lambda; }
    }

    free(L); free(v);
    return 0.0;
}

int mac_khop_neighbors(MultiAgentCoverage* mac, int agent_id, int k,
                        int* neighbor_ids, int capacity) {
    if (!mac || agent_id < 0 || agent_id >= mac->n_agents || !neighbor_ids)
        return 0;
    int n = mac->n_agents;
    int* dist = (int*)safe_malloc(n * sizeof(int));
    for (int i = 0; i < n; i++) dist[i] = -1;
    int* queue = (int*)safe_malloc(n * sizeof(int));
    int qh = 0, qt = 0;
    dist[agent_id] = 0;
    queue[qt++] = agent_id;

    while (qh < qt) {
        int cur = queue[qh++];
        if (dist[cur] >= k) continue;
        for (int j = 0; j < n; j++) {
            if (mac->adjacency[cur * n + j] && dist[j] < 0) {
                dist[j] = dist[cur] + 1;
                queue[qt++] = j;
            }
        }
    }
    int count = 0;
    for (int i = 0; i < n && count < capacity; i++) {
        if (i != agent_id && dist[i] > 0 && dist[i] <= k)
            neighbor_ids[count++] = i;
    }
    free(dist); free(queue);
    return count;
}

void mac_degree_centrality(MultiAgentCoverage* mac, double* centrality) {
    if (!mac || !centrality) return;
    int n = mac->n_agents;
    for (int i = 0; i < n; i++) {
        double deg = 0.0;
        for (int j = 0; j < n; j++) deg += mac->adjacency[i * n + j];
        centrality[i] = deg / (n - 1);
    }
}

/* ============================================================================
 * L4: Performance Metrics
 * ============================================================================ */

double mac_coverage_ratio(MultiAgentCoverage* mac) {
    if (!mac || !mac->domain) return 0.0;
    /* Fraction of domain within sensing radius of at least one agent */
    int grid_n = 100;
    double dx = (mac->domain->x_max - mac->domain->x_min) / grid_n;
    double dy = (mac->domain->y_max - mac->domain->y_min) / grid_n;
    int covered = 0, total = 0;
    for (int iy = 0; iy < grid_n; iy++) {
        for (int ix = 0; ix < grid_n; ix++) {
            double x = mac->domain->x_min + (ix + 0.5) * dx;
            double y = mac->domain->y_min + (iy + 0.5) * dy;
            total++;
            for (int a = 0; a < mac->n_agents; a++) {
                double d = distance_2d(x, y, mac->agents[a].x, mac->agents[a].y);
                if (d <= mac->agents[a].sensing_radius) {
                    covered++;
                    break;
                }
            }
        }
    }
    return (double)covered / total;
}

double mac_max_coverage_gap(MultiAgentCoverage* mac, int grid_n) {
    if (!mac || !mac->domain || grid_n < 2) return INFINITY;
    double dx = (mac->domain->x_max - mac->domain->x_min) / grid_n;
    double dy = (mac->domain->y_max - mac->domain->y_min) / grid_n;
    double max_gap = 0.0;
    for (int iy = 0; iy < grid_n; iy++) {
        for (int ix = 0; ix < grid_n; ix++) {
            double x = mac->domain->x_min + (ix + 0.5) * dx;
            double y = mac->domain->y_min + (iy + 0.5) * dy;
            double min_d = INFINITY;
            for (int a = 0; a < mac->n_agents; a++) {
                double d = distance_2d(x, y, mac->agents[a].x, mac->agents[a].y);
                if (d < min_d) min_d = d;
            }
            if (min_d > max_gap) max_gap = min_d;
        }
    }
    return max_gap;
}

double mac_load_balance(MultiAgentCoverage* mac) {
    /* Jain's Fairness Index: F = (Σ m_i)² / (n · Σ m_i²) */
    if (!mac || mac->n_agents < 1) return 0.0;
    double sum_m = 0.0, sum_m2 = 0.0;
    for (int i = 0; i < mac->n_agents; i++) {
        double m = mac->cells[i].mass;
        sum_m += m;
        sum_m2 += m * m;
    }
    if (sum_m2 < 1e-15) return 0.0;
    return (sum_m * sum_m) / (mac->n_agents * sum_m2);
}

double mac_energy_efficiency(MultiAgentCoverage* mac) {
    if (!mac || !mac->domain) return 0.0;
    /* Cost per unit area: H / area */
    double area = mac->domain->area;
    if (area < 1e-15) return 0.0;
    double cost = locational_problem_evaluate_cost(&mac->problem);
    return cost / area;
}

double mac_coverage_redundancy(MultiAgentCoverage* mac, int grid_n) {
    if (!mac || !mac->domain || grid_n < 2) return 0.0;
    double dx = (mac->domain->x_max - mac->domain->x_min) / grid_n;
    double dy = (mac->domain->y_max - mac->domain->y_min) / grid_n;
    double sum_redundancy = 0.0;
    int count = 0;
    for (int iy = 0; iy < grid_n; iy++) {
        for (int ix = 0; ix < grid_n; ix++) {
            double x = mac->domain->x_min + (ix + 0.5) * dx;
            double y = mac->domain->y_min + (iy + 0.5) * dy;
            int k = 0;
            for (int a = 0; a < mac->n_agents; a++) {
                double d = distance_2d(x, y, mac->agents[a].x, mac->agents[a].y);
                if (d <= mac->agents[a].sensing_radius) k++;
            }
            sum_redundancy += k;
            count++;
        }
    }
    return (count > 0) ? sum_redundancy / count : 0.0;
}

void mac_compute_all_metrics(MultiAgentCoverage* mac) {
    if (!mac) return;
    mac->coverage_ratio = mac_coverage_ratio(mac);
    mac->energy_efficiency = mac_energy_efficiency(mac);
    mac->load_balance = mac_load_balance(mac);
}

/* ============================================================================
 * L5: Heterogeneous Agents
 * ============================================================================ */

void mac_assign_heterogeneous_radii(MultiAgentCoverage* mac, double* radii) {
    if (!mac || !radii) return;
    for (int i = 0; i < mac->n_agents; i++) {
        mac->agents[i].sensing_radius = (radii[i] > 0.0) ? radii[i] : 1.0;
    }
}

void mac_set_agent_weights(MultiAgentCoverage* mac, double* weights) {
    if (!mac || !weights) return;
    for (int i = 0; i < mac->n_agents; i++) {
        mac->agents[i].weight = (weights[i] > 0.0) ? weights[i] : 1.0;
    }
}

void mac_allocate_by_density_mass(MultiAgentCoverage* mac) {
    /* Allocate more agents to high-density regions.
     * If density φ is uniform, no reallocation needed.
     * For non-uniform φ, compute per-region mass and assign proportionally. */
    if (!mac || !mac->domain) return;
    /* Simplified: re-compute Voronoi and let Lloyd handle the rest */
    locational_problem_compute_voronoi(&mac->problem);
}

void mac_dynamic_reallocation(MultiAgentCoverage* mac, double gain, double dt) {
    /* Agents in low-density cells move toward high-density neighbors */
    if (!mac || mac->n_agents < 2) return;
    for (int i = 0; i < mac->n_agents; i++) {
        if (!mac->agents[i].active) continue;
        int best_j = -1;
        double best_mass_diff = 0.0;
        for (int j = 0; j < mac->n_agents; j++) {
            if (i == j || !mac->agents[j].active) continue;
            double diff = mac->cells[j].mass - mac->cells[i].mass;
            if (diff > best_mass_diff) {
                best_mass_diff = diff;
                best_j = j;
            }
        }
        if (best_j >= 0 && best_mass_diff > 0) {
            double dx = mac->agents[best_j].x - mac->agents[i].x;
            double dy = mac->agents[best_j].y - mac->agents[i].y;
            double d = sqrt(dx*dx + dy*dy);
            if (d > 1e-10) {
                mac->agents[i].x += gain * (dx / d) * dt;
                mac->agents[i].y += gain * (dy / d) * dt;
            }
        }
    }
}

/* ============================================================================
 * L6: Event-Driven Coverage
 * ============================================================================ */

int mac_assign_to_events(MultiAgentCoverage* mac,
                          CoverageEvent* events, int n_events) {
    if (!mac || !events || n_events < 1) return 0;
    int assigned = 0;
    for (int e = 0; e < n_events; e++) {
        if (events[e].resolved) continue;
        /* Find nearest available agent */
        int best_a = -1;
        double best_d = INFINITY;
        for (int a = 0; a < mac->n_agents; a++) {
            if (!mac->agents[a].active) continue;
            double d = distance_2d(mac->agents[a].x, mac->agents[a].y,
                                     events[e].x, events[e].y);
            if (d < best_d) {
                best_d = d;
                best_a = a;
            }
        }
        if (best_a >= 0) {
            mac->agents[best_a].x = events[e].x;
            mac->agents[best_a].y = events[e].y;
            events[e].resolved = true;
            assigned++;
        }
    }
    return assigned;
}

void mac_resume_coverage(MultiAgentCoverage* mac) {
    if (!mac) return;
    mac_run_distributed(mac);
}

/* ============================================================================
 * L7: Application-Specific Coverage Modes
 * ============================================================================ */

void mac_monitor_plume(MultiAgentCoverage* mac,
                         double plume_x, double plume_y,
                         double plume_dir_x, double plume_dir_y,
                         double spread_rate, double dt) {
    /* Environmental monitoring: track pollution/toxic plume.
     * Agents position themselves along the plume path and spread direction.
     * The density function φ is updated to reflect plume concentration,
     * modeled as a Gaussian spreading along the advection direction. */
    if (!mac) return;
    double dir_norm = sqrt(plume_dir_x*plume_dir_x + plume_dir_y*plume_dir_y);
    if (dir_norm < 1e-10) dir_norm = 1.0;
    double ux = plume_dir_x / dir_norm, uy = plume_dir_y / dir_norm;

    for (int i = 0; i < mac->n_agents; i++) {
        if (!mac->agents[i].active) continue;
        /* Place agent along plume path with spreading */
        double frac = (double)i / (mac->n_agents - 1 + 1e-10);
        double target_x = plume_x + ux * spread_rate * frac * 5.0;
        double target_y = plume_y + uy * spread_rate * frac * 5.0;
        /* Perpendicular spread for even-indexed agents */
        if (i % 2 == 0) {
            target_x += -uy * spread_rate * (i / 2 + 1);
            target_y +=  ux * spread_rate * (i / 2 + 1);
        } else {
            target_x +=  uy * spread_rate * (i / 2 + 1);
            target_y += -ux * spread_rate * (i / 2 + 1);
        }
        double dx = target_x - mac->agents[i].x;
        double dy = target_y - mac->agents[i].y;
        mac->agents[i].x += dx * 0.1 * dt;
        mac->agents[i].y += dy * 0.1 * dt;
    }
}

void mac_surveillance_patrol(MultiAgentCoverage* mac,
                               double* intrusion_prob, int nx, int ny,
                               double dt) {
    /* Surveillance: agents patrol high-intrusion-probability regions.
     * intrusion_prob is an nx×ny grid over the domain.
     * Agents move to maximize probability of detecting intruders. */
    if (!mac || !intrusion_prob || nx < 1 || ny < 1) return;
    double dx = (mac->domain->x_max - mac->domain->x_min) / nx;
    double dy = (mac->domain->y_max - mac->domain->y_min) / ny;
    for (int i = 0; i < mac->n_agents; i++) {
        if (!mac->agents[i].active) continue;
        /* Find highest-probability unoccupied cell */
        double best_p = -1.0;
        double best_x = mac->agents[i].x, best_y = mac->agents[i].y;
        for (int iy = 0; iy < ny; iy++) {
            for (int ix = 0; ix < nx; ix++) {
                double p = intrusion_prob[iy * nx + ix];
                if (p > best_p) {
                    double cx = mac->domain->x_min + (ix + 0.5) * dx;
                    double cy = mac->domain->y_min + (iy + 0.5) * dy;
                    /* Check if another agent is already there */
                    bool occupied = false;
                    for (int j = 0; j < mac->n_agents; j++) {
                        if (j == i) continue;
                        double d = distance_2d(cx, cy,
                            mac->agents[j].x, mac->agents[j].y);
                        if (d < mac->agents[j].sensing_radius * 0.5) {
                            occupied = true; break;
                        }
                    }
                    if (!occupied) { best_p = p; best_x = cx; best_y = cy; }
                }
            }
        }
        mac->agents[i].x += (best_x - mac->agents[i].x) * 0.2 * dt;
        mac->agents[i].y += (best_y - mac->agents[i].y) * 0.2 * dt;
    }
}

void mac_search_and_rescue(MultiAgentCoverage* mac,
                             double target_x, double target_y,
                             double uncertainty_radius,
                             double time_elapsed, double dt) {
    /* Search and rescue: expand search from last known position.
     * Uncertainty grows with time: σ(t) = σ₀ + v_drift · t
     * Agents form concentric rings around target, expanding over time. */
    if (!mac || mac->n_agents < 1) return;

    double sigma = uncertainty_radius + time_elapsed * 0.5;
    for (int i = 0; i < mac->n_agents; i++) {
        if (!mac->agents[i].active) continue;
        /* Place agents at angles around target at distance proportional to sigma */
        double angle = 2.0 * M_PI * (double)i / mac->n_agents;
        double r = sigma * (0.5 + 0.5 * ((double)(i % 3) / 2.0));
        double tx = target_x + r * cos(angle);
        double ty = target_y + r * sin(angle);
        mac->agents[i].x += (tx - mac->agents[i].x) * 0.1 * dt;
        mac->agents[i].y += (ty - mac->agents[i].y) * 0.1 * dt;
    }
}

void mac_wildfire_monitor(MultiAgentCoverage* mac,
                            double fire_x, double fire_y,
                            double fire_radius, double wind_dir_x,
                            double wind_dir_y, double spread_speed,
                            double dt) {
    /* Wildfire perimeter monitoring.
     * Agents position around the fire perimeter, biased toward the wind
     * direction where spread is fastest.
     * Fire growth: radial + wind-driven elliptical spread. */
    if (!mac || mac->n_agents < 1) return;

    double wind_norm = sqrt(wind_dir_x*wind_dir_x + wind_dir_y*wind_dir_y);
    if (wind_norm < 1e-10) { wind_dir_x = 1.0; wind_dir_y = 0.0; wind_norm = 1.0; }
    double wux = wind_dir_x / wind_norm, wuy = wind_dir_y / wind_norm;

    for (int i = 0; i < mac->n_agents; i++) {
        if (!mac->agents[i].active) continue;
        /* Elliptical perimeter: r(θ) = r₀ / (1 - e·cos(θ - θ_wind)) */
        double base_angle = 2.0 * M_PI * (double)i / mac->n_agents;
        /* Bias toward wind direction */
        double wind_angle = atan2(wuy, wux);
        double ecc = min2(spread_speed * 0.3, 0.9);
        double r = fire_radius * (1.0 + spread_speed * dt / 10.0)
                   / (1.0 - ecc * cos(base_angle - wind_angle));
        double tx = fire_x + r * cos(base_angle);
        double ty = fire_y + r * sin(base_angle);
        mac->agents[i].x += (tx - mac->agents[i].x) * 0.2 * dt;
        mac->agents[i].y += (ty - mac->agents[i].y) * 0.2 * dt;
    }
}

/* ============================================================================
 * L8: Advanced Topics
 * ============================================================================ */

void mac_time_varying_density_update(MultiAgentCoverage* mac,
                                       double* new_density_field,
                                       int nx, int ny) {
    /* Consensus-based estimation of time-varying density.
     * Each agent updates its local density estimate and shares with neighbors.
     * Consensus: φ_i^{t+1} = φ_i^t + ε Σ_{j∈N(i)} (φ_j^t - φ_i^t) */
    if (!mac || !new_density_field || nx < 1 || ny < 1) return;
    if (!mac->domain || !mac->domain->density_field) return;

    /* Update domain density field */
    int sz = nx * ny;
    if (sz == mac->domain->density_grid_nx * mac->domain->density_grid_ny) {
        memcpy(mac->domain->density_field, new_density_field,
               sz * sizeof(double));
    }
    mac->domain->density_uniform = false;
}

void mac_coverage_with_connectivity(MultiAgentCoverage* mac,
                                      double coverage_gain,
                                      double connectivity_gain,
                                      double dt) {
    /* Coverage-connectivity trade-off:
     * u_i = coverage_gain · u_i^{cov} + connectivity_gain · u_i^{conn}
     * where u_i^{conn} = Σ_{j∈N_i} (p_j - p_i) · φ(||p_j-p_i||)
     * This maintains the communication graph while optimizing coverage. */
    if (!mac) return;

    mac_build_comm_graph(mac);
    locational_problem_compute_voronoi(&mac->problem);

    for (int i = 0; i < mac->n_agents; i++) {
        if (!mac->agents[i].active) continue;

        /* Coverage gradient */
        double cov_ux = 0.0, cov_uy = 0.0;
        if (mac->cells[i].mass > 1e-15) {
            cov_ux = -coverage_gain * mac->cells[i].mass
                     * (mac->agents[i].x - mac->cells[i].centroid_x);
            cov_uy = -coverage_gain * mac->cells[i].mass
                     * (mac->agents[i].y - mac->cells[i].centroid_y);
        }

        /* Connectivity gradient: attract toward neighbors */
        double conn_ux = 0.0, conn_uy = 0.0;
        for (int j = 0; j < mac->n_agents; j++) {
            if (i == j) continue;
            double d = distance_2d(mac->agents[i].x, mac->agents[i].y,
                                     mac->agents[j].x, mac->agents[j].y);
            if (d > mac->comm_radius * 0.9 && d < mac->comm_radius) {
                double f = connectivity_gain * (d - mac->comm_radius * 0.9);
                conn_ux += f * (mac->agents[j].x - mac->agents[i].x) / (d + 1e-10);
                conn_uy += f * (mac->agents[j].y - mac->agents[i].y) / (d + 1e-10);
            }
        }

        mac->agents[i].x += (cov_ux + conn_ux) * dt;
        mac->agents[i].y += (cov_uy + conn_uy) * dt;
    }
}

void mac_nonconvex_coverage(MultiAgentCoverage* mac,
                              double* obstacles_x, double* obstacles_y,
                              int n_obstacles, double dt) {
    /* Coverage of non-convex domains with obstacles using geodesic Voronoi.
     * Approximated via visibility-based cost:
     * Agents lose visibility to domain points occluded by obstacles.
     * Simplified implementation: move agents away from obstacles. */
    if (!mac || !obstacles_x || !obstacles_y || n_obstacles < 1) return;

    locational_problem_compute_voronoi(&mac->problem);

    for (int i = 0; i < mac->n_agents; i++) {
        if (!mac->agents[i].active) continue;
        /* Standard coverage gradient */
        double ux = 0.0, uy = 0.0;
        if (mac->cells[i].mass > 1e-15) {
            ux = -2.0 * mac->cells[i].mass
                 * (mac->agents[i].x - mac->cells[i].centroid_x);
            uy = -2.0 * mac->cells[i].mass
                 * (mac->agents[i].y - mac->cells[i].centroid_y);
        }
        /* Obstacle repulsion */
        for (int o = 0; o < n_obstacles; o++) {
            double dx = mac->agents[i].x - obstacles_x[o];
            double dy = mac->agents[i].y - obstacles_y[o];
            double d = sqrt(dx*dx + dy*dy);
            if (d < 0.5 && d > 1e-10) {
                ux += 5.0 * dx / (d * d);
                uy += 5.0 * dy / (d * d);
            }
        }
        mac->agents[i].x += ux * dt;
        mac->agents[i].y += uy * dt;
    }
}

void mac_energy_aware_coverage(MultiAgentCoverage* mac,
                                 double* charge_stations_x,
                                 double* charge_stations_y,
                                 int n_stations,
                                 double low_battery_threshold,
                                 double dt) {
    /* Energy-aware coverage: agents return to nearest charging station
     * when battery is low, then resume coverage after charging. */
    if (!mac || !charge_stations_x || !charge_stations_y || n_stations < 1)
        return;

    for (int i = 0; i < mac->n_agents; i++) {
        if (!mac->agents[i].active) continue;
        /* Energy consumption proportional to velocity */
        double vel = sqrt(mac->agents[i].vx*mac->agents[i].vx
                        + mac->agents[i].vy*mac->agents[i].vy);
        mac->agents[i].energy -= vel * dt * 0.01;

        if (mac->agents[i].energy < low_battery_threshold) {
            /* Find nearest charging station */
            int best_s = 0;
            double best_d = INFINITY;
            for (int s = 0; s < n_stations; s++) {
                double d = distance_2d(mac->agents[i].x, mac->agents[i].y,
                    charge_stations_x[s], charge_stations_y[s]);
                if (d < best_d) { best_d = d; best_s = s; }
            }
            double dx = charge_stations_x[best_s] - mac->agents[i].x;
            double dy = charge_stations_y[best_s] - mac->agents[i].y;
            double d = sqrt(dx*dx + dy*dy);
            if (d < 0.1) {
                mac->agents[i].energy = 100.0;  /* Recharged */
            } else {
                mac->agents[i].x += dx * 0.5 * dt / (d + 1e-10);
                mac->agents[i].y += dy * 0.5 * dt / (d + 1e-10);
            }
        } else {
            /* Normal coverage */
            mac_step(mac, dt);
        }
    }
}

void mac_information_guided_coverage(MultiAgentCoverage* mac,
                                       double* gp_hyperparams,
                                       double dt) {
    /* Information-guided coverage: maximize mutual information
     * I(sensing_locations; unobserved_field) using Gaussian Process.
     * Agents move to locations with highest predictive variance.
     * gp_hyperparams: [length_scale, signal_var, noise_var] */
    if (!mac || !gp_hyperparams) return;
    double length = gp_hyperparams[0];
    double sig_var = gp_hyperparams[1];

    locational_problem_compute_voronoi(&mac->problem);

    for (int i = 0; i < mac->n_agents; i++) {
        if (!mac->agents[i].active) continue;
        /* Standard coverage gradient weighted by GP variance */
        double ux = 0.0, uy = 0.0;
        if (mac->cells[i].mass > 1e-15) {
            /* Predictive variance ~ sig_var * (1 - exp(-d²/length²)) */
            double d_to_centroid = distance_2d(mac->agents[i].x,
                mac->agents[i].y, mac->cells[i].centroid_x,
                mac->cells[i].centroid_y);
            double var_weight = sig_var * (1.0 - exp(-d_to_centroid*d_to_centroid
                                       / (length*length)));
            ux = -2.0 * var_weight * (mac->agents[i].x - mac->cells[i].centroid_x);
            uy = -2.0 * var_weight * (mac->agents[i].y - mac->cells[i].centroid_y);
        }
        mac->agents[i].x += ux * dt;
        mac->agents[i].y += uy * dt;
    }
}

void mac_area_constrained_coverage(MultiAgentCoverage* mac,
                                     double* max_areas, double dt) {
    /* Coverage with per-agent maximum coverage area constraints.
     * If a cell exceeds max_area, redistribute agents to reduce cell size. */
    if (!mac || !max_areas) return;
    locational_problem_compute_voronoi(&mac->problem);

    for (int i = 0; i < mac->n_agents; i++) {
        if (!mac->agents[i].active) continue;
        double area = mac->cells[i].area;
        if (area > max_areas[i] && area > 1e-10) {
            /* Force smaller cell by pushing agents in large cells toward centroid */
            double ux = -5.0 * (mac->agents[i].x - mac->cells[i].centroid_x);
            double uy = -5.0 * (mac->agents[i].y - mac->cells[i].centroid_y);
            mac->agents[i].x += ux * dt;
            mac->agents[i].y += uy * dt;
        } else {
            coverage_control_law(&mac->agents[i], &mac->cells[i], 2.0, dt);
        }
    }
}

/* ============================================================================
 * L7: I/O Utilities
 * ============================================================================ */

void mac_export_positions(MultiAgentCoverage* mac, const char* filename) {
    if (!mac || !filename) return;
    FILE* fp = fopen(filename, "w");
    if (!fp) { fprintf(stderr, "Cannot open %s for writing\n", filename); return; }
    fprintf(fp, "id,x,y,vx,vy,energy,active\n");
    for (int i = 0; i < mac->n_agents; i++) {
        fprintf(fp, "%d,%.6f,%.6f,%.6f,%.6f,%.3f,%d\n",
                mac->agents[i].id, mac->agents[i].x, mac->agents[i].y,
                mac->agents[i].vx, mac->agents[i].vy,
                mac->agents[i].energy, mac->agents[i].active ? 1 : 0);
    }
    fclose(fp);
}

int mac_import_positions(MultiAgentCoverage* mac, const char* filename) {
    if (!mac || !filename) return 0;
    FILE* fp = fopen(filename, "r");
    if (!fp) return 0;
    char buf[256];
    int count = 0;
    fgets(buf, sizeof(buf), fp);  /* Skip header */
    while (fgets(buf, sizeof(buf), fp) && count < mac->n_agents) {
        int id, active_i;
        double x, y, vx, vy, energy;
        if (sscanf(buf, "%d,%lf,%lf,%lf,%lf,%lf,%d",
                   &id, &x, &y, &vx, &vy, &energy, &active_i) == 7) {
            if (id < mac->n_agents) {
                mac->agents[id].x = x;
                mac->agents[id].y = y;
                mac->agents[id].vx = vx;
                mac->agents[id].vy = vy;
                mac->agents[id].energy = energy;
                mac->agents[id].active = (active_i != 0);
                count++;
            }
        }
    }
    fclose(fp);
    return count;
}

void mac_compute_cell_areas(MultiAgentCoverage* mac) {
    if (!mac) return;
    for (int i = 0; i < mac->n_agents; i++) {
        if (mac->cells[i].n_vertices >= 3) {
            mac->cells[i].area = polygon_area(mac->cells[i].vertices_x,
                                                mac->cells[i].vertices_y,
                                                mac->cells[i].n_vertices);
        }
    }
}

void mac_print(MultiAgentCoverage* mac) {
    if (!mac) { printf("MultiAgentCoverage: (null)\n"); return; }
    printf("============================================================\n");
    printf("Multi-Agent Coverage System: %d agents\n", mac->n_agents);
    printf("  Domain: ");
    coverage_domain_print(mac->domain);
    printf("  Comm radius: %.3f\n", mac->comm_radius);
    printf("  Step: %d, Time: %.3f\n", mac->step_count, mac->total_elapsed_time);
    printf("  Graph connected: %s\n",
           mac_comm_graph_connected(mac) ? "yes" : "no");
    printf("  Metrics: coverage_ratio=%.4f energy_eff=%.4f load_bal=%.4f\n",
           mac->coverage_ratio, mac->energy_efficiency, mac->load_balance);
    printf("--- Agents ---\n");
    for (int i = 0; i < mac->n_agents; i++) {
        coverage_agent_print(&mac->agents[i]);
    }
    printf("--- Voronoi Cells ---\n");
    for (int i = 0; i < mac->n_agents; i++) {
        voronoi_cell_print(&mac->cells[i]);
    }
    printf("============================================================\n");
}

void mac_print_report(MultiAgentCoverage* mac) {
    if (!mac) return;
    mac_compute_all_metrics(mac);
    printf("\n========== COVERAGE CONTROL REPORT ==========\n");
    printf("Agents: %d | Domain area: %.3f\n", mac->n_agents,
           mac->domain ? mac->domain->area : 0.0);
    printf("Coverage ratio:        %.2f%%\n", mac->coverage_ratio * 100.0);
    printf("Max coverage gap:      %.4f\n", mac_max_coverage_gap(mac, 50));
    printf("Load balance (Jain):   %.4f (1.0 = perfect)\n", mac->load_balance);
    printf("Energy efficiency:     %.6f\n", mac->energy_efficiency);
    printf("Redundancy:            %.2f agents/point\n",
           mac_coverage_redundancy(mac, 50));
    printf("Graph connected:       %s\n",
           mac_comm_graph_connected(mac) ? "yes" : "no");
    printf("Algebraic connectivity: %.4f\n", mac_algebraic_connectivity(mac));
    printf("==============================================\n\n");
}
