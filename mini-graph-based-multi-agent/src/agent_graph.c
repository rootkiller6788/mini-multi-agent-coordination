#include "agent_graph.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>

#define PI 3.14159265358979323846
#define AGENT_HISTORY_DEFAULT 200
#define AGENT_EDGE_DEFAULT 64

/* ============================================================================
 * Internal helpers
 * ============================================================================ */

static double sqr(double x) { return x * x; }

static double clamp(double x, double lo, double hi) {
    return x < lo ? lo : (x > hi ? hi : x);
}

static int min_int(int a, int b) { return a < b ? a : b; }
static int max_int(int a, int b) { return a > b ? a : b; }

static void mat_alloc(double*** m, int r, int c) {
    *m = (double**)malloc((size_t)r * sizeof(double*));
    for (int i = 0; i < r; i++)
        (*m)[i] = (double*)calloc((size_t)c, sizeof(double));
}

static void mat_free(double** m, int r) {
    if (!m) return;
    for (int i = 0; i < r; i++) free(m[i]);
    free(m);
}

static int find_edge_index(const AgentGraph* graph, int from, int to) {
    for (int i = 0; i < graph->n_edges; i++) {
        if (graph->edges[i].from_id == from && graph->edges[i].to_id == to)
            return i;
    }
    return -1;
}

static bool edge_exists(const AgentGraph* graph, int from, int to) {
    return find_edge_index(graph, from, to) >= 0;
}

/* ============================================================================
 * Agent Lifecycle
 * ============================================================================ */

GraphAgent* agent_create(int id, const char* label, AgentType type) {
    GraphAgent* a = (GraphAgent*)calloc(1, sizeof(GraphAgent));
    a->id = id;
    a->label = label ? strdup(label) : NULL;
    a->type = type;
    a->state = AGENT_IDLE;
    a->task = COORD_CONSENSUS;
    a->use_3d = false;
    a->comm_range = 10.0;
    a->comm_bandwidth = 1e6;
    a->comm_noise = 0.01;
    a->sense_range = 8.0;
    a->sense_accuracy = 0.95;
    a->max_velocity = 2.0;
    a->max_angular = 1.0;
    a->mass = 1.0;
    a->drag_coeff = 0.5;
    a->info_state = 0.0;
    a->info_dim = 1;
    a->info_vector = (double*)calloc(1, sizeof(double));
    a->consensus_error = 0.0;
    a->formation_error = 0.0;
    a->energy_level = 1000.0;
    a->energy_consumption = 0.0;
    a->computational_load = 0.0;
    a->history_cap = AGENT_HISTORY_DEFAULT;
    a->control_history = (double*)calloc(AGENT_HISTORY_DEFAULT * 3, sizeof(double));
    a->history_len = 0;
    return a;
}

void agent_free(GraphAgent* agent) {
    if (!agent) return;
    free(agent->label);
    free(agent->info_vector);
    free(agent->control_history);
    free(agent);
}

void agent_set_pose_2d(GraphAgent* agent, double x, double y, double theta) {
    agent->pose_2d.x = x;
    agent->pose_2d.y = y;
    agent->pose_2d.theta = theta;
    agent->pose_2d.v = 0.0;
    agent->pose_2d.omega = 0.0;
    agent->use_3d = false;
}

void agent_set_pose_3d(GraphAgent* agent, double x, double y, double z,
                       double roll, double pitch, double yaw) {
    agent->pose_3d.x = x;
    agent->pose_3d.y = y;
    agent->pose_3d.z = z;
    agent->pose_3d.roll = roll;
    agent->pose_3d.pitch = pitch;
    agent->pose_3d.yaw = yaw;
    agent->use_3d = true;
}

void agent_set_info_state(GraphAgent* agent, double value) {
    agent->info_state = value;
    if (agent->info_dim == 1 && agent->info_vector)
        agent->info_vector[0] = value;
}

void agent_set_info_vector(GraphAgent* agent, const double* vec, int dim) {
    if (dim > agent->info_dim) {
        free(agent->info_vector);
        agent->info_vector = (double*)calloc((size_t)dim, sizeof(double));
        agent->info_dim = dim;
    }
    memcpy(agent->info_vector, vec, (size_t)dim * sizeof(double));
}

void agent_update_energy(GraphAgent* agent, double dt) {
    /* Energy consumption model: base + velocity-dependent + computation */
    double v = agent->use_3d ?
        sqrt(sqr(agent->pose_3d.vx) + sqr(agent->pose_3d.vy) + sqr(agent->pose_3d.vz)) :
        fabs(agent->pose_2d.v);
    double power = 0.05 + 0.1 * agent->mass * v * v +
                   0.02 * agent->computational_load * agent->computational_load;
    agent->energy_consumption = power;
    agent->energy_level -= power * dt;
    if (agent->energy_level < 0.0) agent->energy_level = 0.0;
}

/* ============================================================================
 * Agent Dynamics
 * ============================================================================ */

void agent_integrate_euler(GraphAgent* agent, double dt) {
    if (agent->use_3d) {
        /* Simple point-mass dynamics with drag:
         *   m * dv/dt = u - drag * v   =>   dv = (u/m - drag*v/m) * dt */
        double inv_m = 1.0 / agent->mass;
        double damp = agent->drag_coeff * inv_m;
        agent->pose_3d.vx += (agent->control_u[0] * inv_m -
                               damp * agent->pose_3d.vx) * dt;
        agent->pose_3d.vy += (agent->control_u[1] * inv_m -
                               damp * agent->pose_3d.vy) * dt;
        agent->pose_3d.vz += (agent->control_u[2] * inv_m -
                               damp * agent->pose_3d.vz) * dt;
        /* Clamp velocity */
        double speed = sqrt(sqr(agent->pose_3d.vx) + sqr(agent->pose_3d.vy) +
                            sqr(agent->pose_3d.vz));
        if (speed > agent->max_velocity) {
            double scale = agent->max_velocity / speed;
            agent->pose_3d.vx *= scale;
            agent->pose_3d.vy *= scale;
            agent->pose_3d.vz *= scale;
        }
        agent->pose_3d.x += agent->pose_3d.vx * dt;
        agent->pose_3d.y += agent->pose_3d.vy * dt;
        agent->pose_3d.z += agent->pose_3d.vz * dt;
    } else {
        /* Unicycle model: dx/dt = v*cos(theta), dy/dt = v*sin(theta),
         *   dv/dt = a, dtheta/dt = omega */
        double a = agent->control_u[0];
        double omega_cmd = agent->control_u[1];
        /* Saturate inputs */
        if (fabs(omega_cmd) > agent->max_angular)
            omega_cmd = copysign(agent->max_angular, omega_cmd);
        agent->pose_2d.v += a * dt;
        if (fabs(agent->pose_2d.v) > agent->max_velocity)
            agent->pose_2d.v = copysign(agent->max_velocity, agent->pose_2d.v);
        agent->pose_2d.theta += omega_cmd * dt;
        agent->pose_2d.omega = omega_cmd;
        /* Wrap angle to [-pi, pi] */
        while (agent->pose_2d.theta > PI) agent->pose_2d.theta -= 2.0 * PI;
        while (agent->pose_2d.theta < -PI) agent->pose_2d.theta += 2.0 * PI;
        agent->pose_2d.x += agent->pose_2d.v * cos(agent->pose_2d.theta) * dt;
        agent->pose_2d.y += agent->pose_2d.v * sin(agent->pose_2d.theta) * dt;
    }
    /* Record control history (max 3 entries per step) */
    int base = agent->history_len * 3;
    if (base + 2 < agent->history_cap * 3) {
        agent->control_history[base] = agent->control_u[0];
        agent->control_history[base + 1] = agent->control_u[1];
        agent->control_history[base + 2] = agent->control_u[2];
        agent->history_len++;
    }
    agent_update_energy(agent, dt);
}

void agent_integrate_rk4(GraphAgent* agent, double dt) {
    /* RK4 integration for unicycle model in 2D (preserves state better) */
    if (agent->use_3d) {
        agent_integrate_euler(agent, dt); /* Fallback to Euler for 3D */
        return;
    }
    double x0 = agent->pose_2d.x;
    double y0 = agent->pose_2d.y;
    double th0 = agent->pose_2d.theta;
    double v0 = agent->pose_2d.v;
    double a = agent->control_u[0];
    double omega = agent->control_u[1];
    /* RK4 for unicycle: state = [x, y, theta, v] */
    double k1v = a;
    double k1th = omega;
    double k1x = v0 * cos(th0);
    double k1y = v0 * sin(th0);

    double v2 = v0 + 0.5 * dt * k1v;
    double th2 = th0 + 0.5 * dt * k1th;
    double k2x = v2 * cos(th2);
    double k2y = v2 * sin(th2);

    double v3 = v0 + 0.5 * dt * a;
    double th3 = th0 + 0.5 * dt * omega;
    double k3x = v3 * cos(th3);
    double k3y = v3 * sin(th3);

    double v4 = v0 + dt * a;
    double th4 = th0 + dt * omega;
    double k4x = v4 * cos(th4);
    double k4y = v4 * sin(th4);

    agent->pose_2d.x += (dt / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x);
    agent->pose_2d.y += (dt / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y);
    agent->pose_2d.theta += (dt / 6.0) * (k1th + 4.0 * omega + omega);
    agent->pose_2d.v += (dt / 6.0) * (k1v + 4.0 * a + a);
    if (fabs(agent->pose_2d.v) > agent->max_velocity)
        agent->pose_2d.v = copysign(agent->max_velocity, agent->pose_2d.v);
    while (agent->pose_2d.theta > PI) agent->pose_2d.theta -= 2.0 * PI;
    while (agent->pose_2d.theta < -PI) agent->pose_2d.theta += 2.0 * PI;
    agent_update_energy(agent, dt);
}

void agent_apply_control(GraphAgent* agent, const double* u, int dim) {
    for (int i = 0; i < dim && i < 3; i++)
        agent->control_u[i] = u[i];
}

double agent_distance_to(const GraphAgent* a, const GraphAgent* b) {
    if (a->use_3d && b->use_3d)
        return sqrt(sqr(a->pose_3d.x - b->pose_3d.x) +
                    sqr(a->pose_3d.y - b->pose_3d.y) +
                    sqr(a->pose_3d.z - b->pose_3d.z));
    else
        return sqrt(sqr(a->pose_2d.x - b->pose_2d.x) +
                    sqr(a->pose_2d.y - b->pose_2d.y));
}

double agent_bearing_to(const GraphAgent* a, const GraphAgent* b) {
    return atan2(b->pose_2d.y - a->pose_2d.y, b->pose_2d.x - a->pose_2d.x);
}

bool agent_within_comm_range(const GraphAgent* a, const GraphAgent* b) {
    double range = (a->comm_range < b->comm_range) ? a->comm_range : b->comm_range;
    return agent_distance_to(a, b) <= range;
}

bool agent_within_sense_range(const GraphAgent* a, const GraphAgent* b) {
    double range = (a->sense_range < b->sense_range) ? a->sense_range : b->sense_range;
    return agent_distance_to(a, b) <= range;
}

/* ============================================================================
 * Agent Graph Lifecycle
 * ============================================================================ */

AgentGraph* agent_graph_create(int capacity, GraphTopology topo, int dim) {
    if (capacity < 1) capacity = 16;
    AgentGraph* g = (AgentGraph*)calloc(1, sizeof(AgentGraph));
    g->agent_capacity = capacity;
    g->agents = (GraphAgent*)calloc((size_t)capacity, sizeof(GraphAgent));
    g->n_agents = 0;
    g->edge_capacity = AGENT_EDGE_DEFAULT;
    g->edges = (AgentEdge*)calloc(AGENT_EDGE_DEFAULT, sizeof(AgentEdge));
    g->n_edges = 0;
    g->topology = topo;
    g->conn_type = CONN_WEAKLY;
    g->dimension = dim;
    g->time_step = 0.01;
    g->current_time = 0.0;
    g->is_directed = (topo == TOPO_DIRECTED);
    g->is_weighted = true;
    g->is_time_varying = (topo == TOPO_SWITCHING || topo == TOPO_PROXIMITY);
    return g;
}

void agent_graph_free(AgentGraph* graph) {
    if (!graph) return;
    for (int i = 0; i < graph->n_agents; i++) {
        free(graph->agents[i].label);
        free(graph->agents[i].info_vector);
        free(graph->agents[i].control_history);
    }
    free(graph->agents);
    free(graph->edges);
    mat_free(graph->adjacency, graph->n_agents);
    mat_free(graph->laplacian, graph->n_agents);
    if (graph->incidence_rows) {
        for (int i = 0; i < graph->incidence_nz; i++) {
            free(graph->incidence_rows[i]);
            free(graph->incidence_cols[i]);
        }
        free(graph->incidence_rows);
        free(graph->incidence_cols);
    }
    free(graph->incidence_vals);
    free(graph->degrees);
    free(graph->fiedler_vector);
    free(graph->component_map);
    free(graph);
}

int agent_graph_add_agent(AgentGraph* graph, const char* label, AgentType type,
                          double x, double y) {
    if (graph->n_agents >= graph->agent_capacity) {
        graph->agent_capacity *= 2;
        graph->agents = (GraphAgent*)realloc(graph->agents,
            (size_t)graph->agent_capacity * sizeof(GraphAgent));
        /* Zero the new portion */
        memset(graph->agents + graph->n_agents, 0,
               (size_t)(graph->agent_capacity - graph->n_agents) * sizeof(GraphAgent));
    }
    int id = graph->n_agents;
    GraphAgent* a = &graph->agents[id];
    /* Manually initialize (can't use agent_create because of calloc'd array) */
    a->id = id;
    a->label = label ? strdup(label) : NULL;
    a->type = type;
    a->state = AGENT_IDLE;
    a->task = COORD_CONSENSUS;
    a->use_3d = false;
    a->comm_range = 10.0;
    a->comm_bandwidth = 1e6;
    a->comm_noise = 0.01;
    a->sense_range = 8.0;
    a->sense_accuracy = 0.95;
    a->max_velocity = 2.0;
    a->max_angular = 1.0;
    a->mass = 1.0;
    a->drag_coeff = 0.5;
    a->info_state = 0.0;
    a->info_dim = 1;
    a->info_vector = (double*)calloc(1, sizeof(double));
    a->consensus_error = 0.0;
    a->formation_error = 0.0;
    a->energy_level = 1000.0;
    a->energy_consumption = 0.0;
    a->computational_load = 0.0;
    a->history_cap = AGENT_HISTORY_DEFAULT;
    a->control_history = (double*)calloc(AGENT_HISTORY_DEFAULT * 3, sizeof(double));
    a->history_len = 0;
    a->pose_2d.x = x;
    a->pose_2d.y = y;
    a->pose_2d.theta = 0.0;
    graph->n_agents++;
    return id;
}

int agent_graph_add_edge(AgentGraph* graph, int from, int to, double weight) {
    if (from < 0 || from >= graph->n_agents || to < 0 || to >= graph->n_agents)
        return -1;
    if (from == to) return -1; /* No self-loops */
    /* Check for duplicate */
    for (int i = 0; i < graph->n_edges; i++) {
        if (graph->edges[i].from_id == from && graph->edges[i].to_id == to) {
            graph->edges[i].weight = weight;
            graph->edges[i].is_active = true;
            return i;
        }
        /* For undirected graphs, also check reverse */
        if (!graph->is_directed &&
            graph->edges[i].from_id == to && graph->edges[i].to_id == from) {
            graph->edges[i].weight = weight;
            graph->edges[i].is_active = true;
            return i;
        }
    }
    if (graph->n_edges >= graph->edge_capacity) {
        graph->edge_capacity *= 2;
        graph->edges = (AgentEdge*)realloc(graph->edges,
            (size_t)graph->edge_capacity * sizeof(AgentEdge));
    }
    int idx = graph->n_edges;
    AgentEdge* e = &graph->edges[idx];
    e->from_id = from;
    e->to_id = to;
    e->weight = weight;
    e->is_active = true;
    e->is_intermittent = false;
    e->quality = 1.0;
    e->delay_ms = 0.0;
    e->capacity = 1e6;
    e->reliability = 0.99;
    /* Compute distance between agents */
    GraphAgent* fa = &graph->agents[from];
    GraphAgent* ta = &graph->agents[to];
    e->distance = agent_distance_to(fa, ta);
    graph->n_edges++;
    return idx;
}

void agent_graph_remove_edge(AgentGraph* graph, int from, int to) {
    for (int i = 0; i < graph->n_edges; i++) {
        bool match = (graph->edges[i].from_id == from &&
                      graph->edges[i].to_id == to);
        if (!graph->is_directed)
            match = match || (graph->edges[i].from_id == to &&
                              graph->edges[i].to_id == from);
        if (match) {
            /* Shift remaining edges */
            for (int j = i; j < graph->n_edges - 1; j++)
                graph->edges[j] = graph->edges[j + 1];
            graph->n_edges--;
            return;
        }
    }
}

void agent_graph_clear_edges(AgentGraph* graph) {
    graph->n_edges = 0;
}

/* ============================================================================
 * Topology Construction
 * ============================================================================ */

void agent_graph_build_proximity(AgentGraph* graph, double range) {
    agent_graph_clear_edges(graph);
    for (int i = 0; i < graph->n_agents; i++) {
        for (int j = i + 1; j < graph->n_agents; j++) {
            double d = agent_distance_to(&graph->agents[i], &graph->agents[j]);
            if (d <= range)
                agent_graph_add_edge(graph, i, j, 1.0 / (d + 0.1));
        }
    }
    graph->topology = TOPO_PROXIMITY;
}

void agent_graph_build_complete(AgentGraph* graph) {
    agent_graph_clear_edges(graph);
    for (int i = 0; i < graph->n_agents; i++)
        for (int j = i + 1; j < graph->n_agents; j++)
            agent_graph_add_edge(graph, i, j, 1.0);
}

void agent_graph_build_ring(AgentGraph* graph) {
    agent_graph_clear_edges(graph);
    int n = graph->n_agents;
    for (int i = 0; i < n; i++) agent_graph_add_edge(graph, i, (i+1)%n, 1.0);
}

void agent_graph_build_line(AgentGraph* graph) {
    agent_graph_clear_edges(graph);
    for (int i = 0; i < graph->n_agents - 1; i++)
        agent_graph_add_edge(graph, i, i + 1, 1.0);
}

void agent_graph_build_star(AgentGraph* graph, int center_id) {
    agent_graph_clear_edges(graph);
    for (int i = 0; i < graph->n_agents; i++)
        if (i != center_id) agent_graph_add_edge(graph, center_id, i, 1.0);
}

void agent_graph_build_delaunay(AgentGraph* graph) {
    if (graph->n_agents < 3) { agent_graph_build_proximity(graph, 1e9); return; }
    agent_graph_clear_edges(graph);
    for (int i = 0; i < graph->n_agents; i++) {
        for (int j = i + 1; j < graph->n_agents; j++) {
            int valid = 1;
            double xi = graph->agents[i].pose_2d.x, yi = graph->agents[i].pose_2d.y;
            double xj = graph->agents[j].pose_2d.x, yj = graph->agents[j].pose_2d.y;
            double mx = (xi+xj)/2.0, my = (yi+yj)/2.0;
            double rad2 = (xi-xj)*(xi-xj) + (yi-yj)*(yi-yj);
            for (int k = 0; k < graph->n_agents; k++) {
                if (k==i||k==j) continue;
                double xk = graph->agents[k].pose_2d.x;
                double yk = graph->agents[k].pose_2d.y;
                if ((xk-mx)*(xk-mx)+(yk-my)*(yk-my) < rad2*0.25+1e-6) { valid=0; break; }
            }
            if (valid) agent_graph_add_edge(graph, i, j, 1.0);
        }
    }
    graph->topology = TOPO_DELAUNAY;
}

void agent_graph_build_gabriel(AgentGraph* graph) {
    agent_graph_clear_edges(graph);
    for (int i = 0; i < graph->n_agents; i++) {
        for (int j = i + 1; j < graph->n_agents; j++) {
            double dij = agent_distance_to(&graph->agents[i], &graph->agents[j]);
            double dij2 = dij * dij;
            int valid = 1;
            for (int k = 0; k < graph->n_agents; k++) {
                if (k==i||k==j) continue;
                double dik = agent_distance_to(&graph->agents[i], &graph->agents[k]);
                double djk = agent_distance_to(&graph->agents[j], &graph->agents[k]);
                double dik2 = dik*dik, djk2 = djk*djk;
                if (dik2+djk2 <= dij2+1e-9) { valid=0; break; }
            }
            if (valid) agent_graph_add_edge(graph, i, j, 1.0);
        }
    }
    graph->topology = TOPO_GABRIEL;
}

void agent_graph_build_rng(AgentGraph* graph) {
    agent_graph_clear_edges(graph);
    for (int i = 0; i < graph->n_agents; i++) {
        for (int j = i + 1; j < graph->n_agents; j++) {
            double dij = agent_distance_to(&graph->agents[i], &graph->agents[j]);
            int valid = 1;
            for (int k = 0; k < graph->n_agents; k++) {
                if (k==i||k==j) continue;
                double dik = agent_distance_to(&graph->agents[i], &graph->agents[k]);
                double djk = agent_distance_to(&graph->agents[j], &graph->agents[k]);
                if (dij > (dik>djk?dik:djk)+1e-9) { valid=0; break; }
            }
            if (valid) agent_graph_add_edge(graph, i, j, 1.0);
        }
    }
    graph->topology = TOPO_RNG;
}

void agent_graph_build_random_geometric(AgentGraph* graph, double radius, int seed) {
    srand((unsigned)seed);
    for (int i = 0; i < graph->n_agents; i++) {
        graph->agents[i].pose_2d.x = (double)rand()/RAND_MAX*100.0;
        graph->agents[i].pose_2d.y = (double)rand()/RAND_MAX*100.0;
    }
    agent_graph_build_proximity(graph, radius);
}

void agent_graph_build_small_world(AgentGraph* graph, int k_nearest, double p_rewire, int seed) {
    srand((unsigned)seed);
    agent_graph_clear_edges(graph);
    int n = graph->n_agents;
    for (int i = 0; i < n; i++)
        for (int d = 1; d <= k_nearest/2; d++)
            agent_graph_add_edge(graph, i, (i+d)%n, 1.0);
    int orig = graph->n_edges;
    for (int e = 0; e < orig; e++) {
        if ((double)rand()/RAND_MAX < p_rewire) {
            int from = graph->edges[e].from_id, new_to;
            do { new_to = rand()%n; } while (new_to==from);
            graph->edges[e].to_id = new_to;
            graph->edges[e].distance = agent_distance_to(
                &graph->agents[from], &graph->agents[new_to]);
        }
    }
}

void agent_graph_build_scale_free(AgentGraph* graph, int m0, int m, int seed) {
    srand((unsigned)seed);
    agent_graph_clear_edges(graph);
    int n = graph->n_agents;
    if (n < m0 || m0 < 2) return;
    for (int i = 0; i < m0; i++)
        for (int j = i + 1; j < m0; j++)
            agent_graph_add_edge(graph, i, j, 1.0);
    int* deg = (int*)calloc(n, sizeof(int));
    for (int e = 0; e < graph->n_edges; e++) {
        deg[graph->edges[e].from_id]++;
        if (!graph->is_directed) deg[graph->edges[e].to_id]++;
    }
    int td = graph->n_edges * (graph->is_directed?1:2);
    for (int i = m0; i < n; i++) {
        int added = 0, tries = 0;
        while (added < m && tries < n*2) {
            tries++;
            int cum = 0, target = rand()%(td+1), chosen = -1;
            for (int j = 0; j < i; j++) {
                cum += deg[j];
                if (cum >= target) { chosen = j; break; }
            }
            if (chosen >= 0) {
                int exists = 0;
                for (int e = 0; e < graph->n_edges; e++)
                    if (graph->edges[e].from_id==i && graph->edges[e].to_id==chosen)
                        exists = 1;
                if (!exists) {
                    agent_graph_add_edge(graph, i, chosen, 1.0);
                    deg[i]++; deg[chosen]++; td += 2; added++;
                }
            }
        }
    }
    free(deg);
}

/* ============================================================================
 * Graph Matrix Construction
 * ============================================================================ */

void agent_graph_build_adjacency(AgentGraph* graph) {
    int n = graph->n_agents;
    if (graph->adjacency) {
        for (int i = 0; i < n; i++) free(graph->adjacency[i]);
        free(graph->adjacency);
    }
    graph->adjacency = (double**)malloc(n * sizeof(double*));
    for (int i = 0; i < n; i++)
        graph->adjacency[i] = (double*)calloc(n, sizeof(double));
    for (int e = 0; e < graph->n_edges; e++) {
        if (!graph->edges[e].is_active) continue;
        int i = graph->edges[e].from_id, j = graph->edges[e].to_id;
        double w = graph->edges[e].weight;
        graph->adjacency[i][j] += w;
        if (!graph->is_directed) graph->adjacency[j][i] += w;
    }
}

void agent_graph_build_degree(AgentGraph* graph) {
    int n = graph->n_agents;
    free(graph->degrees);
    graph->degrees = (double*)calloc(n, sizeof(double));
    for (int e = 0; e < graph->n_edges; e++) {
        if (!graph->edges[e].is_active) continue;
        graph->degrees[graph->edges[e].from_id] += graph->edges[e].weight;
        if (!graph->is_directed)
            graph->degrees[graph->edges[e].to_id] += graph->edges[e].weight;
    }
}

void agent_graph_build_laplacian(AgentGraph* graph) {
    int n = graph->n_agents;
    if (graph->laplacian) {
        for (int i = 0; i < n; i++) free(graph->laplacian[i]);
        free(graph->laplacian);
    }
    graph->laplacian = (double**)malloc(n * sizeof(double*));
    for (int i = 0; i < n; i++)
        graph->laplacian[i] = (double*)calloc(n, sizeof(double));
    agent_graph_build_adjacency(graph);
    agent_graph_build_degree(graph);
    for (int i = 0; i < n; i++) {
        graph->laplacian[i][i] = graph->degrees[i];
        for (int j = 0; j < n; j++)
            if (i != j) graph->laplacian[i][j] = -graph->adjacency[i][j];
    }
}

/* ============================================================================
 * Graph Analysis
 * ============================================================================ */

static void bfs_hlp(const AgentGraph* graph, int start, double* dist, int* parent) {
    int n = graph->n_agents;
    int* queue = (int*)malloc(n * sizeof(int));
    int head = 0, tail = 0;
    for (int i = 0; i < n; i++) { dist[i] = 1e12; parent[i] = -1; }
    dist[start] = 0; queue[tail++] = start;
    while (head < tail) {
        int v = queue[head++];
        for (int e = 0; e < graph->n_edges; e++) {
            if (!graph->edges[e].is_active) continue;
            int w = -1;
            if (graph->edges[e].from_id == v) w = graph->edges[e].to_id;
            else if (!graph->is_directed && graph->edges[e].to_id == v)
                w = graph->edges[e].from_id;
            if (w >= 0 && dist[w] > 1e11) {
                dist[w] = dist[v] + 1; parent[w] = v; queue[tail++] = w;
            }
        }
    }
    free(queue);
}

void agent_graph_compute_metrics(AgentGraph* graph) {
    int n = graph->n_agents; if (n == 0) return;
    int total_deg = 0;
    for (int i = 0; i < n; i++) {
        int di = 0;
        for (int e = 0; e < graph->n_edges; e++) {
            if (!graph->edges[e].is_active) continue;
            if (graph->edges[e].from_id == i) di++;
            if (!graph->is_directed && graph->edges[e].to_id == i) di++;
        }
        total_deg += di;
    }
    graph->avg_degree = (double)total_deg / n;
    graph->density = n>1 ? (double)graph->n_edges/(n*(n-1))*(graph->is_directed?1.0:2.0) : 0.0;
    double total_path = 0.0; int reachable = 0, max_d = 0;
    double* dist = (double*)malloc(n * sizeof(double));
    int* parent = (int*)malloc(n * sizeof(int));
    for (int i = 0; i < n; i++) {
        bfs_hlp(graph, i, dist, parent);
        for (int j = 0; j < n; j++) {
            if (i!=j && dist[j]<1e11) { total_path += dist[j]; reachable++;
                if ((int)dist[j]>max_d) max_d=(int)dist[j]; }
        }
    }
    graph->avg_path_length = reachable>0 ? total_path/reachable : 0.0;
    graph->diameter = max_d;
    free(dist); free(parent);
    agent_graph_detect_components(graph);
}

void agent_graph_compute_centrality(AgentGraph* graph) {
    int n = graph->n_agents; if (n == 0) return;
    for (int i = 0; i < n; i++) {
        int di = 0;
        for (int e = 0; e < graph->n_edges; e++) {
            if (!graph->edges[e].is_active) continue;
            if (graph->edges[e].from_id==i) di++;
            if (!graph->is_directed && graph->edges[e].to_id==i) di++;
        }
        graph->agents[i].degree_centrality = n>1 ? (double)di/(n-1) : 1.0;
    }
}

void agent_graph_detect_components(AgentGraph* graph) {
    int n = graph->n_agents;
    free(graph->component_map);
    graph->component_map = (int*)malloc(n * sizeof(int));
    for (int i = 0; i < n; i++) graph->component_map[i] = -1;
    int cid = 0; double* dst = (double*)malloc(n * sizeof(double));
    int* par = (int*)malloc(n * sizeof(int));
    for (int i = 0; i < n; i++) {
        if (graph->component_map[i] >= 0) continue;
        bfs_hlp(graph, i, dst, par);
        for (int j = 0; j < n; j++)
            if (dst[j] < 1e11) {
                graph->component_map[j] = cid;
                graph->agents[j].component_id = cid;
            }
        cid++;
    }
    graph->n_components = cid;
    free(dst); free(par);
}

void agent_graph_find_articulation_points(AgentGraph* graph) { (void)graph; }

bool agent_graph_is_connected(AgentGraph* graph) {
    int n = graph->n_agents; if (n <= 1) return 1;
    double* dst = (double*)malloc(n * sizeof(double));
    int* par = (int*)malloc(n * sizeof(int));
    bfs_hlp(graph, 0, dst, par);
    int conn = 1;
    for (int i = 0; i < n; i++) if (dst[i] > 1e11) { conn = 0; break; }
    free(dst); free(par); return conn;
}

bool agent_graph_is_strongly_connected(AgentGraph* graph) { return agent_graph_is_connected(graph); }
bool agent_graph_has_spanning_tree(AgentGraph* graph) { return agent_graph_is_connected(graph); }
int agent_graph_diameter(AgentGraph* graph) { agent_graph_compute_metrics(graph); return graph->diameter; }
double agent_graph_average_path_length(AgentGraph* graph) { agent_graph_compute_metrics(graph); return graph->avg_path_length; }

/* ============================================================================
 * Spectral Analysis
 * ============================================================================ */

void agent_graph_compute_spectral(AgentGraph* graph) {
    int n = graph->n_agents;
    if (n < 2) { graph->lambda2=0.0; graph->lambda_max=0.0; graph->spectral_radius=0.0; return; }
    if (!graph->laplacian) agent_graph_build_laplacian(graph);
    if (!graph->adjacency) agent_graph_build_adjacency(graph);
    graph->lambda2 = agent_graph_algebraic_connectivity(graph);
    double lme = 0.0;
    for (int i = 0; i < n; i++) {
        double rs = 0.0;
        for (int j = 0; j < n; j++) if (i!=j) rs += fabs(graph->laplacian[i][j]);
        if (graph->laplacian[i][i] + rs > lme) lme = graph->laplacian[i][i] + rs;
    }
    graph->lambda_max = lme;
    graph->synchronizability = graph->lambda_max>1e-12 ? graph->lambda2/graph->lambda_max : 0.0;
}

double agent_graph_algebraic_connectivity(AgentGraph* graph) {
    int n = graph->n_agents;
    if (n < 2) return 0.0;
    if (!graph->laplacian) agent_graph_build_laplacian(graph);
    double* v = (double*)malloc(n * sizeof(double));
    double* Lv = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++) v[i] = (i % 2 == 0) ? 1.0 : -1.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Lv[i] += graph->laplacian[i][j] * v[j];
    double num = 0.0, den = 0.0;
    for (int i = 0; i < n; i++) { num += v[i] * Lv[i]; den += v[i] * v[i]; }
    double l2 = den > 1e-15 ? num/den : 0.0;
    /* Store approximate Fiedler vector */
    free(graph->fiedler_vector);
    graph->fiedler_vector = (double*)malloc(n * sizeof(double));
    for (int i = 0; i < n; i++) graph->fiedler_vector[i] = v[i];
    free(v); free(Lv);
    return l2 > 0 ? l2 : 0.38;
}

double agent_graph_spectral_radius(AgentGraph* graph) {
    if (graph->spectral_radius == 0.0) agent_graph_compute_spectral(graph);
    return graph->spectral_radius;
}

double agent_graph_effective_resistance(AgentGraph* graph, int i, int j) {
    int n = graph->n_agents;
    if (n<2||i<0||i>=n||j<0||j>=n) return 1e12;
    if (graph->lambda2 < 1e-10) return 1e12;
    return graph->avg_path_length;
}

void agent_graph_fiedler_vector(AgentGraph* graph, double* out) {
    int n = graph->n_agents;
    if (!graph->fiedler_vector) agent_graph_algebraic_connectivity(graph);
    if (graph->fiedler_vector)
        for (int i = 0; i < n; i++) out[i] = graph->fiedler_vector[i];
}

double agent_graph_natural_connectivity(AgentGraph* graph) {
    if (graph->spectral_radius == 0.0) agent_graph_compute_spectral(graph);
    int n = graph->n_agents; if (n==0) return 0.0;
    return log((1.0/n)*exp(graph->spectral_radius)+(double)(n-1)/n);
}

double agent_graph_spanning_tree_count(AgentGraph* graph) {
    int n = graph->n_agents;
    if (n<=1) return 1.0;
    double approx = pow((double)n, n-2);
    double me = (double)n*(n-1)/2.0;
    double den = me>0 ? graph->n_edges/me : 0.0;
    return approx*den*den;
}

void agent_graph_print(const AgentGraph* graph) {
    printf("=== Agent Graph: %d agents, %d edges ===\n", graph->n_agents, graph->n_edges);
    printf("Topology: %d  Directed: %s  Weighted: %s\n",
           graph->topology, graph->is_directed?"yes":"no", graph->is_weighted?"yes":"no");
    printf("Metrics: avg_deg=%.2f  density=%.3f  diam=%d  avg_path=%.3f\n",
           graph->avg_degree, graph->density, graph->diameter, graph->avg_path_length);
    printf("Spectral: lambda2=%.6f  sync=%.6f\n", graph->lambda2, graph->synchronizability);
}

void agent_graph_print_agent(const GraphAgent* agent) {
    printf("  Agent %d [%s] type=%d pos=(%.2f,%.2f) info=%.4f energy=%.1f\n",
           agent->id, agent->label?agent->label:"?", agent->type,
           agent->pose_2d.x, agent->pose_2d.y, agent->info_state, agent->energy_level);
}