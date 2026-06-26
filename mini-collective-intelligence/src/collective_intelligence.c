/*
 * collective_intelligence.c - Core Implementations for Collective Intelligence
 *
 * Implements fundamental data structures: agents, swarms, environments,
 * communication graphs, stigmergy, wisdom of crowds, information cascades,
 * and emergence metrics.
 *
 * Knowledge coverage: L1 Definitions, L2 Core Concepts, L3 Mathematical Structures
 *
 * Reference:
 *   Bonabeau, Dorigo, Theraulaz (1999) "Swarm Intelligence"
 *   Surowiecki (2004) "The Wisdom of Crowds"
 *   Wooldridge (2009) "An Introduction to MultiAgent Systems"
 */

#include "collective_intelligence.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* =========================================================================
 * Random Number Generator (L3: stochastic modeling basis)
 * ========================================================================= */

static unsigned int ci_rand_seed = 12345;

void ci_rand_init(unsigned int seed) {
    ci_rand_seed = seed;
    srand(seed);
}

/* Linear Congruential Generator: X_{n+1} = (a*X_n + c) mod m */
static unsigned int ci_rand_next(void) {
    ci_rand_seed = ci_rand_seed * 1103515245u + 12345u;
    return ci_rand_seed;
}

double ci_rand_uniform(double lo, double hi) {
    double r = (double)(ci_rand_next() & 0x7FFFFFFF) / 2147483648.0;
    return lo + r * (hi - lo);
}

/* Box-Muller transform: generate N(mean, std^2) from two uniforms */
double ci_rand_gaussian(double mean, double std) {
    double u1 = ci_rand_uniform(0.0, 1.0);
    double u2 = ci_rand_uniform(0.0, 1.0);
    if (u1 < 1e-10) u1 = 1e-10;
    double z = sqrt(-2.0 * log(u1)) * cos(2.0 * CI_PI * u2);
    return mean + std * z;
}

/* =========================================================================
 * Agent Implementation (L1: Agent is the atomic unit of collective intelligence)
 *
 * An agent has: position in solution space, velocity vector,
 * personal best memory, and fitness evaluation.
 * ========================================================================= */

CIAgent* ci_agent_create(int id, int dimension) {
    CIAgent* agent = (CIAgent*)malloc(sizeof(CIAgent));
    if (!agent) return NULL;
    agent->id = id;
    agent->dimension = dimension;
    agent->position = (double*)calloc(dimension, sizeof(double));
    agent->velocity = (double*)calloc(dimension, sizeof(double));
    agent->best_position = (double*)calloc(dimension, sizeof(double));
    agent->fitness = 1e308;
    agent->best_fitness = 1e308;
    agent->active = 1;
    return agent;
}

void ci_agent_random_init(CIAgent* agent, double lower, double upper) {
    if (!agent || !agent->position || !agent->velocity) return;
    double range = upper - lower;
    for (int d = 0; d < agent->dimension; d++) {
        agent->position[d] = ci_rand_uniform(lower, upper);
        agent->velocity[d] = ci_rand_uniform(-0.1 * range, 0.1 * range);
        agent->best_position[d] = agent->position[d];
    }
    agent->fitness = 1e308;
    agent->best_fitness = 1e308;
}

void ci_agent_evaluate(CIAgent* agent, FitnessFunction f) {
    if (!agent || !f) return;
    agent->fitness = f(agent->position, agent->dimension);
}

void ci_agent_update_best(CIAgent* agent) {
    if (!agent) return;
    if (agent->fitness < agent->best_fitness) {
        agent->best_fitness = agent->fitness;
        memcpy(agent->best_position, agent->position,
               agent->dimension * sizeof(double));
    }
}

CIAgent* ci_agent_clone(const CIAgent* src) {
    if (!src) return NULL;
    CIAgent* clone = ci_agent_create(src->id, src->dimension);
    if (!clone) return NULL;
    memcpy(clone->position, src->position, src->dimension * sizeof(double));
    memcpy(clone->velocity, src->velocity, src->dimension * sizeof(double));
    memcpy(clone->best_position, src->best_position, src->dimension * sizeof(double));
    clone->fitness = src->fitness;
    clone->best_fitness = src->best_fitness;
    clone->active = src->active;
    return clone;
}

void ci_agent_print(const CIAgent* agent) {
    if (!agent) { printf("Agent: NULL\n"); return; }
    printf("Agent %d [dim=%d, active=%d]: fit=%.6e best=%.6e\n",
           agent->id, agent->dimension, agent->active,
           agent->fitness, agent->best_fitness);
    printf("  pos: [");
    for (int d = 0; d < agent->dimension && d < 5; d++)
        printf("%.3f%s", agent->position[d], d+1 < agent->dimension ? "," : "");
    if (agent->dimension > 5) printf(",...");
    printf("]\n");
}

void ci_agent_free(CIAgent* agent) {
    if (!agent) return;
    free(agent->position);
    free(agent->velocity);
    free(agent->best_position);
    free(agent);
}

/* =========================================================================
 * Swarm Implementation (L1: Swarm is a collection of agents with global state)
 *
 * Key property: swarm behavior is superadditive - the collective is
 * more than the sum of individual agent behaviors.
 * ========================================================================= */

CISwarm* ci_swarm_create(int population_size, int dimension, const char* name) {
    CISwarm* swarm = (CISwarm*)malloc(sizeof(CISwarm));
    if (!swarm) return NULL;
    swarm->population_size = population_size;
    swarm->dimension = dimension;
    swarm->agents = (CIAgent*)malloc(population_size * sizeof(CIAgent));
    if (!swarm->agents) { free(swarm); return NULL; }
    for (int i = 0; i < population_size; i++) {
        CIAgent* a = &swarm->agents[i];
        a->id = i;
        a->dimension = dimension;
        a->position = (double*)calloc(dimension, sizeof(double));
        a->velocity = (double*)calloc(dimension, sizeof(double));
        a->best_position = (double*)calloc(dimension, sizeof(double));
        a->fitness = 1e308;
        a->best_fitness = 1e308;
        a->active = 1;
    }
    swarm->global_best = (double*)calloc(dimension, sizeof(double));
    swarm->global_best_fitness = 1e308;
    swarm->fitness_history = NULL;
    swarm->history_len = 0;
    swarm->history_cap = 0;
    swarm->iteration = 0;
    swarm->name = name ? strdup(name) : NULL;
    return swarm;
}

void ci_swarm_random_init(CISwarm* swarm, double lower, double upper) {
    if (!swarm) return;
    for (int i = 0; i < swarm->population_size; i++)
        ci_agent_random_init(&swarm->agents[i], lower, upper);
}

void ci_swarm_evaluate(CISwarm* swarm, FitnessFunction f) {
    if (!swarm || !f) return;
    for (int i = 0; i < swarm->population_size; i++)
        if (swarm->agents[i].active)
            ci_agent_evaluate(&swarm->agents[i], f);
}

void ci_swarm_update_global_best(CISwarm* swarm) {
    if (!swarm) return;
    int updated = 0;
    for (int i = 0; i < swarm->population_size; i++) {
        CIAgent* a = &swarm->agents[i];
        if (a->active && a->fitness < swarm->global_best_fitness) {
            swarm->global_best_fitness = a->fitness;
            memcpy(swarm->global_best, a->position,
                   swarm->dimension * sizeof(double));
            updated = 1;
        }
    }
    if (updated) ci_swarm_record_history(swarm);
}

void ci_swarm_record_history(CISwarm* swarm) {
    if (!swarm) return;
    if (!swarm->fitness_history) {
        swarm->history_cap = 100;
        swarm->fitness_history = (double*)malloc(
            swarm->history_cap * sizeof(double));
        if (!swarm->fitness_history) return;
    }
    if (swarm->history_len >= swarm->history_cap) {
        swarm->history_cap *= 2;
        swarm->fitness_history = (double*)realloc(swarm->fitness_history,
            swarm->history_cap * sizeof(double));
        if (!swarm->fitness_history) return;
    }
    swarm->fitness_history[swarm->history_len++] = swarm->global_best_fitness;
}

double ci_swarm_diversity(const CISwarm* swarm) {
    if (!swarm || swarm->population_size < 2) return 0.0;
    double total = 0.0;
    int count = 0;
    for (int i = 0; i < swarm->population_size; i++) {
        if (!swarm->agents[i].active) continue;
        for (int j = i+1; j < swarm->population_size; j++) {
            if (!swarm->agents[j].active) continue;
            double dist = 0.0;
            for (int d = 0; d < swarm->dimension; d++) {
                double diff = swarm->agents[i].position[d]
                            - swarm->agents[j].position[d];
                dist += diff * diff;
            }
            total += sqrt(dist);
            count++;
        }
    }
    return count > 0 ? total / count : 0.0;
}

double ci_swarm_avg_fitness(const CISwarm* swarm) {
    if (!swarm) return 0.0;
    double sum = 0.0;
    int count = 0;
    for (int i = 0; i < swarm->population_size; i++)
        if (swarm->agents[i].active) { sum += swarm->agents[i].fitness; count++; }
    return count > 0 ? sum / count : 1e308;
}

double ci_swarm_best_fitness(const CISwarm* swarm) {
    return swarm ? swarm->global_best_fitness : 1e308;
}

void ci_swarm_print_summary(const CISwarm* swarm) {
    if (!swarm) { printf("Swarm: NULL\n"); return; }
    printf("Swarm '%s': pop=%d dim=%d iter=%d best=%.8e avg=%.6e div=%.6f\n",
           swarm->name ? swarm->name : "unnamed",
           swarm->population_size, swarm->dimension, swarm->iteration,
           ci_swarm_best_fitness(swarm),
           ci_swarm_avg_fitness(swarm),
           ci_swarm_diversity(swarm));
}

void ci_swarm_free(CISwarm* swarm) {
    if (!swarm) return;
    for (int i = 0; i < swarm->population_size; i++) {
        free(swarm->agents[i].position);
        free(swarm->agents[i].velocity);
        free(swarm->agents[i].best_position);
    }
    free(swarm->agents);
    free(swarm->global_best);
    free(swarm->fitness_history);
    free(swarm->name);
    free(swarm);
}

/* =========================================================================
 * Environment Implementation (L1-L2: Shared environment for stigmergic
 * coordination. Agents modify environment; environment guides agents.)
 * ========================================================================= */

CIEnvironment* ci_env_create(int dimension, int field_size,
                              double lower, double upper) {
    CIEnvironment* env = (CIEnvironment*)malloc(sizeof(CIEnvironment));
    if (!env) return NULL;
    env->dimension = dimension;
    env->field_size = field_size;
    env->lower_bound = lower;
    env->upper_bound = upper;
    env->decay_rate = 0.01;
    env->diffusion_rate = 0.1;
    int total_cells = 1;
    for (int d = 0; d < dimension; d++) total_cells *= field_size;
    env->field = (double*)calloc(total_cells, sizeof(double));
    if (!env->field) { free(env); return NULL; }
    return env;
}

void ci_env_evaporate(CIEnvironment* env) {
    if (!env || !env->field) return;
    int total = 1;
    for (int d = 0; d < env->dimension; d++) total *= env->field_size;
    double factor = 1.0 - env->decay_rate;
    for (int i = 0; i < total; i++) {
        env->field[i] *= factor;
        if (env->field[i] < 1e-10) env->field[i] = 0.0;
    }
}

void ci_env_diffuse(CIEnvironment* env) {
    if (!env || !env->field || env->dimension != 1) return;
    double* buf = (double*)calloc(env->field_size, sizeof(double));
    if (!buf) return;
    double a = env->diffusion_rate;
    for (int i = 1; i < env->field_size-1; i++)
        buf[i] = env->field[i] + a*(env->field[i-1] - 2.0*env->field[i] + env->field[i+1]);
    memcpy(env->field, buf, env->field_size * sizeof(double));
    free(buf);
}

void ci_env_deposit(CIEnvironment* env, const double* position, double amount) {
    if (!env || !env->field || !position) return;
    double range = env->upper_bound - env->lower_bound;
    int idx = (int)((position[0] - env->lower_bound) / range * env->field_size);
    if (idx < 0) idx = 0;
    if (idx >= env->field_size) idx = env->field_size - 1;
    env->field[idx] += amount;
}

double ci_env_sense(const CIEnvironment* env, const double* position) {
    if (!env || !env->field || !position) return 0.0;
    double range = env->upper_bound - env->lower_bound;
    int idx = (int)((position[0] - env->lower_bound) / range * env->field_size);
    if (idx < 0) idx = 0;
    if (idx >= env->field_size) idx = env->field_size - 1;
    return env->field[idx];
}

void ci_env_free(CIEnvironment* env) {
    if (!env) return;
    free(env->field);
    free(env);
}

/* =========================================================================
 * Fitness Landscape (L2: Wright 1932, Kauffman 1993 NK-model)
 *
 * The fitness landscape metaphor: a mapping from solution space to fitness.
 * Key properties: ruggedness, deceptiveness, neutrality, separability.
 * ========================================================================= */

CIFitnessLandscape* ci_landscape_create(FitnessFunction f, int dim,
                                         double lower, double upper,
                                         const char* name) {
    CIFitnessLandscape* fl = (CIFitnessLandscape*)malloc(sizeof(CIFitnessLandscape));
    if (!fl) return NULL;
    fl->f = f;
    fl->dimension = dim;
    fl->lower = lower;
    fl->upper = upper;
    fl->evaluations = 0;
    fl->name = name ? strdup(name) : NULL;
    return fl;
}

double ci_landscape_evaluate(CIFitnessLandscape* landscape, const double* pos) {
    if (!landscape || !landscape->f || !pos) return 1e308;
    landscape->evaluations++;
    return landscape->f(pos, landscape->dimension);
}

int ci_landscape_evaluations(const CIFitnessLandscape* landscape) {
    return landscape ? landscape->evaluations : 0;
}

void ci_landscape_free(CIFitnessLandscape* landscape) {
    if (!landscape) return;
    free(landscape->name);
    free(landscape);
}

/* =========================================================================
 * Communication Graph (L2: Topologies determine information flow)
 *
 * Topology types:
 *   FULL: all-to-all, fast convergence, premature consensus risk
 *   RING: k-neighbors, preserves diversity, slower convergence
 *   VON_NEUMANN: 2D grid, balanced
 *   SMALL_WORLD: Watts-Strogatz, high clustering + short paths
 *   SCALE_FREE: Barabasi-Albert, hub-based
 *
 * Graph properties: algebraic connectivity governs consensus speed.
 * ========================================================================= */

CIGraph* ci_graph_create(int size, CITopologyType type) {
    CIGraph* g = (CIGraph*)malloc(sizeof(CIGraph));
    if (!g) return NULL;
    g->size = size;
    g->type = type;
    g->ring_neighbors = 2;
    g->rewire_prob = 0.1;
    g->is_directed = 0;
    g->is_connected = 0;
    g->adjacency = (int**)malloc(size * sizeof(int*));
    g->weights = (double**)malloc(size * sizeof(double*));
    if (!g->adjacency || !g->weights) {
        free(g->adjacency); free(g->weights); free(g); return NULL;
    }
    for (int i = 0; i < size; i++) {
        g->adjacency[i] = (int*)calloc(size, sizeof(int));
        g->weights[i] = (double*)calloc(size, sizeof(double));
        if (!g->adjacency[i] || !g->weights[i]) {
            for (int j = 0; j <= i; j++) {
                free(g->adjacency[j]); free(g->weights[j]);
            }
            free(g->adjacency); free(g->weights); free(g); return NULL;
        }
    }

    switch (type) {
    case CI_TOPOLOGY_FULL:
        for (int i = 0; i < size; i++)
            for (int j = 0; j < size; j++)
                if (i != j) { g->adjacency[i][j] = 1; g->weights[i][j] = 1.0; }
        g->is_connected = 1;
        break;
    case CI_TOPOLOGY_RING:
        for (int i = 0; i < size; i++)
            for (int k = 1; k <= g->ring_neighbors && k <= size/2; k++) {
                int j1 = (i + k) % size, j2 = (i - k + size) % size;
                g->adjacency[i][j1] = 1; g->weights[i][j1] = 1.0;
                g->adjacency[i][j2] = 1; g->weights[i][j2] = 1.0;
            }
        g->is_connected = (g->ring_neighbors > 0);
        break;
    case CI_TOPOLOGY_VON_NEUMANN: {
        int side = (int)sqrt(size);
        if (side * side != size) side = (int)sqrt(size) + 1;
        for (int i = 0; i < size; i++) {
            int r = i / side, c = i % side;
            int nb[4][2] = {{r-1,c},{r+1,c},{r,c-1},{r,c+1}};
            for (int k = 0; k < 4; k++) {
                int nr = nb[k][0], nc = nb[k][1];
                if (nr >= 0 && nr < side && nc >= 0 && nc < side) {
                    int j = nr * side + nc;
                    if (j < size) { g->adjacency[i][j] = 1; g->weights[i][j] = 1.0; }
                }
            }
        }
        g->is_connected = 1;
        break;
    }
    case CI_TOPOLOGY_RANDOM:
        for (int i = 0; i < size; i++)
            for (int j = i+1; j < size; j++)
                if (ci_rand_uniform(0,1) < 0.3) {
                    g->adjacency[i][j] = g->adjacency[j][i] = 1;
                    g->weights[i][j] = g->weights[j][i] = 1.0;
                }
        g->is_connected = ci_graph_is_connected(g);
        break;
    case CI_TOPOLOGY_SMALL_WORLD: {
        int k = 2;
        for (int i = 0; i < size; i++)
            for (int dk = 1; dk <= k; dk++) {
                int j = (i + dk) % size;
                g->adjacency[i][j] = g->adjacency[j][i] = 1;
                g->weights[i][j] = g->weights[j][i] = 1.0;
            }
        for (int i = 0; i < size; i++)
            for (int dk = 1; dk <= k; dk++)
                if (ci_rand_uniform(0,1) < g->rewire_prob) {
                    int old_j = (i + dk) % size;
                    int new_j = (int)(ci_rand_uniform(0,1) * size);
                    if (new_j != i && new_j != old_j) {
                        g->adjacency[i][old_j] = g->adjacency[old_j][i] = 0;
                        g->weights[i][old_j] = g->weights[old_j][i] = 0.0;
                        g->adjacency[i][new_j] = g->adjacency[new_j][i] = 1;
                        g->weights[i][new_j] = g->weights[new_j][i] = 1.0;
                    }
                }
        g->is_connected = ci_graph_is_connected(g);
        break;
    }
    case CI_TOPOLOGY_SCALE_FREE: {
        int m0 = (size < 3) ? size : 3;
        int m = (m0 < 2) ? m0 : 2;
        for (int i = 0; i < m0; i++)
            for (int j = i+1; j < m0; j++) {
                g->adjacency[i][j] = g->adjacency[j][i] = 1;
                g->weights[i][j] = g->weights[j][i] = 1.0;
            }
        int* deg = (int*)calloc(size, sizeof(int));
        int total_deg = 0;
        for (int i = 0; i < m0; i++) {
            for (int j = 0; j < m0; j++) deg[i] += g->adjacency[i][j];
            total_deg += deg[i];
        }
        for (int i = m0; i < size; i++) {
            int added = 0;
            while (added < m && added < i) {
                for (int j = 0; j < i && added < m; j++) {
                    if (g->adjacency[i][j]) continue;
                    double prob = total_deg > 0 ? (double)deg[j]/total_deg : 0.1;
                    if (ci_rand_uniform(0,1) < prob) {
                        g->adjacency[i][j] = g->adjacency[j][i] = 1;
                        g->weights[i][j] = g->weights[j][i] = 1.0;
                        deg[i]++; deg[j]++; total_deg += 2; added++;
                    }
                }
            }
        }
        free(deg);
        g->is_connected = ci_graph_is_connected(g);
        break;
    }
    default: break;
    }
    return g;
}

CIGraph* ci_graph_create_small_world(int size, int neighbors, double rewire_prob) {
    CIGraph* g = ci_graph_create(size, CI_TOPOLOGY_SMALL_WORLD);
    if (g) { g->ring_neighbors = neighbors; g->rewire_prob = rewire_prob; }
    return g;
}

CIGraph* ci_graph_create_scale_free(int size, int initial_nodes, int edges_per_node) {
    (void)initial_nodes;
    (void)edges_per_node;
    return ci_graph_create(size, CI_TOPOLOGY_SCALE_FREE);
}

int ci_graph_is_connected(const CIGraph* graph) {
    if (!graph || graph->size == 0) return 0;
    int* visited = (int*)calloc(graph->size, sizeof(int));
    int* queue = (int*)malloc(graph->size * sizeof(int));
    if (!visited || !queue) { free(visited); free(queue); return 0; }
    int front = 0, back = 0;
    visited[0] = 1; queue[back++] = 0;
    while (front < back) {
        int v = queue[front++];
        for (int j = 0; j < graph->size; j++)
            if (graph->adjacency[v][j] && !visited[j]) {
                visited[j] = 1; queue[back++] = j;
            }
    }
    int connected = 1;
    for (int i = 0; i < graph->size; i++)
        if (!visited[i]) { connected = 0; break; }
    free(visited); free(queue);
    return connected;
}

double** ci_graph_laplacian(const CIGraph* graph) {
    if (!graph) return NULL;
    int n = graph->size;
    double** L = (double**)malloc(n * sizeof(double*));
    if (!L) return NULL;
    for (int i = 0; i < n; i++) {
        L[i] = (double*)calloc(n, sizeof(double));
        if (!L[i]) { for (int j=0; j<i; j++) free(L[j]); free(L); return NULL; }
    }
    for (int i = 0; i < n; i++) {
        double deg = 0.0;
        for (int j = 0; j < n; j++)
            if (graph->adjacency[i][j]) { L[i][j] = -1.0; deg += 1.0; }
        L[i][i] = deg;
    }
    return L;
}

double ci_graph_algebraic_connectivity(const CIGraph* graph) {
    if (!graph || graph->size < 2) return 0.0;
    int n = graph->size;
    double* v = (double*)malloc(n * sizeof(double));
    if (!v) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < n; i++) {
        v[i] = ci_rand_uniform(-1, 1);
        sum += v[i];
    }
    double mean = sum / n;
    for (int i = 0; i < n; i++) v[i] -= mean;

    for (int iter = 0; iter < 50; iter++) {
        double* Lv = (double*)calloc(n, sizeof(double));
        if (!Lv) break;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (graph->adjacency[i][j])
                    Lv[i] += (v[i] - v[j]);
        double norm = 0.0;
        for (int i = 0; i < n; i++) norm += Lv[i]*Lv[i];
        if (norm < 1e-15) { free(Lv); break; }
        norm = sqrt(norm);
        for (int i = 0; i < n; i++) v[i] = Lv[i] / norm;
        double s = 0.0;
        for (int i = 0; i < n; i++) s += v[i];
        mean = s / n;
        for (int i = 0; i < n; i++) v[i] -= mean;
        free(Lv);
    }
    double num = 0.0, den = 0.0;
    for (int i = 0; i < n; i++) {
        den += v[i]*v[i];
        for (int j = 0; j < n; j++)
            if (graph->adjacency[i][j]) {
                double diff = v[i]-v[j];
                num += diff*diff;
            }
    }
    free(v);
    return den > 1e-15 ? num / (2.0 * den) : 0.0;
}

void ci_graph_degree_distribution(const CIGraph* graph, int* dist, int max_degree) {
    if (!graph || !dist) return;
    for (int i = 0; i <= max_degree; i++) dist[i] = 0;
    for (int i = 0; i < graph->size; i++) {
        int deg = 0;
        for (int j = 0; j < graph->size; j++)
            if (graph->adjacency[i][j]) deg++;
        if (deg <= max_degree) dist[deg]++;
    }
}

double ci_graph_avg_path_length(const CIGraph* graph) {
    if (!graph || graph->size < 2) return 0.0;
    int n = graph->size;
    double** d = (double**)malloc(n * sizeof(double*));
    for (int i = 0; i < n; i++) {
        d[i] = (double*)malloc(n * sizeof(double));
        for (int j = 0; j < n; j++)
            d[i][j] = (i==j) ? 0.0 : (graph->adjacency[i][j] ? 1.0 : 1e9);
    }
    for (int k = 0; k < n; k++)
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (d[i][k] + d[k][j] < d[i][j])
                    d[i][j] = d[i][k] + d[k][j];
    double total = 0.0;
    int count = 0;
    for (int i = 0; i < n; i++)
        for (int j = i+1; j < n; j++)
            if (d[i][j] < 1e8) { total += d[i][j]; count++; }
    for (int i = 0; i < n; i++) free(d[i]);
    free(d);
    return count > 0 ? total / count : 0.0;
}

double ci_graph_clustering_coefficient(const CIGraph* graph) {
    if (!graph || graph->size < 3) return 0.0;
    double total_cc = 0.0;
    int n = graph->size;
    for (int i = 0; i < n; i++) {
        int* neighbors = (int*)malloc(n * sizeof(int));
        int ndeg = 0;
        for (int j = 0; j < n; j++)
            if (graph->adjacency[i][j]) neighbors[ndeg++] = j;
        if (ndeg < 2) { free(neighbors); continue; }
        int links = 0;
        for (int a = 0; a < ndeg; a++)
            for (int b = a+1; b < ndeg; b++)
                if (graph->adjacency[neighbors[a]][neighbors[b]]) links++;
        total_cc += (double)links / (ndeg*(ndeg-1)/2.0);
        free(neighbors);
    }
    return total_cc / n;
}

void ci_graph_free(CIGraph* graph) {
    if (!graph) return;
    for (int i = 0; i < graph->size; i++) {
        free(graph->adjacency[i]);
        free(graph->weights[i]);
    }
    free(graph->adjacency);
    free(graph->weights);
    free(graph);
}

/* =========================================================================
 * Wisdom of Crowds (L2: Surowiecki 2004)
 *
 * Conditions for crowd wisdom: diversity, independence, decentralization,
 * aggregation. Under these conditions, crowd average outperforms average
 * individual. Mathematical basis: Var(crowd_avg) = sigma^2/n.
 * ========================================================================= */

CIWisdomOfCrowds* ci_wisdom_create(const double* estimates, int n) {
    if (!estimates || n <= 0) return NULL;
    CIWisdomOfCrowds* woc = (CIWisdomOfCrowds*)malloc(sizeof(CIWisdomOfCrowds));
    if (!woc) return NULL;
    woc->n_individuals = n;
    woc->individual_estimates = (double*)malloc(n * sizeof(double));
    woc->individual_confidences = (double*)malloc(n * sizeof(double));
    if (!woc->individual_estimates || !woc->individual_confidences) {
        free(woc->individual_estimates); free(woc->individual_confidences);
        free(woc); return NULL;
    }
    memcpy(woc->individual_estimates, estimates, n * sizeof(double));
    for (int i = 0; i < n; i++) woc->individual_confidences[i] = 1.0;
    woc->true_value = 0.0;
    woc->crowd_average = 0.0;
    woc->weighted_average = 0.0;
    woc->median_estimate = 0.0;
    woc->crowd_error = 0.0;
    woc->avg_individual_error = 0.0;
    woc->diversity_index = 0.0;
    return woc;
}

void ci_wisdom_set_truth(CIWisdomOfCrowds* woc, double truth) {
    if (woc) woc->true_value = truth;
}

static int cmp_double_asc(const void* a, const void* b) {
    double da = *(const double*)a, db = *(const double*)b;
    return (da > db) - (da < db);
}

void ci_wisdom_compute(CIWisdomOfCrowds* woc) {
    if (!woc || woc->n_individuals == 0) return;
    int n = woc->n_individuals;
    double sum = 0.0, wsum = 0.0, wtotal = 0.0;
    for (int i = 0; i < n; i++) {
        sum += woc->individual_estimates[i];
        wsum += woc->individual_estimates[i] * woc->individual_confidences[i];
        wtotal += woc->individual_confidences[i];
    }
    woc->crowd_average = sum / n;
    woc->weighted_average = wtotal > 0 ? wsum / wtotal : woc->crowd_average;

    double* sorted = (double*)malloc(n * sizeof(double));
    if (sorted) {
        memcpy(sorted, woc->individual_estimates, n * sizeof(double));
        qsort(sorted, n, sizeof(double), cmp_double_asc);
        woc->median_estimate = (n % 2 == 0)
            ? (sorted[n/2-1] + sorted[n/2]) / 2.0 : sorted[n/2];
        free(sorted);
    }
    woc->crowd_error = fabs(woc->crowd_average - woc->true_value);
    double ind_err = 0.0;
    for (int i = 0; i < n; i++)
        ind_err += fabs(woc->individual_estimates[i] - woc->true_value);
    woc->avg_individual_error = ind_err / n;
}

int ci_wisdom_crowd_beats_average(const CIWisdomOfCrowds* woc) {
    return (woc && woc->crowd_error < woc->avg_individual_error) ? 1 : 0;
}

double ci_wisdom_diversity(const CIWisdomOfCrowds* woc) {
    if (!woc || woc->n_individuals == 0) return 0.0;
    int n = woc->n_individuals;
    double min_v = woc->individual_estimates[0], max_v = woc->individual_estimates[0];
    for (int i = 1; i < n; i++) {
        if (woc->individual_estimates[i] < min_v) min_v = woc->individual_estimates[i];
        if (woc->individual_estimates[i] > max_v) max_v = woc->individual_estimates[i];
    }
    if (max_v - min_v < 1e-10) return 0.0;
    int bins = n < 10 ? 5 : 10;
    int* counts = (int*)calloc(bins, sizeof(int));
    if (!counts) return 0.0;
    for (int i = 0; i < n; i++) {
        int b = (int)((woc->individual_estimates[i]-min_v)/(max_v-min_v) * bins);
        if (b >= bins) b = bins-1;
        if (b < 0) b = 0;
        counts[b]++;
    }
    double entropy = 0.0;
    for (int i = 0; i < bins; i++)
        if (counts[i] > 0) {
            double p = (double)counts[i] / n;
            entropy -= p * log(p);
        }
    free(counts);
    return entropy;
}

void ci_wisdom_free(CIWisdomOfCrowds* woc) {
    if (!woc) return;
    free(woc->individual_estimates);
    free(woc->individual_confidences);
    free(woc);
}

/* =========================================================================
 * Information Cascade (L2: Bikhchandani, Hirshleifer, Welch 1992)
 *
 * Agents decide sequentially, observing public history. Rational agents
 * may ignore their private signal, creating an information cascade.
 * Cascades can be wrong (reverse cascades) and are fragile.
 * ========================================================================= */

CIInformationCascade* ci_cascade_create(int n_agents, double signal_accuracy) {
    CIInformationCascade* ic = (CIInformationCascade*)malloc(
        sizeof(CIInformationCascade));
    if (!ic) return NULL;
    ic->n_agents = n_agents;
    ic->signal_accuracy = signal_accuracy;
    ic->private_signals = (int*)malloc(n_agents * sizeof(int));
    ic->public_decisions = (int*)malloc(n_agents * sizeof(int));
    if (!ic->private_signals || !ic->public_decisions) {
        free(ic->private_signals); free(ic->public_decisions); free(ic); return NULL;
    }
    ic->cascade_started = -1;
    ic->cascade_correct = 0;
    ic->n_follow_crowd = 0;
    ic->n_ignore_signal = 0;
    return ic;
}

void ci_cascade_simulate(CIInformationCascade* cascade) {
    if (!cascade) return;
    int n = cascade->n_agents;
    double p = cascade->signal_accuracy;
    int true_state = 1;
    for (int i = 0; i < n; i++)
        cascade->private_signals[i] =
            (ci_rand_uniform(0,1) < p) ? true_state : (1-true_state);

    int n_adopt = 0, n_reject = 0;
    for (int i = 0; i < n; i++) {
        double l_adopt = pow(p, n_adopt) * pow(1-p, n_reject);
        double l_reject = pow(1-p, n_adopt) * pow(p, n_reject);
        double priv_l_adopt = (cascade->private_signals[i] == 1) ? p : (1-p);
        double priv_l_reject = (cascade->private_signals[i] != 1) ? p : (1-p);
        double post_adopt = l_adopt * priv_l_adopt;
        double post_reject = l_reject * priv_l_reject;

        int decision;
        if (fabs(post_adopt - post_reject) < 1e-10)
            decision = cascade->private_signals[i];
        else
            decision = (post_adopt > post_reject) ? 1 : 0;

        cascade->public_decisions[i] = decision;
        if (decision != cascade->private_signals[i]) {
            cascade->n_ignore_signal++;
            if (cascade->cascade_started < 0)
                cascade->cascade_started = i;
        }
        if (decision == 1) n_adopt++; else n_reject++;
    }
    cascade->n_follow_crowd = cascade->n_ignore_signal;
    cascade->cascade_correct = (cascade->public_decisions[n-1] == true_state);
}

double ci_cascade_correct_probability(const CIInformationCascade* cascade) {
    return (cascade && cascade->cascade_correct) ? 1.0 : 0.0;
}

void ci_cascade_print(const CIInformationCascade* cascade) {
    if (!cascade) return;
    printf("Information Cascade: n=%d, signal_acc=%.2f\n",
           cascade->n_agents, cascade->signal_accuracy);
    printf("  cascade_start=%d, correct=%s, ignored_signal=%d/%d (%.1f%%)\n",
           cascade->cascade_started,
           cascade->cascade_correct ? "yes" : "no",
           cascade->n_ignore_signal, cascade->n_agents,
           100.0 * cascade->n_ignore_signal / cascade->n_agents);
}

void ci_cascade_free(CIInformationCascade* cascade) {
    if (!cascade) return;
    free(cascade->private_signals);
    free(cascade->public_decisions);
    free(cascade);
}

/* =========================================================================
 * Stigmergy (L2: Grasse 1959 - indirect coordination through environment)
 *
 * Pheromone-based stigmergy: agents deposit pheromone on paths; pheromone
 * evaporates over time; agents are attracted to higher pheromone
 * concentrations. This is the core mechanism behind Ant Colony Optimization.
 * ========================================================================= */

CIStigmergy* ci_stigmergy_create(int n_nodes, double evaporation,
                                  double deposit, double alpha, double beta) {
    CIStigmergy* stig = (CIStigmergy*)malloc(sizeof(CIStigmergy));
    if (!stig) return NULL;
    stig->n_nodes = n_nodes;
    stig->evaporation = evaporation;
    stig->deposit_amount = deposit;
    stig->alpha = alpha;
    stig->beta = beta;
    stig->initial_level = 1.0 / n_nodes;
    stig->pheromone = (double**)malloc(n_nodes * sizeof(double*));
    stig->heuristic = (double**)malloc(n_nodes * sizeof(double*));
    if (!stig->pheromone || !stig->heuristic) {
        free(stig->pheromone); free(stig->heuristic); free(stig); return NULL;
    }
    for (int i = 0; i < n_nodes; i++) {
        stig->pheromone[i] = (double*)malloc(n_nodes * sizeof(double));
        stig->heuristic[i] = (double*)malloc(n_nodes * sizeof(double));
        if (!stig->pheromone[i] || !stig->heuristic[i]) {
            for (int j = 0; j <= i; j++) {
                free(stig->pheromone[j]); free(stig->heuristic[j]);
            }
            free(stig->pheromone); free(stig->heuristic); free(stig); return NULL;
        }
        for (int j = 0; j < n_nodes; j++) {
            stig->pheromone[i][j] = stig->initial_level;
            stig->heuristic[i][j] = 1.0;
        }
    }
    return stig;
}

void ci_stigmergy_evaporate(CIStigmergy* stig) {
    if (!stig) return;
    int n = stig->n_nodes;
    double factor = 1.0 - stig->evaporation;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            stig->pheromone[i][j] *= factor;
            if (stig->pheromone[i][j] < 1e-15)
                stig->pheromone[i][j] = stig->initial_level * 0.01;
        }
}

void ci_stigmergy_deposit_path(CIStigmergy* stig, const int* path, int path_len,
                                double quality) {
    if (!stig || !path || path_len < 2) return;
    double deposit = stig->deposit_amount * quality;
    for (int k = 0; k < path_len - 1; k++) {
        int i = path[k], j = path[k+1];
        stig->pheromone[i][j] += deposit;
        stig->pheromone[j][i] += deposit;
    }
}

double ci_stigmergy_transition_prob(const CIStigmergy* stig, int i, int j,
                                     const int* visited, int visited_len) {
    if (!stig) return 0.0;
    for (int k = 0; k < visited_len; k++)
        if (visited[k] == j) return 0.0;
    double tau = pow(stig->pheromone[i][j], stig->alpha);
    double eta = pow(stig->heuristic[i][j], stig->beta);
    double num = tau * eta;
    double den = 0.0;
    for (int k = 0; k < stig->n_nodes; k++) {
        int seen = 0;
        for (int v = 0; v < visited_len; v++)
            if (visited[v] == k) { seen = 1; break; }
        if (!seen) {
            den += pow(stig->pheromone[i][k], stig->alpha)
                 * pow(stig->heuristic[i][k], stig->beta);
        }
    }
    return den > 0 ? num / den : 0.0;
}

void ci_stigmergy_free(CIStigmergy* stig) {
    if (!stig) return;
    for (int i = 0; i < stig->n_nodes; i++) {
        free(stig->pheromone[i]);
        free(stig->heuristic[i]);
    }
    free(stig->pheromone);
    free(stig->heuristic);
    free(stig);
}

/* =========================================================================
 * Emergence Metrics (L2: Quantifying emergent behavior)
 *
 * Emergence index E in [0,1]:
 *   0 = completely reducible to parts (additive)
 *   1 = strongly emergent (irreducible to parts)
 * ========================================================================= */

CIEmergenceMetrics* ci_emergence_compute(const int* micro_states, int n_micro,
                                          const int* macro_states, int n_macro) {
    CIEmergenceMetrics* em = (CIEmergenceMetrics*)malloc(
        sizeof(CIEmergenceMetrics));
    if (!em) return NULL;
    em->n_micro_states = n_micro;
    em->n_macro_states = n_macro;

    double micro_mean = 0.0, macro_mean = 0.0;
    for (int i = 0; i < n_micro; i++) micro_mean += micro_states[i];
    micro_mean /= n_micro;
    for (int i = 0; i < n_macro; i++) macro_mean += macro_states[i];
    macro_mean /= n_macro;

    double micro_var = 0.0, macro_var = 0.0;
    for (int i = 0; i < n_micro; i++) {
        double d = micro_states[i] - micro_mean; micro_var += d*d;
    }
    micro_var /= n_micro;
    for (int i = 0; i < n_macro; i++) {
        double d = macro_states[i] - macro_mean; macro_var += d*d;
    }
    macro_var /= n_macro;

    double micro_sd = sqrt(micro_var > 0 ? micro_var : 1e-10);
    double macro_sd = sqrt(macro_var > 0 ? macro_var : 1e-10);
    em->emergence_index = 1.0 - micro_sd / (macro_sd + 1e-10);
    if (em->emergence_index < 0.0) em->emergence_index = 0.0;
    if (em->emergence_index > 1.0) em->emergence_index = 1.0;
    em->mutual_information = (micro_var > 0 && macro_var > 0)
        ? em->emergence_index : 0.0;
    em->synergy = macro_var - micro_var;
    if (em->synergy < 0.0) em->synergy = 0.0;
    em->complexity = log((double)(n_macro > 0 ? n_macro : 1)) / log(2.0);
    em->integration = em->mutual_information;
    return em;
}

int ci_emergence_is_strong(const CIEmergenceMetrics* em) {
    return (em && em->emergence_index > 0.7) ? 1 : 0;
}

void ci_emergence_print(const CIEmergenceMetrics* em) {
    if (!em) return;
    printf("Emergence: index=%.4f [%s] MI=%.4f synergy=%.4f comp=%.4f int=%.4f\n",
           em->emergence_index,
           em->emergence_index > 0.7 ? "STRONG" :
           em->emergence_index > 0.3 ? "WEAK" : "REDUCIBLE",
           em->mutual_information, em->synergy,
           em->complexity, em->integration);
}

void ci_emergence_free(CIEmergenceMetrics* em) { free(em); }

/* =========================================================================
 * Collective IQ (Woolley et al., 2010)
 *
 * Empirical finding: group intelligence is not strongly correlated with
 * average or maximum individual IQ. Instead, it correlates with:
 *   - Social sensitivity (Reading the Mind in the Eyes test)
 *   - Conversational turn-taking equality
 *   - Proportion of females in the group
 * ========================================================================= */

CICollectiveIQ* ci_collective_iq_create(int n_members, int n_female, int n_male,
                                         double avg_iq, double social_sensitivity,
                                         double turn_taking) {
    CICollectiveIQ* ciq = (CICollectiveIQ*)malloc(sizeof(CICollectiveIQ));
    if (!ciq) return NULL;
    ciq->n_members = n_members;
    ciq->n_female = n_female;
    ciq->n_male = n_male;
    ciq->avg_individual_iq = avg_iq;
    ciq->social_sensitivity = social_sensitivity;
    ciq->turn_taking_equality = turn_taking;
    ciq->collective_iq = 0.0;
    ciq->synergy_factor = 0.0;
    return ciq;
}

double ci_collective_iq_estimate(const CICollectiveIQ* c_iq) {
    if (!c_iq || c_iq->n_members == 0) return 0.0;
    double female_ratio = (double)c_iq->n_female / c_iq->n_members;
    double c_factor = 0.3 * c_iq->social_sensitivity
                    + 0.3 * c_iq->turn_taking_equality
                    + 0.2 * female_ratio
                    + 0.2 * (c_iq->avg_individual_iq / 100.0);
    return c_factor;
}

void ci_collective_iq_free(CICollectiveIQ* c_iq) { free(c_iq); }
