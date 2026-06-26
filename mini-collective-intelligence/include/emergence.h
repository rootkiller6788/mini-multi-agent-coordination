/*
 * emergence.h - Emergence, Self-Organization, and Complex Systems
 *
 * L2 Core Concepts: emergence, self-organized criticality,
 * pattern formation, synchronization
 *
 * L4 Theorems: Reynolds flocking rules, Kuramoto synchronization
 * threshold, Turing instability
 *
 * Reference: Camazine et al. (2001) "Self-Organization in
 * Biological Systems", Princeton Univ. Press
 *
 * Courses: MIT 6.883, Stanford CS348C, Berkeley CS287, CMU 15-494,
 *          Cambridge Complex Systems, Oxford CS, ETH 263-5800
 */

#ifndef EMERGENCE_H
#define EMERGENCE_H

#include "collective_intelligence.h"

/* Boids Model (Reynolds, 1987) */
typedef struct {
    double  separation_weight, alignment_weight, cohesion_weight;
    double  perception_radius, separation_radius;
    double  max_speed, max_force, damping;
    int     boundary_type;
    double  world_width, world_height;
} BoidsConfig;

typedef struct {
    CIAgent** boids;
    int       n_boids;
    BoidsConfig config;
    double    order_parameter;
    double    centroid_x, centroid_y;
    double    avg_neighbors;
} BoidsFlock;

BoidsConfig boids_config_default(void);
BoidsFlock* boids_flock_create(int n, double width, double height);
void boids_flock_step(BoidsFlock* flock);
double boids_order_parameter(const BoidsFlock* flock);
void boids_separation(const BoidsFlock* flock, int idx, double* fx, double* fy);
void boids_alignment(const BoidsFlock* flock, int idx, double* fx, double* fy);
void boids_cohesion(const BoidsFlock* flock, int idx, double* fx, double* fy);
void boids_flock_free(BoidsFlock* flock);

/* Cellular Automaton */
typedef struct {
    int*    grid;
    int*    next_grid;
    int     width, height;
    int     generation;
    char*   rule_name;
    int*    birth_counts;
    int*    survival_counts;
    int     n_birth, n_survival;
} CellularAutomaton;

CellularAutomaton* ca_create(int width, int height, const char* rule);
void ca_set_cell(CellularAutomaton* ca, int x, int y, int state);
int ca_get_cell(const CellularAutomaton* ca, int x, int y);
int ca_count_neighbors(const CellularAutomaton* ca, int x, int y);
void ca_step(CellularAutomaton* ca);
int ca_population(const CellularAutomaton* ca);
double ca_entropy(const CellularAutomaton* ca);
CellularAutomaton* ca_game_of_life(int width, int height);
CellularAutomaton* ca_brians_brain(int width, int height);
CellularAutomaton* ca_wireworld(int width, int height);
void ca_place_glider(CellularAutomaton* ca, int x, int y);
void ca_place_glider_gun(CellularAutomaton* ca, int x, int y);
void ca_print(const CellularAutomaton* ca);
void ca_free(CellularAutomaton* ca);

/* Kuramoto Model (L8) */
typedef struct {
    double* phases;
    double* frequencies;
    int     n_oscillators;
    double  coupling;
    double  order_r;
    double  order_psi;
    double  t;
} KuramotoModel;

KuramotoModel* kuramoto_create(int n, double coupling);
void kuramoto_set_frequencies_lorentzian(KuramotoModel* km, double gamma);
void kuramoto_set_frequencies_gaussian(KuramotoModel* km, double mean, double std);
void kuramoto_set_frequencies_uniform(KuramotoModel* km, double lo, double hi);
void kuramoto_step(KuramotoModel* km, double dt);
double kuramoto_order_parameter(const KuramotoModel* km);
double kuramoto_critical_coupling(double freq_variance, int n);
int kuramoto_is_synchronized(const KuramotoModel* km);
void kuramoto_free(KuramotoModel* km);

/* Reaction-Diffusion (Turing/Gray-Scott) */
typedef struct {
    double* u, *v;
    double* u_next, *v_next;
    int     width, height;
    double  Du, Dv, feed_rate, kill_rate;
    double  dt, dx;
    int     step_count;
} ReactionDiffusion;

ReactionDiffusion* rd_grayscott_create(int w, int h, double Du, double Dv,
    double F, double k);
void rd_random_init(ReactionDiffusion* rd, double noise_level);
void rd_seed_init(ReactionDiffusion* rd, int cx, int cy, double radius);
void rd_step(ReactionDiffusion* rd);
double rd_laplacian_5pt(const double* field, int x, int y, int w, int h, double dx);
double rd_laplacian_9pt(const double* field, int x, int y, int w, int h, double dx);
int rd_has_patterns(const ReactionDiffusion* rd);
void rd_free(ReactionDiffusion* rd);

/* Sandpile (Bak-Tang-Wiesenfeld, 1987) */
typedef struct {
    int*    grid;
    int     width, height;
    int     threshold;
    long    total_grains;
    long    total_topplings;
    long    current_avalanche;
    int     avalanche_sizes[1000];
    int     n_avalanches;
} Sandpile;

Sandpile* sandpile_create(int width, int height);
void sandpile_add_random_grain(Sandpile* sp);
int sandpile_add_grain(Sandpile* sp, int x, int y);
int sandpile_avalanche(Sandpile* sp);
double sandpile_power_law_exponent(const Sandpile* sp);
void sandpile_free(Sandpile* sp);

#endif /* EMERGENCE_H */
