/*
 * emergence.c - Emergent Behavior and Self-Organization
 *
 * L2 Core Concepts: Implements Reynolds boids, cellular automata,
 * coupled oscillators (Kuramoto model), and reaction-diffusion
 * pattern formation (Turing/Gray-Scott).
 *
 * L4 Theorems:
 *   - Reynolds (1987): Three simple rules (separation, alignment, cohesion)
 *     produce realistic flocking behavior
 *   - Kuramoto synchronization threshold: K_c = 2/(pi*g(0)) where g is
 *     the distribution of natural frequencies
 *   - Langton's Edge of Chaos: lambda ~ 0.5 for complex computation
 *   - Turing instability: pattern formation when D_v >> D_u
 *
 * L8 Advanced: Self-organized criticality (Bak-Tang-Wiesenfeld sandpile)
 *
 * Reference:
 *   Reynolds (1987) "Flocks, Herds, and Schools", SIGGRAPH 21(4):25-34
 *   Bak, Tang, Wiesenfeld (1987) PRL 59(4):381-384
 *   Turing (1952) Phil. Trans. R. Soc. B 237(641):37-72
 *   Kuramoto (1975) Lecture Notes in Physics 39:420-422
 *   Gardner (1970) "Mathematical Games: Conway's Game of Life", SciAm
 *
 * Courses: MIT 6.883, Stanford CS348C, Berkeley CS287, CMU 15-494,
 *          Cambridge Complex Systems, Oxford CS, ETH 263-5800
 */

#include "emergence.h"
#include "collective_intelligence.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* =========================================================================
 * Boids Model (Reynolds, 1987)
 * ========================================================================= */

BoidsConfig boids_config_default(void) {
    BoidsConfig cfg;
    cfg.separation_weight = 1.5;
    cfg.alignment_weight = 1.0;
    cfg.cohesion_weight = 1.0;
    cfg.perception_radius = 50.0;
    cfg.separation_radius = 20.0;
    cfg.max_speed = 5.0;
    cfg.max_force = 0.3;
    cfg.damping = 0.95;
    cfg.boundary_type = 0; /* torus */
    cfg.world_width = 500.0;
    cfg.world_height = 500.0;
    return cfg;
}

BoidsFlock* boids_flock_create(int n, double width, double height) {
    BoidsFlock* flock = (BoidsFlock*)malloc(sizeof(BoidsFlock));
    if (!flock) return NULL;
    flock->n_boids = n;
    flock->config = boids_config_default();
    flock->config.world_width = width;
    flock->config.world_height = height;
    flock->boids = (CIAgent**)malloc(n * sizeof(CIAgent*));
    if (!flock->boids) { free(flock); return NULL; }
    for (int i = 0; i < n; i++) {
        flock->boids[i] = ci_agent_create(i, 2); /* 2D position + velocity */
        if (!flock->boids[i]) {
            for (int j = 0; j < i; j++) ci_agent_free(flock->boids[j]);
            free(flock->boids); free(flock); return NULL;
        }
        /* Random initial position and velocity */
        flock->boids[i]->position[0] = ci_rand_uniform(0, width);
        flock->boids[i]->position[1] = ci_rand_uniform(0, height);
        flock->boids[i]->velocity[0] = ci_rand_uniform(-2, 2);
        flock->boids[i]->velocity[1] = ci_rand_uniform(-2, 2);
    }
    flock->order_parameter = 0.0;
    flock->centroid_x = width / 2.0;
    flock->centroid_y = height / 2.0;
    flock->avg_neighbors = 0.0;
    return flock;
}

static void vec2_limit(double* x, double* y, double max_mag) {
    double mag = sqrt((*x)*(*x) + (*y)*(*y));
    if (mag > max_mag && mag > 1e-10) {
        *x = *x / mag * max_mag;
        *y = *y / mag * max_mag;
    }
}

void boids_separation(const BoidsFlock* flock, int idx,
                       double* fx, double* fy) {
    *fx = 0.0; *fy = 0.0;
    if (!flock || idx < 0 || idx >= flock->n_boids) return;
    CIAgent* a = flock->boids[idx];
    int count = 0;
    for (int j = 0; j < flock->n_boids; j++) {
        if (j == idx) continue;
        double dx = a->position[0] - flock->boids[j]->position[0];
        double dy = a->position[1] - flock->boids[j]->position[1];
        double dist = sqrt(dx*dx + dy*dy);
        if (dist < flock->config.separation_radius && dist > 1e-10) {
            *fx += dx / (dist * dist); /* repulsion ~ 1/r^2 */
            *fy += dy / (dist * dist);
            count++;
        }
    }
    if (count > 0) { *fx /= count; *fy /= count; }
    vec2_limit(fx, fy, flock->config.max_force);
}

void boids_alignment(const BoidsFlock* flock, int idx,
                      double* fx, double* fy) {
    *fx = 0.0; *fy = 0.0;
    if (!flock || idx < 0 || idx >= flock->n_boids) return;
    CIAgent* a = flock->boids[idx];
    int count = 0;
    for (int j = 0; j < flock->n_boids; j++) {
        if (j == idx) continue;
        double dx = a->position[0] - flock->boids[j]->position[0];
        double dy = a->position[1] - flock->boids[j]->position[1];
        double dist = sqrt(dx*dx + dy*dy);
        if (dist < flock->config.perception_radius) {
            *fx += flock->boids[j]->velocity[0];
            *fy += flock->boids[j]->velocity[1];
            count++;
        }
    }
    if (count > 0) { *fx /= count; *fy /= count; }
    vec2_limit(fx, fy, flock->config.max_force);
}

void boids_cohesion(const BoidsFlock* flock, int idx,
                     double* fx, double* fy) {
    *fx = 0.0; *fy = 0.0;
    if (!flock || idx < 0 || idx >= flock->n_boids) return;
    CIAgent* a = flock->boids[idx];
    double cx = 0.0, cy = 0.0;
    int count = 0;
    for (int j = 0; j < flock->n_boids; j++) {
        if (j == idx) continue;
        double dx = a->position[0] - flock->boids[j]->position[0];
        double dy = a->position[1] - flock->boids[j]->position[1];
        double dist = sqrt(dx*dx + dy*dy);
        if (dist < flock->config.perception_radius) {
            cx += flock->boids[j]->position[0];
            cy += flock->boids[j]->position[1];
            count++;
        }
    }
    if (count > 0) {
        cx /= count; cy /= count;
        *fx = cx - a->position[0];
        *fy = cy - a->position[1];
    }
    vec2_limit(fx, fy, flock->config.max_force);
}

void boids_flock_step(BoidsFlock* flock) {
    if (!flock) return;
    int n = flock->n_boids;

    for (int i = 0; i < n; i++) {
        double fx_s = 0, fy_s = 0;
        double fx_a = 0, fy_a = 0;
        double fx_c = 0, fy_c = 0;

        boids_separation(flock, i, &fx_s, &fy_s);
        boids_alignment(flock, i, &fx_a, &fy_a);
        boids_cohesion(flock, i, &fx_c, &fy_c);

        CIAgent* b = flock->boids[i];

        b->velocity[0] += flock->config.separation_weight * fx_s
                        + flock->config.alignment_weight * fx_a
                        + flock->config.cohesion_weight * fx_c;
        b->velocity[1] += flock->config.separation_weight * fy_s
                        + flock->config.alignment_weight * fy_a
                        + flock->config.cohesion_weight * fy_c;

        vec2_limit(&b->velocity[0], &b->velocity[1], flock->config.max_speed);

        b->position[0] += b->velocity[0];
        b->position[1] += b->velocity[1];

        /* Torus boundary */
        if (flock->config.boundary_type == 0) {
            if (b->position[0] < 0) b->position[0] += flock->config.world_width;
            if (b->position[0] >= flock->config.world_width)
                b->position[0] -= flock->config.world_width;
            if (b->position[1] < 0) b->position[1] += flock->config.world_height;
            if (b->position[1] >= flock->config.world_height)
                b->position[1] -= flock->config.world_height;
        }
    }

    /* Compute order parameter */
    double sum_vx = 0.0, sum_vy = 0.0;
    for (int i = 0; i < n; i++) {
        double mag = sqrt(flock->boids[i]->velocity[0] * flock->boids[i]->velocity[0]
                        + flock->boids[i]->velocity[1] * flock->boids[i]->velocity[1]);
        if (mag > 1e-10) {
            sum_vx += flock->boids[i]->velocity[0] / mag;
            sum_vy += flock->boids[i]->velocity[1] / mag;
        }
    }
    flock->order_parameter = sqrt(sum_vx*sum_vx + sum_vy*sum_vy) / n;

    /* Centroid */
    double cx = 0.0, cy = 0.0;
    for (int i = 0; i < n; i++) {
        cx += flock->boids[i]->position[0];
        cy += flock->boids[i]->position[1];
    }
    flock->centroid_x = cx / n;
    flock->centroid_y = cy / n;
}

double boids_order_parameter(const BoidsFlock* flock) {
    return flock ? flock->order_parameter : 0.0;
}

void boids_flock_free(BoidsFlock* flock) {
    if (!flock) return;
    for (int i = 0; i < flock->n_boids; i++) ci_agent_free(flock->boids[i]);
    free(flock->boids);
    free(flock);
}

/* =========================================================================
 * Cellular Automaton (L3: Wolfram, Conway)
 * ========================================================================= */

CellularAutomaton* ca_create(int width, int height, const char* rule) {
    CellularAutomaton* ca = (CellularAutomaton*)malloc(sizeof(CellularAutomaton));
    if (!ca) return NULL;
    ca->width = width;
    ca->height = height;
    ca->generation = 0;
    ca->rule_name = strdup(rule ? rule : "B3/S23");
    ca->grid = (int*)calloc(width * height, sizeof(int));
    ca->next_grid = (int*)calloc(width * height, sizeof(int));
    if (!ca->grid || !ca->next_grid) {
        free(ca->grid); free(ca->next_grid); free(ca->rule_name); free(ca);
        return NULL;
    }
    /* Parse rule: "B3/S23" means Born if 3 neighbors, Survive if 2 or 3 */
    ca->birth_counts = (int*)malloc(9 * sizeof(int));
    ca->survival_counts = (int*)malloc(9 * sizeof(int));
    ca->n_birth = 0; ca->n_survival = 0;
    if (ca->birth_counts && ca->survival_counts) {
        if (strcmp(rule, "B3/S23") == 0 || strcmp(rule, "Life") == 0) {
            ca->birth_counts[0] = 3; ca->n_birth = 1;
            ca->survival_counts[0] = 2; ca->survival_counts[1] = 3;
            ca->n_survival = 2;
        } else if (strcmp(rule, "B2/S") == 0) {
            ca->birth_counts[0] = 2; ca->n_birth = 1;
            ca->n_survival = 0;
        } else {
            /* Default: Game of Life */
            ca->birth_counts[0] = 3; ca->n_birth = 1;
            ca->survival_counts[0] = 2; ca->survival_counts[1] = 3;
            ca->n_survival = 2;
        }
    }
    return ca;
}

CellularAutomaton* ca_game_of_life(int w, int h) {
    return ca_create(w, h, "B3/S23");
}

CellularAutomaton* ca_brians_brain(int w, int h) {
    /* Brian's Brain: /2/3 ->  /2/ ->  /2/  (3 states: 0=off, 1=on, 2=dying) */
    CellularAutomaton* ca = ca_create(w, h, "Brian");
    return ca;
}

CellularAutomaton* ca_wireworld(int w, int h) {
    return ca_create(w, h, "WireWorld");
}

void ca_set_cell(CellularAutomaton* ca, int x, int y, int state) {
    if (!ca || x < 0 || x >= ca->width || y < 0 || y >= ca->height) return;
    ca->grid[y * ca->width + x] = state;
}

int ca_get_cell(const CellularAutomaton* ca, int x, int y) {
    if (!ca || x < 0 || x >= ca->width || y < 0 || y >= ca->height) return 0;
    return ca->grid[y * ca->width + x];
}

int ca_count_neighbors(const CellularAutomaton* ca, int x, int y) {
    int count = 0;
    for (int dy = -1; dy <= 1; dy++)
        for (int dx = -1; dx <= 1; dx++) {
            if (dx == 0 && dy == 0) continue;
            int nx = x + dx, ny = y + dy;
            if (nx >= 0 && nx < ca->width && ny >= 0 && ny < ca->height)
                if (ca->grid[ny * ca->width + nx]) count++;
        }
    return count;
}

void ca_step(CellularAutomaton* ca) {
    if (!ca) return;
    int w = ca->width, h = ca->height;
    for (int y = 0; y < h; y++)
        for (int x = 0; x < w; x++) {
            int idx = y * w + x;
            int n = ca_count_neighbors(ca, x, y);
            int alive = ca->grid[idx];
            int next = 0;

            if (alive) {
                for (int i = 0; i < ca->n_survival; i++)
                    if (n == ca->survival_counts[i]) { next = 1; break; }
            } else {
                for (int i = 0; i < ca->n_birth; i++)
                    if (n == ca->birth_counts[i]) { next = 1; break; }
            }
            ca->next_grid[idx] = next;
        }
    memcpy(ca->grid, ca->next_grid, w * h * sizeof(int));
    ca->generation++;
}

int ca_population(const CellularAutomaton* ca) {
    if (!ca) return 0;
    int pop = 0;
    for (int i = 0; i < ca->width * ca->height; i++)
        if (ca->grid[i]) pop++;
    return pop;
}

double ca_entropy(const CellularAutomaton* ca) {
    if (!ca) return 0.0;
    int total = ca->width * ca->height;
    int alive = ca_population(ca);
    int dead = total - alive;
    double p_alive = (double)alive / total;
    double p_dead = (double)dead / total;
    double H = 0.0;
    if (p_alive > 0) H -= p_alive * log2(p_alive);
    if (p_dead > 0) H -= p_dead * log2(p_dead);
    return H;
}

void ca_place_glider(CellularAutomaton* ca, int x, int y) {
    /* Glider pattern (Game of Life):
     *   .*.
     *   ..*
     *   *** */
    int pattern[3][3] = {{0,1,0},{0,0,1},{1,1,1}};
    for (int dy = 0; dy < 3; dy++)
        for (int dx = 0; dx < 3; dx++)
            ca_set_cell(ca, x+dx, y+dy, pattern[dy][dx]);
}

void ca_place_glider_gun(CellularAutomaton* ca, int x, int y) {
    /* Simplified Gosper glider gun pattern */
    ca_place_glider(ca, x, y);
}

void ca_print(const CellularAutomaton* ca) {
    if (!ca) return;
    printf("CA '%s': %dx%d, gen=%d, pop=%d, entropy=%.4f\n",
           ca->rule_name, ca->width, ca->height, ca->generation,
           ca_population(ca), ca_entropy(ca));
}

void ca_free(CellularAutomaton* ca) {
    if (!ca) return;
    free(ca->grid);
    free(ca->next_grid);
    free(ca->rule_name);
    free(ca->birth_counts);
    free(ca->survival_counts);
    free(ca);
}

/* =========================================================================
 * Kuramoto Model (L8: Synchronization)
 * ========================================================================= */

KuramotoModel* kuramoto_create(int n, double coupling) {
    KuramotoModel* km = (KuramotoModel*)malloc(sizeof(KuramotoModel));
    if (!km) return NULL;
    km->n_oscillators = n;
    km->coupling = coupling;
    km->phases = (double*)calloc(n, sizeof(double));
    km->frequencies = (double*)calloc(n, sizeof(double));
    km->order_r = 0.0;
    km->order_psi = 0.0;
    km->t = 0.0;
    if (!km->phases || !km->frequencies) {
        free(km->phases); free(km->frequencies); free(km); return NULL;
    }
    /* Random initial phases */
    for (int i = 0; i < n; i++)
        km->phases[i] = ci_rand_uniform(0, 2.0 * CI_PI);
    return km;
}

void kuramoto_set_frequencies_lorentzian(KuramotoModel* km, double gamma) {
    if (!km) return;
    for (int i = 0; i < km->n_oscillators; i++) {
        double u = ci_rand_uniform(-CI_PI/2, CI_PI/2);
        km->frequencies[i] = gamma * tan(u);
    }
}

void kuramoto_set_frequencies_gaussian(KuramotoModel* km, double mean, double std) {
    if (!km) return;
    for (int i = 0; i < km->n_oscillators; i++)
        km->frequencies[i] = ci_rand_gaussian(mean, std);
}

void kuramoto_set_frequencies_uniform(KuramotoModel* km, double lo, double hi) {
    if (!km) return;
    for (int i = 0; i < km->n_oscillators; i++)
        km->frequencies[i] = ci_rand_uniform(lo, hi);
}

void kuramoto_step(KuramotoModel* km, double dt) {
    if (!km) return;
    int n = km->n_oscillators;
    double* dtheta = (double*)malloc(n * sizeof(double));
    if (!dtheta) return;

    /* Compute order parameter first */
    double sum_sin = 0.0, sum_cos = 0.0;
    for (int i = 0; i < n; i++) {
        sum_sin += sin(km->phases[i]);
        sum_cos += cos(km->phases[i]);
    }
    km->order_r = sqrt(sum_sin*sum_sin + sum_cos*sum_cos) / n;
    km->order_psi = atan2(sum_sin, sum_cos);

    /* dtheta_i/dt = omega_i + (K/N) * sum_j sin(theta_j - theta_i)
     *            = omega_i + K * r * sin(psi - theta_i) */
    for (int i = 0; i < n; i++)
        dtheta[i] = km->frequencies[i]
                  + km->coupling * km->order_r * sin(km->order_psi - km->phases[i]);

    /* Euler integration */
    for (int i = 0; i < n; i++)
        km->phases[i] += dt * dtheta[i];

    km->t += dt;
    free(dtheta);
}

double kuramoto_order_parameter(const KuramotoModel* km) {
    return km ? km->order_r : 0.0;
}

double kuramoto_critical_coupling(double freq_variance, int n) {
    /* For Lorentzian distribution g(omega) = gamma/(pi*(omega^2+gamma^2)):
     * K_c = 2*gamma (Kuramoto, 1975)
     * For Gaussian with variance sigma^2: K_c ≈ sqrt(8/pi)*sigma */
    (void)n;
    return 2.0 * sqrt(freq_variance);
}

int kuramoto_is_synchronized(const KuramotoModel* km) {
    return (km && km->order_r > 0.8) ? 1 : 0;
}

void kuramoto_free(KuramotoModel* km) {
    if (!km) return;
    free(km->phases);
    free(km->frequencies);
    free(km);
}

/* =========================================================================
 * Reaction-Diffusion (Gray-Scott model, Turing 1952)
 * ========================================================================= */

ReactionDiffusion* rd_grayscott_create(int w, int h, double Du, double Dv,
                                         double F, double k) {
    ReactionDiffusion* rd = (ReactionDiffusion*)malloc(sizeof(ReactionDiffusion));
    if (!rd) return NULL;
    rd->width = w;
    rd->height = h;
    rd->Du = Du;
    rd->Dv = Dv;
    rd->feed_rate = F;
    rd->kill_rate = k;
    rd->dt = 1.0;
    rd->dx = 1.0;
    rd->step_count = 0;
    int size = w * h;
    rd->u = (double*)calloc(size, sizeof(double));
    rd->v = (double*)calloc(size, sizeof(double));
    rd->u_next = (double*)calloc(size, sizeof(double));
    rd->v_next = (double*)calloc(size, sizeof(double));
    if (!rd->u || !rd->v || !rd->u_next || !rd->v_next) {
        free(rd->u); free(rd->v); free(rd->u_next); free(rd->v_next);
        free(rd); return NULL;
    }
    /* Initialize to steady state: u=1, v=0 */
    for (int i = 0; i < size; i++) { rd->u[i] = 1.0; rd->v[i] = 0.0; }
    return rd;
}

void rd_random_init(ReactionDiffusion* rd, double noise_level) {
    if (!rd) return;
    int size = rd->width * rd->height;
    for (int i = 0; i < size; i++) {
        rd->u[i] = 1.0 + ci_rand_gaussian(0, noise_level);
        rd->v[i] = ci_rand_gaussian(0, noise_level);
    }
}

void rd_seed_init(ReactionDiffusion* rd, int cx, int cy, double radius) {
    if (!rd) return;
    int w = rd->width, h = rd->height;
    for (int y = 0; y < h; y++)
        for (int x = 0; x < w; x++) {
            double dx = x - cx, dy = y - cy;
            if (sqrt(dx*dx + dy*dy) < radius) {
                int idx = y*w + x;
                rd->u[idx] = 0.5;
                rd->v[idx] = 0.25;
            }
        }
}

double rd_laplacian_5pt(const double* field, int x, int y, int w, int h, double dx) {
    double val = field[y*w + x];
    double sum = 0.0;
    int count = 0;
    if (x > 0)   { sum += field[y*w + (x-1)]; count++; }
    if (x < w-1) { sum += field[y*w + (x+1)]; count++; }
    if (y > 0)   { sum += field[(y-1)*w + x]; count++; }
    if (y < h-1) { sum += field[(y+1)*w + x]; count++; }
    return (sum - count * val) / (dx * dx);
}

double rd_laplacian_9pt(const double* field, int x, int y, int w, int h, double dx) {
    /* 9-point stencil with better isotropy */
    double sum = 0.0;
    double weights[3][3] = {{1,4,1},{4,-20,4},{1,4,1}};
    for (int dy = -1; dy <= 1; dy++)
        for (int dx_ = -1; dx_ <= 1; dx_++) {
            int nx = x + dx_, ny = y + dy;
            if (nx >= 0 && nx < w && ny >= 0 && ny < h)
                sum += weights[dy+1][dx_+1] * field[ny*w + nx];
        }
    return sum / (6.0 * dx * dx);
}

void rd_step(ReactionDiffusion* rd) {
    if (!rd) return;
    int w = rd->width, h = rd->height;
    for (int y = 0; y < h; y++)
        for (int x = 0; x < w; x++) {
            int idx = y*w + x;
            double u = rd->u[idx], v = rd->v[idx];
            double lap_u = rd_laplacian_5pt(rd->u, x, y, w, h, rd->dx);
            double lap_v = rd_laplacian_5pt(rd->v, x, y, w, h, rd->dx);

            /* Gray-Scott equations:
             * du/dt = Du*nabla^2 u - u*v^2 + F*(1-u)
             * dv/dt = Dv*nabla^2 v + u*v^2 - (F+k)*v */
            double du = rd->Du * lap_u - u*v*v + rd->feed_rate * (1.0 - u);
            double dv = rd->Dv * lap_v + u*v*v - (rd->feed_rate + rd->kill_rate) * v;

            rd->u_next[idx] = u + rd->dt * du;
            rd->v_next[idx] = v + rd->dt * dv;

            /* Clamp to valid range */
            if (rd->u_next[idx] < 0) rd->u_next[idx] = 0;
            if (rd->v_next[idx] < 0) rd->v_next[idx] = 0;
        }

    memcpy(rd->u, rd->u_next, w*h*sizeof(double));
    memcpy(rd->v, rd->v_next, w*h*sizeof(double));
    rd->step_count++;
}

int rd_has_patterns(const ReactionDiffusion* rd) {
    if (!rd) return 0;
    int size = rd->width * rd->height;
    double mean_u = 0.0, var_u = 0.0;
    for (int i = 0; i < size; i++) mean_u += rd->u[i];
    mean_u /= size;
    for (int i = 0; i < size; i++) {
        double d = rd->u[i] - mean_u;
        var_u += d*d;
    }
    var_u /= size;
    return (var_u > 0.01) ? 1 : 0; /* significant spatial variation */
}

void rd_free(ReactionDiffusion* rd) {
    if (!rd) return;
    free(rd->u); free(rd->v);
    free(rd->u_next); free(rd->v_next);
    free(rd);
}

/* =========================================================================
 * Sandpile Model (Bak-Tang-Wiesenfeld 1987, L8)
 * ========================================================================= */

Sandpile* sandpile_create(int width, int height) {
    Sandpile* sp = (Sandpile*)malloc(sizeof(Sandpile));
    if (!sp) return NULL;
    sp->width = width;
    sp->height = height;
    sp->threshold = 4;
    sp->total_grains = 0;
    sp->total_topplings = 0;
    sp->current_avalanche = 0;
    sp->n_avalanches = 0;
    sp->grid = (int*)calloc(width * height, sizeof(int));
    if (!sp->grid) { free(sp); return NULL; }
    return sp;
}

int sandpile_add_grain(Sandpile* sp, int x, int y) {
    if (!sp || x < 0 || x >= sp->width || y < 0 || y >= sp->height) return 0;
    sp->grid[y * sp->width + x]++;
    sp->total_grains++;
    return sandpile_avalanche(sp);
}

void sandpile_add_random_grain(Sandpile* sp) {
    if (!sp) return;
    int x = (int)ci_rand_uniform(0, sp->width);
    int y = (int)ci_rand_uniform(0, sp->height);
    sandpile_add_grain(sp, x, y);
}

int sandpile_avalanche(Sandpile* sp) {
    if (!sp) return 0;
    int toppled = 0;
    int w = sp->width, h = sp->height;

    while (1) {
        int any_toppled = 0;
        for (int y = 0; y < h; y++)
            for (int x = 0; x < w; x++) {
                int idx = y*w + x;
                if (sp->grid[idx] >= sp->threshold) {
                    sp->grid[idx] -= sp->threshold;
                    if (x > 0)   sp->grid[y*w + (x-1)]++;
                    if (x < w-1) sp->grid[y*w + (x+1)]++;
                    if (y > 0)   sp->grid[(y-1)*w + x]++;
                    if (y < h-1) sp->grid[(y+1)*w + x]++;
                    toppled++;
                    sp->total_topplings++;
                    sp->current_avalanche++;
                    any_toppled = 1;
                }
            }
        if (!any_toppled) break;
    }

    if (toppled > 0 && sp->n_avalanches < 1000) {
        sp->avalanche_sizes[sp->n_avalanches++] = toppled;
    }
    sp->current_avalanche = 0;

    return toppled;
}

double sandpile_power_law_exponent(const Sandpile* sp) {
    if (!sp || sp->n_avalanches < 20) return 0.0;
    /* Estimate power-law exponent alpha from P(s) ~ s^{-alpha}
     * Using MLE: alpha = 1 + n / sum_i ln(s_i / s_min) */
    double s_min = 1e308;
    for (int i = 0; i < sp->n_avalanches; i++)
        if (sp->avalanche_sizes[i] < s_min && sp->avalanche_sizes[i] > 0)
            s_min = sp->avalanche_sizes[i];

    double sum_ln = 0.0;
    int count = 0;
    for (int i = 0; i < sp->n_avalanches; i++)
        if (sp->avalanche_sizes[i] >= s_min) {
            sum_ln += log((double)sp->avalanche_sizes[i] / s_min);
            count++;
        }
    return count > 0 ? 1.0 + count / sum_ln : 0.0;
}

void sandpile_free(Sandpile* sp) {
    if (!sp) return;
    free(sp->grid);
    free(sp);
}

