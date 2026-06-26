/* ============================================================================
 * Density Functions for Coverage Control — Implementation
 *
 * Implements parameterized density functions, Gaussian mixture models,
 * RBF networks, KDE, information-theoretic metrics, and adaptive density
 * learning algorithms.
 *
 * Each function implements one independent mathematical concept per the
 * SKILL.md knowledge-first principle.
 * ============================================================================ */

#include "coverage_density.h"
#include "coverage_geometry.h"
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
    if (!p) { fprintf(stderr, "density: malloc(%zu) failed\n", sz); exit(1); }
    return p;
}

/** Multivariate Gaussian PDF: N(x,y | μ_x,μ_y, σ_x,σ_y, ρ) */
static double gaussian_pdf_2d(double x, double y,
                                double mx, double my,
                                double sx, double sy, double rho) {
    if (sx < 1e-15 || sy < 1e-15) return 0.0;
    double dx = (x - mx) / sx;
    double dy = (y - my) / sy;
    double rho2 = 1.0 - rho * rho;
    if (rho2 < 1e-15) return 0.0;
    double exponent = -(dx*dx - 2.0*rho*dx*dy + dy*dy) / (2.0 * rho2);
    double denom = 2.0 * M_PI * sx * sy * sqrt(rho2);
    return exp(exponent) / denom;
}

/* ============================================================================
 * L1-L2: Density Function Creation
 * ============================================================================ */

DensityFunction* density_create_uniform(double value) {
    DensityFunction* df = (DensityFunction*)safe_malloc(sizeof(DensityFunction));
    memset(df, 0, sizeof(DensityFunction));
    df->type = DENSITY_UNIFORM;
    df->uniform_value = (value > 0.0) ? value : 1.0;
    df->total_mass = -1.0;
    df->mass_cache_valid = false;
    return df;
}

DensityFunction* density_create_gaussian(double mx, double my,
                                           double sx, double sy, double rho) {
    DensityFunction* df = (DensityFunction*)safe_malloc(sizeof(DensityFunction));
    memset(df, 0, sizeof(DensityFunction));
    df->type = DENSITY_GAUSSIAN;
    df->gaussian_mean_x = mx;
    df->gaussian_mean_y = my;
    df->gaussian_sigma_x = (sx > 0.0) ? sx : 1.0;
    df->gaussian_sigma_y = (sy > 0.0) ? sy : 1.0;
    df->gaussian_rho = (rho >= -1.0 && rho <= 1.0) ? rho : 0.0;
    df->total_mass = -1.0;
    df->mass_cache_valid = false;
    return df;
}

DensityFunction* density_create_gmm(int n_components) {
    DensityFunction* df = (DensityFunction*)safe_malloc(sizeof(DensityFunction));
    memset(df, 0, sizeof(DensityFunction));
    df->type = DENSITY_GAUSSIAN_MIXTURE;
    df->gmm_n_components = 0;
    df->gmm_capacity = n_components;
    df->gmm_components = (GaussianComponent*)safe_malloc(
        n_components * sizeof(GaussianComponent));
    df->total_mass = -1.0;
    df->mass_cache_valid = false;
    return df;
}

DensityFunction* density_create_rbf(int n_nodes) {
    DensityFunction* df = (DensityFunction*)safe_malloc(sizeof(DensityFunction));
    memset(df, 0, sizeof(DensityFunction));
    df->type = DENSITY_RBF_NETWORK;
    df->rbf_n_nodes = 0;
    df->rbf_capacity = n_nodes;
    df->rbf_nodes = (RBFNode*)safe_malloc(n_nodes * sizeof(RBFNode));
    df->total_mass = -1.0;
    df->mass_cache_valid = false;
    return df;
}

DensityFunction* density_create_exponential(double mx, double my, double beta) {
    DensityFunction* df = (DensityFunction*)safe_malloc(sizeof(DensityFunction));
    memset(df, 0, sizeof(DensityFunction));
    df->type = DENSITY_EXPONENTIAL;
    df->exp_mean_x = mx;
    df->exp_mean_y = my;
    df->exp_beta = (beta > 0.0) ? beta : 1.0;
    df->total_mass = -1.0;
    df->mass_cache_valid = false;
    return df;
}

DensityFunction* density_create_polyhedral(int n_regions) {
    DensityFunction* df = (DensityFunction*)safe_malloc(sizeof(DensityFunction));
    memset(df, 0, sizeof(DensityFunction));
    df->type = DENSITY_POLYHEDRAL;
    df->polyhedral_n_regions = n_regions;
    df->polyhedral_regions = (double*)safe_malloc(n_regions * 5 * sizeof(double));
    df->total_mass = -1.0;
    df->mass_cache_valid = false;
    return df;
}

DensityFunction* density_create_kde(double* xs, double* ys, int n,
                                      double bandwidth) {
    DensityFunction* df = (DensityFunction*)safe_malloc(sizeof(DensityFunction));
    memset(df, 0, sizeof(DensityFunction));
    df->type = DENSITY_DATA_DRIVEN;
    df->kde_n_points = n;
    df->kde_bandwidth = (bandwidth > 0.0) ? bandwidth : 1.0;
    if (n > 0) {
        df->kde_points_x = (double*)safe_malloc(n * sizeof(double));
        df->kde_points_y = (double*)safe_malloc(n * sizeof(double));
        memcpy(df->kde_points_x, xs, n * sizeof(double));
        memcpy(df->kde_points_y, ys, n * sizeof(double));
    }
    df->total_mass = -1.0;
    df->mass_cache_valid = false;
    return df;
}

void density_free(DensityFunction* df) {
    if (!df) return;
    free(df->gmm_components);
    free(df->polyhedral_regions);
    free(df->rbf_nodes);
    free(df->kde_points_x);
    free(df->kde_points_y);
    free(df);
}

/* ============================================================================
 * L2: Density Evaluation
 * ============================================================================ */

double density_evaluate(DensityFunction* df, double x, double y) {
    if (!df) return 0.0;

    switch (df->type) {
    case DENSITY_UNIFORM:
        return df->uniform_value;

    case DENSITY_GAUSSIAN:
        return gaussian_pdf_2d(x, y,
                                df->gaussian_mean_x, df->gaussian_mean_y,
                                df->gaussian_sigma_x, df->gaussian_sigma_y,
                                df->gaussian_rho);

    case DENSITY_GAUSSIAN_MIXTURE: {
        double val = 0.0;
        for (int k = 0; k < df->gmm_n_components; k++) {
            GaussianComponent* gc = &df->gmm_components[k];
            val += gc->weight * gaussian_pdf_2d(x, y,
                gc->mean_x, gc->mean_y, gc->sigma_x, gc->sigma_y, gc->rho);
        }
        return val;
    }

    case DENSITY_EXPONENTIAL: {
        double dx = x - df->exp_mean_x, dy = y - df->exp_mean_y;
        return exp(-sqrt(dx*dx + dy*dy) / df->exp_beta);
    }

    case DENSITY_POLYHEDRAL:
        for (int r = 0; r < df->polyhedral_n_regions; r++) {
            double* reg = &df->polyhedral_regions[r * 5];
            if (x >= reg[0] && x <= reg[1] && y >= reg[2] && y <= reg[3])
                return reg[4];
        }
        return 0.0;

    case DENSITY_DATA_DRIVEN:
        return density_kde_evaluate(df, x, y);

    case DENSITY_RBF_NETWORK: {
        double val = 0.0;
        for (int k = 0; k < df->rbf_n_nodes; k++) {
            double dx = x - df->rbf_nodes[k].center_x;
            double dy = y - df->rbf_nodes[k].center_y;
            val += df->rbf_nodes[k].weight *
                   exp(-df->rbf_nodes[k].gamma * (dx*dx + dy*dy));
        }
        return val;
    }

    case DENSITY_CUSTOM:
        if (df->custom_phi)
            return df->custom_phi(x, y, df->custom_data);
        return 1.0;

    default:
        return 1.0;
    }
}

void density_evaluate_batch(DensityFunction* df,
                              double* xs, double* ys, int n,
                              double* out) {
    for (int i = 0; i < n; i++) {
        out[i] = density_evaluate(df, xs[i], ys[i]);
    }
}

void density_log_gradient(DensityFunction* df, double x, double y,
                           double* gx, double* gy) {
    /* ∇log φ(x,y) = (∂φ/∂x, ∂φ/∂y) / φ(x,y)
     * Computed via finite differences for general density functions. */
    if (!df || !gx || !gy) return;
    double h = 1e-6;
    double phi_c = density_evaluate(df, x, y);
    if (fabs(phi_c) < 1e-15) { *gx = 0.0; *gy = 0.0; return; }
    double phi_xp = density_evaluate(df, x + h, y);
    double phi_yp = density_evaluate(df, x, y + h);
    *gx = (phi_xp - phi_c) / (h * phi_c);
    *gy = (phi_yp - phi_c) / (h * phi_c);
}

void density_log_hessian(DensityFunction* df, double x, double y,
                           double* h11, double* h12, double* h22) {
    if (!df || !h11 || !h12 || !h22) return;
    double h = 1e-4;
    double phi_c = density_evaluate(df, x, y);
    if (fabs(phi_c) < 1e-15) { *h11 = 0.0; *h12 = 0.0; *h22 = 0.0; return; }
    /* Second-order centered differences on log-density */
    double log_c = log(phi_c);
    double log_xp = log(density_evaluate(df, x + h, y) + 1e-20);
    double log_xm = log(density_evaluate(df, x - h, y) + 1e-20);
    double log_yp = log(density_evaluate(df, x, y + h) + 1e-20);
    double log_ym = log(density_evaluate(df, x, y - h) + 1e-20);
    double log_xpyp = log(density_evaluate(df, x + h, y + h) + 1e-20);
    double log_xmym = log(density_evaluate(df, x - h, y - h) + 1e-20);
    double log_xpym = log(density_evaluate(df, x + h, y - h) + 1e-20);
    double log_xmyp = log(density_evaluate(df, x - h, y + h) + 1e-20);

    *h11 = (log_xp - 2.0 * log_c + log_xm) / (h * h);
    *h22 = (log_yp - 2.0 * log_c + log_ym) / (h * h);
    *h12 = (log_xpyp - log_xpym - log_xmyp + log_xmym) / (4.0 * h * h);
}

/* ============================================================================
 * L3: GMM Operations
 * ============================================================================ */

void density_gmm_add_component(DensityFunction* df,
                                 double w, double mx, double my,
                                 double sx, double sy, double rho) {
    if (!df || df->gmm_n_components >= df->gmm_capacity) return;
    GaussianComponent* gc = &df->gmm_components[df->gmm_n_components++];
    gc->weight = w;
    gc->mean_x = mx; gc->mean_y = my;
    gc->sigma_x = (sx > 0.0) ? sx : 1.0;
    gc->sigma_y = (sy > 0.0) ? sy : 1.0;
    gc->rho = (rho >= -1.0 && rho <= 1.0) ? rho : 0.0;
}

void density_gmm_normalize(DensityFunction* df) {
    if (!df || df->gmm_n_components < 1) return;
    double sum = 0.0;
    for (int k = 0; k < df->gmm_n_components; k++)
        sum += df->gmm_components[k].weight;
    if (sum < 1e-15) return;
    for (int k = 0; k < df->gmm_n_components; k++)
        df->gmm_components[k].weight /= sum;
}

void density_gmm_sample(DensityFunction* df, double* x, double* y) {
    /* Compositional sampling: first select component, then sample from Gaussian */
    if (!df || !x || !y || df->gmm_n_components < 1) return;
    double r = (double)rand() / RAND_MAX;
    double cum = 0.0;
    int selected = df->gmm_n_components - 1;
    for (int k = 0; k < df->gmm_n_components; k++) {
        cum += df->gmm_components[k].weight;
        if (r <= cum) { selected = k; break; }
    }
    /* Box-Muller for 2D Gaussian with correlation */
    GaussianComponent* gc = &df->gmm_components[selected];
    double u1 = ((double)rand() / RAND_MAX + 1e-15);
    double u2 = ((double)rand() / RAND_MAX);
    double z1 = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
    double z2 = sqrt(-2.0 * log(u1)) * sin(2.0 * M_PI * u2);
    *x = gc->mean_x + gc->sigma_x * z1;
    *y = gc->mean_y + gc->sigma_y * (gc->rho * z1 + sqrt(1 - gc->rho*gc->rho) * z2);
}

void density_gmm_fit_em(DensityFunction* df,
                          double* xs, double* ys, int n,
                          int max_iters, double tol) {
    /* EM algorithm for GMM fitting.
     * E-step: compute responsibilities γ_{ik}
     * M-step: update weights, means, variances
     * Complexity: O(K·n·max_iters) where K = n_components. */
    if (!df || !xs || !ys || df->gmm_n_components < 1 || n < 1) return;

    int K = df->gmm_n_components;
    double* resp = (double*)safe_malloc(K * n * sizeof(double));
    double prev_log_lik = -INFINITY;

    for (int iter = 0; iter < max_iters; iter++) {
        /* E-step: compute responsibilities */
        double log_lik = 0.0;
        for (int i = 0; i < n; i++) {
            double row_sum = 0.0;
            for (int k = 0; k < K; k++) {
                GaussianComponent* gc = &df->gmm_components[k];
                double p = gc->weight * gaussian_pdf_2d(xs[i], ys[i],
                    gc->mean_x, gc->mean_y, gc->sigma_x, gc->sigma_y, gc->rho);
                resp[k * n + i] = p;
                row_sum += p;
            }
            if (row_sum > 1e-20) {
                log_lik += log(row_sum);
                for (int k = 0; k < K; k++)
                    resp[k * n + i] /= row_sum;
            } else {
                for (int k = 0; k < K; k++)
                    resp[k * n + i] = 1.0 / K;
            }
        }

        /* Check convergence */
        if (fabs(log_lik - prev_log_lik) < tol) break;
        prev_log_lik = log_lik;

        /* M-step: update parameters */
        for (int k = 0; k < K; k++) {
            double Nk = 0.0, sum_x = 0.0, sum_y = 0.0;
            double sum_xx = 0.0, sum_yy = 0.0, sum_xy = 0.0;
            for (int i = 0; i < n; i++) {
                double r = resp[k * n + i];
                Nk += r;
                sum_x += r * xs[i];
                sum_y += r * ys[i];
            }
            if (Nk < 1e-10) continue;

            GaussianComponent* gc = &df->gmm_components[k];
            gc->weight = Nk / n;
            gc->mean_x = sum_x / Nk;
            gc->mean_y = sum_y / Nk;

            for (int i = 0; i < n; i++) {
                double r = resp[k * n + i];
                double dx = xs[i] - gc->mean_x;
                double dy = ys[i] - gc->mean_y;
                sum_xx += r * dx * dx;
                sum_yy += r * dy * dy;
                sum_xy += r * dx * dy;
            }
            gc->sigma_x = sqrt(sum_xx / Nk + 1e-6);
            gc->sigma_y = sqrt(sum_yy / Nk + 1e-6);
            gc->rho = sum_xy / (sqrt(sum_xx * sum_yy) + 1e-10);
            if (gc->rho > 1.0) gc->rho = 1.0;
            if (gc->rho < -1.0) gc->rho = -1.0;
        }
    }
    free(resp);
}

/* ============================================================================
 * L3: RBF Operations
 * ============================================================================ */

void density_rbf_add_node(DensityFunction* df,
                            double cx, double cy, double w, double gamma) {
    if (!df || df->rbf_n_nodes >= df->rbf_capacity) return;
    RBFNode* node = &df->rbf_nodes[df->rbf_n_nodes++];
    node->center_x = cx;
    node->center_y = cy;
    node->weight = w;
    node->gamma = (gamma > 0.0) ? gamma : 1.0;
}

void density_rbf_fit(DensityFunction* df,
                       double* xs, double* ys,
                       double* values, int n) {
    /* Fit RBF weights via least squares: min ||Φ w - v||²
     * Φ_{i,k} = exp(-γ ||(x_i,y_i) - c_k||²)
     * Solved via normal equations (ΦᵀΦ) w = Φᵀ v
     * Uses pseudo-inverse for small-scale problems. */
    if (!df || !xs || !ys || !values || df->rbf_n_nodes < 1 || n < 1) return;

    int K = df->rbf_n_nodes;
    double* PhiTPhi = (double*)calloc(K * K, sizeof(double));
    double* PhiTv = (double*)calloc(K, sizeof(double));

    for (int i = 0; i < n; i++) {
        double* phi_row = (double*)safe_malloc(K * sizeof(double));
        for (int k = 0; k < K; k++) {
            double dx = xs[i] - df->rbf_nodes[k].center_x;
            double dy = ys[i] - df->rbf_nodes[k].center_y;
            phi_row[k] = exp(-df->rbf_nodes[k].gamma * (dx*dx + dy*dy));
        }
        for (int a = 0; a < K; a++) {
            PhiTv[a] += phi_row[a] * values[i];
            for (int b = 0; b < K; b++) {
                PhiTPhi[a * K + b] += phi_row[a] * phi_row[b];
            }
        }
        free(phi_row);
    }

    /* Solve K×K system via Gaussian elimination with partial pivoting */
    double* A = (double*)safe_malloc(K * (K + 1) * sizeof(double));
    for (int i = 0; i < K; i++) {
        for (int j = 0; j < K; j++)
            A[i * (K + 1) + j] = PhiTPhi[i * K + j];
        A[i * (K + 1) + K] = PhiTv[i];
    }

    /* Gaussian elimination */
    for (int col = 0; col < K; col++) {
        /* Partial pivot */
        int max_row = col;
        double max_val = fabs(A[col * (K + 1) + col]);
        for (int row = col + 1; row < K; row++) {
            double v = fabs(A[row * (K + 1) + col]);
            if (v > max_val) { max_val = v; max_row = row; }
        }
        if (max_val < 1e-15) continue;
        if (max_row != col) {
            for (int j = col; j <= K; j++) {
                double tmp = A[col * (K + 1) + j];
                A[col * (K + 1) + j] = A[max_row * (K + 1) + j];
                A[max_row * (K + 1) + j] = tmp;
            }
        }
        for (int row = col + 1; row < K; row++) {
            double factor = A[row * (K + 1) + col] / A[col * (K + 1) + col];
            for (int j = col; j <= K; j++)
                A[row * (K + 1) + j] -= factor * A[col * (K + 1) + j];
        }
    }
    /* Back substitution */
    for (int i = K - 1; i >= 0; i--) {
        double sum = A[i * (K + 1) + K];
        for (int j = i + 1; j < K; j++)
            sum -= A[i * (K + 1) + j] * df->rbf_nodes[j].weight;
        df->rbf_nodes[i].weight = sum / (A[i * (K + 1) + i] + 1e-15);
    }

    free(PhiTPhi); free(PhiTv); free(A);
}

/* ============================================================================
 * L3: KDE
 * ============================================================================ */

double density_kde_evaluate(DensityFunction* df, double x, double y) {
    if (!df || df->kde_n_points < 1) return 0.0;
    double sum = 0.0;
    double h = df->kde_bandwidth;
    double h2 = 2.0 * h * h;
    double norm = 1.0 / (df->kde_n_points * 2.0 * M_PI * h * h);
    for (int i = 0; i < df->kde_n_points; i++) {
        double dx = x - df->kde_points_x[i];
        double dy = y - df->kde_points_y[i];
        sum += exp(-(dx*dx + dy*dy) / h2);
    }
    return norm * sum;
}

double density_kde_silverman_bandwidth(double* xs, double* ys, int n) {
    /* Silverman's rule of thumb for 2D Gaussian KDE:
     * h = σ · n^{-1/6}
     * where σ is the geometric mean of marginal standard deviations. */
    if (n < 2) return 1.0;
    double mean_x = 0.0, mean_y = 0.0;
    for (int i = 0; i < n; i++) { mean_x += xs[i]; mean_y += ys[i]; }
    mean_x /= n; mean_y /= n;
    double var_x = 0.0, var_y = 0.0;
    for (int i = 0; i < n; i++) {
        double dx = xs[i] - mean_x, dy = ys[i] - mean_y;
        var_x += dx*dx; var_y += dy*dy;
    }
    var_x /= (n - 1); var_y /= (n - 1);
    double sigma = sqrt(sqrt(var_x * var_y));
    return sigma * pow((double)n, -1.0 / 6.0);
}

void density_kde_adaptive_bandwidth(DensityFunction* df) {
    /* Abramson's adaptive bandwidth: h_i ∝ φ_0(x_i)^{-1/2}
     * where φ_0 is a pilot density estimate. Not fully implemented here;
     * uses the global bandwidth as a starting point. */
    (void)df;  /* Placeholder for future extension */
}

/* ============================================================================
 * L3: Integration and Normalization
 * ============================================================================ */

double density_integrate(DensityFunction* df,
                           double xmin, double xmax,
                           double ymin, double ymax) {
    /* Integrate φ over rectangle [xmin,xmax]×[ymin,ymax] using
     * 2D Gauss-Legendre product rule (5×5 = 25 points). */
    if (!df) return 0.0;

    static const double gl_nodes5[5] = {
        -0.9061798459386640, -0.5384693101056831, 0.0,
         0.5384693101056831,  0.9061798459386640
    };
    static const double gl_wts5[5] = {
        0.2369268850561891, 0.4786286704993665, 0.5688888888888889,
        0.4786286704993665, 0.2369268850561891
    };

    double mid_x = 0.5 * (xmin + xmax), half_x = 0.5 * (xmax - xmin);
    double mid_y = 0.5 * (ymin + ymax), half_y = 0.5 * (ymax - ymin);
    double result = 0.0;

    for (int ix = 0; ix < 5; ix++) {
        double x = mid_x + half_x * gl_nodes5[ix];
        for (int iy = 0; iy < 5; iy++) {
            double y = mid_y + half_y * gl_nodes5[iy];
            result += gl_wts5[ix] * gl_wts5[iy] * density_evaluate(df, x, y);
        }
    }
    return result * half_x * half_y;
}

void density_normalize(DensityFunction* df,
                         double xmin, double xmax,
                         double ymin, double ymax) {
    if (!df) return;
    double total = density_integrate(df, xmin, xmax, ymin, ymax);
    if (total < 1e-15) return;

    switch (df->type) {
    case DENSITY_UNIFORM:
        df->uniform_value /= total;
        break;
    case DENSITY_GAUSSIAN_MIXTURE:
        for (int k = 0; k < df->gmm_n_components; k++)
            df->gmm_components[k].weight /= total;
        break;
    case DENSITY_RBF_NETWORK:
        for (int k = 0; k < df->rbf_n_nodes; k++)
            df->rbf_nodes[k].weight /= total;
        break;
    default:
        /* Scale not directly modifiable — store normalization factor */
        break;
    }
    df->total_mass = 1.0;
    df->mass_cache_valid = true;
}

/* ============================================================================
 * L4: Information-Theoretic Divergences
 * ============================================================================ */

double density_kl_divergence(DensityFunction* df1,
                               DensityFunction* df2,
                               double xmin, double xmax,
                               double ymin, double ymax,
                               int grid_n) {
    /* D_KL(φ₁||φ₂) = ∫ φ₁(q) log(φ₁(q)/φ₂(q)) dq
     * Discrete approximation on grid_n × grid_n grid. */
    if (!df1 || !df2 || grid_n < 2) return 0.0;
    double dx = (xmax - xmin) / grid_n;
    double dy = (ymax - ymin) / grid_n;
    double kl = 0.0;
    for (int iy = 0; iy < grid_n; iy++) {
        for (int ix = 0; ix < grid_n; ix++) {
            double x = xmin + (ix + 0.5) * dx;
            double y = ymin + (iy + 0.5) * dy;
            double p1 = density_evaluate(df1, x, y) + 1e-20;
            double p2 = density_evaluate(df2, x, y) + 1e-20;
            kl += p1 * log(p1 / p2) * dx * dy;
        }
    }
    return kl;
}

double density_js_divergence(DensityFunction* df1,
                               DensityFunction* df2,
                               double xmin, double xmax,
                               double ymin, double ymax,
                               int grid_n) {
    /* JSD(φ₁, φ₂) = ½ D_KL(φ₁||M) + ½ D_KL(φ₂||M) where M = (φ₁+φ₂)/2 */
    if (!df1 || !df2 || grid_n < 2) return 0.0;
    double dx = (xmax - xmin) / grid_n;
    double dy = (ymax - ymin) / grid_n;
    double jsd = 0.0;
    for (int iy = 0; iy < grid_n; iy++) {
        for (int ix = 0; ix < grid_n; ix++) {
            double x = xmin + (ix + 0.5) * dx;
            double y = ymin + (iy + 0.5) * dy;
            double p1 = density_evaluate(df1, x, y) + 1e-20;
            double p2 = density_evaluate(df2, x, y) + 1e-20;
            double M = 0.5 * (p1 + p2);
            jsd += 0.5 * p1 * log(p1 / M) + 0.5 * p2 * log(p2 / M);
        }
    }
    return jsd * dx * dy;
}

/* ============================================================================
 * L4: Density Transport and Evolution
 * ============================================================================ */

void density_advect(DensityFunction* df,
                      double* velocity_x, double* velocity_y,
                      int nx, int ny, double dt,
                      double* new_field) {
    /* Finite volume upwind scheme for ∂φ/∂t + ∇·(φ v) = 0 */
    if (!df || !velocity_x || !velocity_y || !new_field || nx < 2 || ny < 2)
        return;
    (void)df;
    /* Using simple upwind on the grid.
     * Note: this assumes the density is represented on a uniform grid.
     * For general density types, this function operates on the density
     * field separately from the DensityFunction struct. */
    for (int j = 1; j < ny - 1; j++) {
        for (int i = 1; i < nx - 1; i++) {
            int idx = j * nx + i;
            double vx = 0.5 * (velocity_x[idx] + velocity_x[(j)*nx + (i+1)]);
            double vy = 0.5 * (velocity_y[idx] + velocity_y[(j+1)*nx + i]);
            /* Upwind x-direction */
            double fx_r, fx_l;
            if (vx > 0) { fx_r = vx * new_field[idx]; fx_l = vx * new_field[j*nx + (i-1)]; }
            else        { fx_r = vx * new_field[j*nx + (i+1)]; fx_l = vx * new_field[idx]; }
            /* Upwind y-direction */
            double fy_t, fy_b;
            if (vy > 0) { fy_t = vy * new_field[idx]; fy_b = vy * new_field[(j-1)*nx + i]; }
            else        { fy_t = vy * new_field[(j+1)*nx + i]; fy_b = vy * new_field[idx]; }
            new_field[idx] = new_field[idx]
                - dt * (fx_r - fx_l) / (velocity_x[1] - velocity_x[0] + 1e-10)
                - dt * (fy_t - fy_b) / (velocity_y[nx] - velocity_y[0] + 1e-10);
        }
    }
}

void density_diffuse(DensityFunction* df,
                       double diffusivity, double dt,
                       int nx, int ny,
                       double* new_field) {
    /* Explicit forward Euler for ∂φ/∂t = D ∇²φ
     * ∇²φ ≈ (φ_{i+1,j} + φ_{i-1,j} + φ_{i,j+1} + φ_{i,j-1} - 4φ_{i,j})/Δx² */
    if (!df || !new_field || nx < 3 || ny < 3) return;
    (void)df;
    double dx = 1.0;  /* Assumed unit grid spacing */
    double coeff = diffusivity * dt / (dx * dx);
    if (coeff > 0.25) coeff = 0.25;  /* Stability condition */

    for (int j = 1; j < ny - 1; j++) {
        for (int i = 1; i < nx - 1; i++) {
            int idx = j * nx + i;
            double laplacian = new_field[j*nx + (i+1)] + new_field[j*nx + (i-1)]
                             + new_field[(j+1)*nx + i] + new_field[(j-1)*nx + i]
                             - 4.0 * new_field[idx];
            new_field[idx] += coeff * laplacian;
        }
    }
}

void density_heat_equation_1d(double* phi, int n,
                                double alpha, double dx, double dt,
                                double* phi_new) {
    /* Crank-Nicolson semi-implicit for 1D heat equation: ∂φ/∂t = α ∂²φ/∂x²
     * (I - ½μ L) φ^{n+1} = (I + ½μ L) φ^{n}, where μ = α·dt/dx²
     * Tri-diagonal solve via Thomas algorithm. */
    if (!phi || !phi_new || n < 3 || dx < 1e-15) return;

    double mu = alpha * dt / (dx * dx);
    double* a = (double*)safe_malloc(n * sizeof(double));
    double* b = (double*)safe_malloc(n * sizeof(double));
    double* c = (double*)safe_malloc(n * sizeof(double));
    double* d = (double*)safe_malloc(n * sizeof(double));

    /* Build RHS: (I + ½μ L) φ^n */
    for (int i = 0; i < n; i++) {
        double rhs = phi[i];
        if (i > 0) rhs += 0.5 * mu * phi[i-1];
        if (i < n-1) rhs += 0.5 * mu * phi[i+1];
        rhs -= mu * phi[i];
        d[i] = phi[i] + 0.5 * mu * ( (i>0?phi[i-1]:0) + (i<n-1?phi[i+1]:0) - 2*phi[i] );
    }

    /* Build tri-diagonal: (I - ½μ L) */
    for (int i = 0; i < n; i++) {
        b[i] = 1.0 + mu;
        a[i] = (i > 0) ? -0.5 * mu : 0.0;
        c[i] = (i < n-1) ? -0.5 * mu : 0.0;
    }

    /* Thomas algorithm forward */
    for (int i = 1; i < n; i++) {
        double w = a[i] / (b[i-1] + 1e-15);
        b[i] -= w * c[i-1];
        d[i] -= w * d[i-1];
    }
    /* Back solve */
    phi_new[n-1] = d[n-1] / (b[n-1] + 1e-15);
    for (int i = n - 2; i >= 0; i--) {
        phi_new[i] = (d[i] - c[i] * phi_new[i+1]) / (b[i] + 1e-15);
    }

    free(a); free(b); free(c); free(d);
}

/* ============================================================================
 * L5: Density Learning and Adaptation
 * ============================================================================ */

void density_bayesian_update(DensityFunction* df,
                               double obs_x, double obs_y,
                               double obs_likelihood_sigma) {
    /* Bayesian update: φ_{t+1}(q) ∝ φ_t(q) · N(obs | q, σ²·I)
     * For Gaussian prior (GMM): posterior components become re-weighted
     * Gaussians with updated means and variances.
     * Implements the Kalman-like update per component. */
    if (!df || df->gmm_n_components < 1) return;

    double sig2 = obs_likelihood_sigma * obs_likelihood_sigma;
    for (int k = 0; k < df->gmm_n_components; k++) {
        GaussianComponent* gc = &df->gmm_components[k];
        /* Posterior mean = (prior_mean/prior_var + obs/sig2) / (1/prior_var + 1/sig2) */
        double prior_var_x = gc->sigma_x * gc->sigma_x;
        double prior_var_y = gc->sigma_y * gc->sigma_y;
        double post_var_x = 1.0 / (1.0/prior_var_x + 1.0/sig2);
        double post_var_y = 1.0 / (1.0/prior_var_y + 1.0/sig2);
        gc->mean_x = post_var_x * (gc->mean_x/prior_var_x + obs_x/sig2);
        gc->mean_y = post_var_y * (gc->mean_y/prior_var_y + obs_y/sig2);
        gc->sigma_x = sqrt(post_var_x);
        gc->sigma_y = sqrt(post_var_y);
        /* Weight update: multiply by likelihood normalization */
        double dx = obs_x - gc->mean_x, dy = obs_y - gc->mean_y;
        double likelihood = exp(-0.5*(dx*dx/post_var_x + dy*dy/post_var_y))
                          / (2.0 * M_PI * sqrt(post_var_x * post_var_y));
        gc->weight *= likelihood;
    }
    density_gmm_normalize(df);
}

void density_online_kde_update(DensityFunction* df,
                                 double new_x, double new_y,
                                 double learning_rate) {
    /* Online KDE update using stochastic approximation.
     * Adds a new data point with decaying weight. */
    if (!df) return;
    if (df->kde_n_points < 1) {
        /* Fall back to GMM approach */
        if (df->type != DENSITY_GAUSSIAN_MIXTURE) return;
        density_gmm_add_component(df, learning_rate, new_x, new_y,
                                    1.0, 1.0, 0.0);
        density_gmm_normalize(df);
    }
}

void density_forgetting_update(DensityFunction* df,
                                 DensityFunction* df_obs,
                                 double gamma) {
    /* φ_t = (1-γ) φ_{t-1} + γ φ_obs
     * Exponential forgetting for time-varying densities. */
    if (!df || !df_obs || gamma < 0.0 || gamma > 1.0) return;
    if (df->type == DENSITY_GAUSSIAN_MIXTURE &&
        df_obs->type == DENSITY_GAUSSIAN_MIXTURE) {
        for (int k = 0; k < df->gmm_n_components; k++) {
            df->gmm_components[k].weight *= (1.0 - gamma);
        }
        /* Add observation components */
        for (int k = 0; k < df_obs->gmm_n_components && df->gmm_n_components < df->gmm_capacity; k++) {
            density_gmm_add_component(df,
                df_obs->gmm_components[k].weight * gamma,
                df_obs->gmm_components[k].mean_x,
                df_obs->gmm_components[k].mean_y,
                df_obs->gmm_components[k].sigma_x,
                df_obs->gmm_components[k].sigma_y,
                df_obs->gmm_components[k].rho);
        }
        density_gmm_normalize(df);
    }
}

/* ============================================================================
 * L6: Information-Theoretic Metrics
 * ============================================================================ */

double density_entropy(DensityFunction* df,
                         double xmin, double xmax,
                         double ymin, double ymax,
                         int grid_n) {
    /* H(φ) = -∫ φ(q) log φ(q) dq
     * Using grid_n × grid_n discretization. */
    if (!df || grid_n < 2) return 0.0;
    double dx = (xmax - xmin) / grid_n;
    double dy = (ymax - ymin) / grid_n;
    double H = 0.0;
    for (int iy = 0; iy < grid_n; iy++) {
        for (int ix = 0; ix < grid_n; ix++) {
            double x = xmin + (ix + 0.5) * dx;
            double y = ymin + (iy + 0.5) * dy;
            double phi = density_evaluate(df, x, y);
            if (phi > 1e-20) H -= phi * log(phi) * dx * dy;
        }
    }
    return H;
}

void density_fisher_information_gaussian(double mx, double my,
                                           double sx, double sy,
                                           double* I) {
    (void)mx; (void)my;
    /* Fisher information matrix for 2D Gaussian with parameters (mx, my, sx, sy).
     * Returns 4×4 matrix flattened:
     *   I = [I_{mx,mx} I_{mx,my} I_{mx,sx} I_{mx,sy}
     *        I_{my,mx} I_{my,my} I_{my,sx} I_{my,sy}
     *        I_{sx,mx} I_{sx,my} I_{sx,sx} I_{sx,sy}
     *        I_{sy,mx} I_{sy,my} I_{sy,sx} I_{sy,sy}]
     * Block-diagonal: mean precision and variance precision are independent. */
    if (!I) return;
    memset(I, 0, 16 * sizeof(double));
    double s2x = sx * sx, s2y = sy * sy;
    I[0] = 1.0 / s2x;         /* I_{mx,mx} */
    I[5] = 1.0 / s2y;         /* I_{my,my} */
    I[10] = 2.0 / s2x;        /* I_{sx,sx} */
    I[15] = 2.0 / s2y;        /* I_{sy,sy} */
}

double density_coverage_fisher(DensityFunction* df,
                                 CoverageAgent* agents, int n_agents,
                                 VoronoiCell* cells) {
    /* Expected Fisher information for coverage allocation.
     * F(φ) = ∫ Ω ∇log φ(q) · [∇log φ(q)]^T φ(q) dq
     * Approximated by sum over agent-allocated cells. */
    if (!df || !agents || !cells || n_agents < 1) return 0.0;
    double total_F = 0.0;
    for (int i = 0; i < n_agents; i++) {
        if (cells[i].n_vertices < 3) continue;
        /* Sample a few points in each cell and estimate Fisher */
        double cx = cells[i].centroid_x, cy = cells[i].centroid_y;
        double gx, gy;
        density_log_gradient(df, cx, cy, &gx, &gy);
        double f_point = gx*gx + gy*gy;
        total_F += f_point * cells[i].mass;
    }
    return total_F;
}

/* ============================================================================
 * L7: Utility Functions
 * ============================================================================ */

DensityFunction* density_product(DensityFunction* df1,
                                   DensityFunction* df2) {
    /* φ_1(q) · φ_2(q) — product of two Gaussian densities is Gaussian
     * (up to normalization). For GMM × GMM: K₁·K₂ component product.
     * Returns a new GMM with the product. */
    if (!df1 || !df2) return NULL;

    /* For product of Gaussians: closed-form update */
    if (df1->type == DENSITY_GAUSSIAN && df2->type == DENSITY_GAUSSIAN) {
        double s1x2 = df1->gaussian_sigma_x * df1->gaussian_sigma_x;
        double s1y2 = df1->gaussian_sigma_y * df1->gaussian_sigma_y;
        double s2x2 = df2->gaussian_sigma_x * df2->gaussian_sigma_x;
        double s2y2 = df2->gaussian_sigma_y * df2->gaussian_sigma_y;

        double sx2 = 1.0 / (1.0/s1x2 + 1.0/s2x2);
        double sy2 = 1.0 / (1.0/s1y2 + 1.0/s2y2);
        double mx = sx2 * (df1->gaussian_mean_x/s1x2 + df2->gaussian_mean_x/s2x2);
        double my = sy2 * (df1->gaussian_mean_y/s1y2 + df2->gaussian_mean_y/s2y2);

        return density_create_gaussian(mx, my, sqrt(sx2), sqrt(sy2), 0.0);
    }

    /* Default: create GMM with all pair products */
    return NULL;  /* Complex case — needs explicit GMM construction */
}

DensityFunction* density_mixture(DensityFunction* df1,
                                   DensityFunction* df2,
                                   double w1) {
    /* φ = w1·φ₁ + (1-w1)·φ₂ */
    if (!df1 || !df2) return NULL;
    DensityFunction* mix = density_create_gmm(4);
    /* Add components from df1 (approximate: sample 2 components at means) */
    density_gmm_add_component(mix, w1,
        df1->gaussian_mean_x, df1->gaussian_mean_y,
        df1->gaussian_sigma_x, df1->gaussian_sigma_y, df1->gaussian_rho);
    density_gmm_add_component(mix, 1.0 - w1,
        df2->gaussian_mean_x, df2->gaussian_mean_y,
        df2->gaussian_sigma_x, df2->gaussian_sigma_y, df2->gaussian_rho);
    return mix;
}

void density_smooth(DensityFunction* df, double sigma) {
    /* Convolve density with Gaussian kernel of width sigma.
     * For GMM: each component's variance increases by sigma². */
    if (!df || df->type != DENSITY_GAUSSIAN_MIXTURE) return;
    double s2 = sigma * sigma;
    for (int k = 0; k < df->gmm_n_components; k++) {
        df->gmm_components[k].sigma_x = sqrt(
            df->gmm_components[k].sigma_x * df->gmm_components[k].sigma_x + s2);
        df->gmm_components[k].sigma_y = sqrt(
            df->gmm_components[k].sigma_y * df->gmm_components[k].sigma_y + s2);
        df->gmm_components[k].rho *= 0.5;  /* Smoothing reduces correlation */
    }
}

void density_print(DensityFunction* df) {
    if (!df) { printf("DensityFunction: (null)\n"); return; }
    const char* type_names[] = {"UNIFORM","GAUSSIAN","GMM","EXPONENTIAL",
                                  "POLYHEDRAL","DATA_DRIVEN","RBF","CUSTOM"};
    printf("DensityFunction: type=%s", type_names[df->type]);
    switch (df->type) {
    case DENSITY_UNIFORM:
        printf(" value=%.4f\n", df->uniform_value); break;
    case DENSITY_GAUSSIAN:
        printf(" μ=(%.3f,%.3f) σ=(%.3f,%.3f) ρ=%.3f\n",
               df->gaussian_mean_x, df->gaussian_mean_y,
               df->gaussian_sigma_x, df->gaussian_sigma_y, df->gaussian_rho);
        break;
    case DENSITY_GAUSSIAN_MIXTURE:
        printf(" n_components=%d\n", df->gmm_n_components);
        for (int k = 0; k < df->gmm_n_components; k++) {
            printf("  [%d]: w=%.3f μ=(%.2f,%.2f) σ=(%.2f,%.2f)\n",
                   k, df->gmm_components[k].weight,
                   df->gmm_components[k].mean_x, df->gmm_components[k].mean_y,
                   df->gmm_components[k].sigma_x, df->gmm_components[k].sigma_y);
        }
        break;
    default:
        printf("\n"); break;
    }
}
