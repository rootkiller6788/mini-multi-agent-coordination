#ifndef COVERAGE_DENSITY_H
#define COVERAGE_DENSITY_H

#include "coverage_core.h"

/* ============================================================================
 * Density Functions and Spatial Distributions for Coverage Control
 *
 * The density function φ(q) : Ω → ℝ⁺ represents the relative importance
 * or probability of events at each point q in the domain Ω.
 *
 * Key concepts:
 *   - φ(q) determines where agents should concentrate sensing resources
 *   - ∫_Ω φ(q) dq  normalizes to total mass
 *   - Centroid weighted by φ: C_{V_i} = ∫_{V_i} q φ(q) dq / ∫_{V_i} φ(q) dq
 *
 * Applications:
 *   - Environmental monitoring: φ ∝ pollution concentration
 *   - Surveillance: φ ∝ probability of intrusion
 *   - Search and Rescue: φ ∝ survivor location likelihood
 *   - Wildfire monitoring: φ ∝ fire risk index
 *
 * This module provides parameterized density functions, density estimation
 * from data, and adaptive online density learning.
 * ============================================================================ */

/* --- L1: Density Function Types --- */

typedef enum {
    DENSITY_UNIFORM = 0,        /* φ(q) = c */
    DENSITY_GAUSSIAN = 1,       /* φ(q) ∝ exp(-½(q-μ)ᵀΣ⁻¹(q-μ)) */
    DENSITY_GAUSSIAN_MIXTURE = 2, /* φ(q) = Σ w_k N(q|μ_k, Σ_k) */
    DENSITY_EXPONENTIAL = 3,    /* φ(q) ∝ exp(-||q-μ||/β) */
    DENSITY_POLYHEDRAL = 4,     /* Piecewise constant on subregions */
    DENSITY_DATA_DRIVEN = 5,    /* Learned from point cloud / samples */
    DENSITY_RBF_NETWORK = 6,    /* φ(q) = Σ w_k exp(-γ||q-c_k||²) */
    DENSITY_CUSTOM = 7          /* User-supplied callback */
} DensityType;

/** Gaussian component for Gaussian mixture models */
typedef struct {
    double weight;               /* Component weight Σw_k = 1 */
    double mean_x, mean_y;       /* Mean μ */
    double sigma_x, sigma_y;     /* Standard deviations */
    double rho;                  /* Correlation coefficient (-1..1) */
} GaussianComponent;

/** RBF network node */
typedef struct {
    double center_x, center_y;   /* Center c_k */
    double weight;               /* Weight w_k */
    double gamma;                /* Width parameter γ */
} RBFNode;

/** Density function representation — all possible parameterizations */
typedef struct {
    DensityType type;
    
    /* Uniform */
    double uniform_value;
    
    /* Single Gaussian */
    double gaussian_mean_x, gaussian_mean_y;
    double gaussian_sigma_x, gaussian_sigma_y;
    double gaussian_rho;
    
    /* Gaussian Mixture */
    GaussianComponent* gmm_components;
    int gmm_n_components;
    int gmm_capacity;
    
    /* Exponential */
    double exp_mean_x, exp_mean_y;
    double exp_beta;
    
    /* Polyhedral */
    double* polyhedral_regions;    /* n × 5 array: (xmin,xmax,ymin,ymax,value) */
    int polyhedral_n_regions;
    
    /* RBF Network */
    RBFNode* rbf_nodes;
    int rbf_n_nodes;
    int rbf_capacity;
    
    /* Data-driven: kernel density estimate */
    double* kde_points_x;
    double* kde_points_y;
    int kde_n_points;
    double kde_bandwidth;
    
    /* Custom callback */
    double (*custom_phi)(double x, double y, void* data);
    void* custom_data;
    
    /* Cached total mass */
    double total_mass;
    bool mass_cache_valid;
    
    /* Domain for evaluation */
    double x_min, x_max;
    double y_min, y_max;
} DensityFunction;

/* --- L2: Density Function API --- */

/** Create a uniform density function */
DensityFunction* density_create_uniform(double value);

/** Create a single Gaussian density function */
DensityFunction* density_create_gaussian(double mx, double my,
                                           double sx, double sy, double rho);

/** Create a Gaussian mixture model density */
DensityFunction* density_create_gmm(int n_components);

/** Create an RBF network density */
DensityFunction* density_create_rbf(int n_nodes);

/** Create exponential decay density around a point */
DensityFunction* density_create_exponential(double mx, double my, double beta);

/** Create polyhedral (piecewise-constant) density */
DensityFunction* density_create_polyhedral(int n_regions);

/** Create density from data points (KDE) */
DensityFunction* density_create_kde(double* xs, double* ys, int n,
                                      double bandwidth);

/** Free density function */
void density_free(DensityFunction* df);

/** Evaluate φ(x,y) — the density value at a point */
double density_evaluate(DensityFunction* df, double x, double y);

/** Evaluate density at multiple points (vectorized) */
void density_evaluate_batch(DensityFunction* df,
                              double* xs, double* ys, int n,
                              double* out);

/** Gradient of log-density ∇log φ(x,y) */
void density_log_gradient(DensityFunction* df, double x, double y,
                           double* gx, double* gy);

/** Hessian of log-density (for Laplace approximation) */
void density_log_hessian(DensityFunction* df, double x, double y,
                           double* h11, double* h12, double* h22);

/* --- GMM Operations --- */

/** Add a component to GMM */
void density_gmm_add_component(DensityFunction* df,
                                 double w, double mx, double my,
                                 double sx, double sy, double rho);

/** Normalize GMM weights to sum to 1 */
void density_gmm_normalize(DensityFunction* df);

/** Sample a point from the GMM distribution using inverse transform */
void density_gmm_sample(DensityFunction* df, double* x, double* y);

/** Fit GMM using Expectation-Maximization (EM) algorithm */
void density_gmm_fit_em(DensityFunction* df,
                          double* xs, double* ys, int n,
                          int max_iters, double tol);

/* --- RBF Operations --- */

/** Add a node to RBF network */
void density_rbf_add_node(DensityFunction* df,
                            double cx, double cy, double w, double gamma);

/** Fit RBF weights using least squares on point samples */
void density_rbf_fit(DensityFunction* df,
                       double* xs, double* ys,
                       double* values, int n);

/* --- KDE Operations --- */

/** Kernel Density Estimate at a point using Gaussian kernel */
double density_kde_evaluate(DensityFunction* df, double x, double y);

/** Bandwidth selection using Silverman's rule of thumb */
double density_kde_silverman_bandwidth(double* xs, double* ys, int n);

/** Adaptive KDE bandwidth per point (Abramson method) */
void density_kde_adaptive_bandwidth(DensityFunction* df);

/* --- L3: Integration and Normalization --- */

/** Integrate density over entire domain (adaptive Gauss-Legendre) */
double density_integrate(DensityFunction* df,
                           double xmin, double xmax,
                           double ymin, double ymax);

/** Normalize density so ∫φ = 1 over domain */
void density_normalize(DensityFunction* df,
                         double xmin, double xmax,
                         double ymin, double ymax);

/** Compute Kullback-Leibler divergence D_KL(φ₁||φ₂) */
double density_kl_divergence(DensityFunction* df1,
                               DensityFunction* df2,
                               double xmin, double xmax,
                               double ymin, double ymax,
                               int grid_n);

/** Compute Jensen-Shannon divergence JSD(φ₁,φ₂) */
double density_js_divergence(DensityFunction* df1,
                               DensityFunction* df2,
                               double xmin, double xmax,
                               double ymin, double ymax,
                               int grid_n);

/* --- L4: Density Transport and Evolution --- */

/** Advection of density field under velocity field (u,v):
 *  ∂φ/∂t + ∇·(φ·(u,v)) = 0
 *  Uses finite volume upwind scheme */
void density_advect(DensityFunction* df,
                      double* velocity_x, double* velocity_y,
                      int nx, int ny, double dt,
                      double* new_field);

/** Diffusion of density: ∂φ/∂t = D·∇²φ
 *  Explicit finite difference scheme */
void density_diffuse(DensityFunction* df,
                       double diffusivity, double dt,
                       int nx, int ny,
                       double* new_field);

/** Heat equation: ∂φ/∂t = α ∇²φ
 *  Crank-Nicolson semi-implicit scheme (1D for simplicity) */
void density_heat_equation_1d(double* phi, int n,
                                double alpha, double dx, double dt,
                                double* phi_new);

/* --- L5: Density Learning and Adaptation --- */

/** Update density online using recursive Bayesian update:
 *  φ_{t+1}(q) ∝ φ_t(q) · likelihood(observation | q) */
void density_bayesian_update(DensityFunction* df,
                               double obs_x, double obs_y,
                               double obs_likelihood_sigma);

/** Learn density from streaming observations using online KDE */
void density_online_kde_update(DensityFunction* df,
                                 double new_x, double new_y,
                                 double learning_rate);

/** Forgetting factor for time-varying densities:
 *  φ_t(q) = (1-γ) φ_{t-1}(q) + γ φ_obs(q) */
void density_forgetting_update(DensityFunction* df,
                                 DensityFunction* df_obs,
                                 double gamma);

/* --- L6: Information-Theoretic Density Metrics --- */

/** Entropy of density: H(φ) = -∫ φ(q) log φ(q) dq */
double density_entropy(DensityFunction* df,
                         double xmin, double xmax,
                         double ymin, double ymax,
                         int grid_n);

/** Fisher information matrix for Gaussian component */
void density_fisher_information_gaussian(double mx, double my,
                                           double sx, double sy,
                                           double* I);

/** Expected Fisher information for coverage allocation */
double density_coverage_fisher(DensityFunction* df,
                                 CoverageAgent* agents, int n_agents,
                                 VoronoiCell* cells);

/* --- Utility --- */

/** Create a density that is the product of two independent densities */
DensityFunction* density_product(DensityFunction* df1,
                                   DensityFunction* df2);

/** Create a density that is the weighted sum (mixture) */
DensityFunction* density_mixture(DensityFunction* df1,
                                   DensityFunction* df2,
                                   double w1);

/** Convolve density with Gaussian kernel (smoothing) */
void density_smooth(DensityFunction* df, double sigma);

/** Print density function summary */
void density_print(DensityFunction* df);

#endif
