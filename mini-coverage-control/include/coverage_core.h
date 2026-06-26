#ifndef COVERAGE_CORE_H
#define COVERAGE_CORE_H

#include <stdbool.h>
#include <stddef.h>

/* ============================================================================
 * Coverage Control Theory — Core Types and Definitions
 *
 * Based on foundational works:
 *   Cortés, Martínez, Karataş, Bullo (2004) "Coverage Control for Mobile
 *     Sensing Networks" — IEEE Trans. Robotics & Automation
 *   Okabe, Boots, Sugihara, Chiu (2000) "Spatial Tessellations: Concepts and
 *     Applications of Voronoi Diagrams" — Wiley
 *   Lloyd (1982) "Least Squares Quantization in PCM" — IEEE Trans. Info. Theory
 *   Du, Faber, Gunzburger (1999) "Centroidal Voronoi Tessellations" — SIAM Rev.
 *   Schwager, Rus, Slotine (2009) "Decentralized, Adaptive Coverage Control"
 *     — Int. J. Robotics Research
 * ============================================================================ */

/* --- L1: Core Definitions --- */

/** Type of geometric region for coverage domain */
typedef enum {
    REGION_CONVEX_POLYGON = 0,   /* Convex polygon defined by vertices */
    REGION_RECTANGLE = 1,        /* Axis-aligned rectangle */
    REGION_CIRCLE = 2,           /* Circular region */
    REGION_UNION = 3,            /* Union of sub-regions */
    REGION_CUSTOM = 4            /* Arbitrary user-defined region */
} CoverageRegionType;

/** Partitioning strategy for coverage */
typedef enum {
    VORONOI_EUCLIDEAN = 0,       /* Standard Euclidean Voronoi partition */
    VORONOI_GEODESIC = 1,        /* Geodesic distance Voronoi (on manifolds) */
    VORONOI_WEIGHTED = 2,        /* Multiplicatively weighted Voronoi */
    VORONOI_POWER = 3,           /* Power diagram (additive weights) */
    VORONOI_ANISOTROPIC = 4      /* Direction-dependent distance Voronoi */
} VoronoiType;

/** Generator (agent) state at a point in the domain */
typedef struct {
    int id;                      /* Unique agent identifier */
    double x;                    /* Position x-coordinate */
    double y;                    /* Position y-coordinate */
    double vx;                   /* Velocity x-component */
    double vy;                   /* Velocity y-component */
    double sensing_radius;       /* Maximum sensing/communication range */
    double weight;               /* Agent weight (heterogeneous capability) */
    double energy;               /* Remaining energy budget */
    bool active;                 /* Whether agent is currently active */
} CoverageAgent;

/** Voronoi cell associated with a single generator */
typedef struct {
    int generator_id;            /* ID of owning generator */
    CoverageAgent* generator;    /* Pointer to owning agent */
    int n_vertices;              /* Number of vertices in cell polygon */
    double* vertices_x;          /* X coordinates of cell vertices */
    double* vertices_y;          /* Y coordinates of cell vertices */
    double centroid_x;           /* Centroid x-coordinate */
    double centroid_y;           /* Centroid y-coordinate */
    double mass;                 /* Total density mass in cell */
    double area;                 /* Cell area */
    double perimeter;            /* Cell perimeter */
    int* neighbor_ids;           /* IDs of neighboring cells' generators */
    int n_neighbors;             /* Number of Delaunay neighbors */
} VoronoiCell;

/** Coverage environment / domain specification */
typedef struct {
    CoverageRegionType type;     /* Type of region */
    int n_vertices;              /* Number of boundary vertices */
    double* boundary_x;          /* X coordinates of boundary */
    double* boundary_y;          /* Y coordinates of boundary */
    double x_min, x_max;         /* Bounding box */
    double y_min, y_max;
    double area;                 /* Total domain area */
    double* density_field;       /* Discretized density function values */
    int density_grid_nx;         /* Density grid resolution x */
    int density_grid_ny;         /* Density grid resolution y */
    double dx, dy;               /* Grid spacing */
    bool density_uniform;        /* Whether density is uniform */
} CoverageDomain;

/** Coverage cost functional types (locational optimization) */
typedef enum {
    COST_CENTROIDAL = 0,         /* H(P,V) = Σ∫_Vi f(||q-pi||) φ(q) dq */
    COST_WEIGHTED_CENTROIDAL = 1,/* Weighted by agent importance */
    COST_DISCRETE = 2,           /* Discrete finite-point coverage */
    COST_POWER_DIAGRAM = 3       /* Power diagram based cost */
} CostFunctionalType;

/** Optimization state for coverage control */
typedef struct {
    CostFunctionalType cost_type;
    double total_cost;           /* Current value of H(P,V) */
    double cost_gradient_norm;   /* ||∂H/∂P|| for convergence check */
    int iteration;               /* Current iteration count */
    double step_size;            /* Gradient descent step size */
    bool converged;              /* Convergence flag */
    double tolerance;            /* Convergence tolerance */
    double* cost_history;        /* History of cost values */
    int history_length;
    int history_capacity;
} CoverageOptimizer;

/* --- L2: Core Concept Structures --- */

/** Locational optimization problem formulation
 *
 *  H(P, V) = Σ_{i=1}^n ∫_{Vi} f(||q - p_i||) φ(q) dq
 *
 *  where: P = {p_1,...,p_n} are generator positions
 *         V = {V_1,...,V_n} is the Voronoi partition
 *         f(||q-p_i||) is the sensing performance function
 *         φ(q) is the density/demand distribution
 */
typedef struct {
    CoverageDomain* domain;      /* Domain to cover */
    int n_agents;               /* Number of agents */
    CoverageAgent* agents;       /* Agent array */
    VoronoiCell* cells;          /* Current Voronoi cells */
    double (*sensing_cost)(double d);  /* f(d) — sensing cost function */
    double (*density)(double x, double y, void* data); /* φ(x,y) */
    void* density_data;          /* User data for density function */
    CoverageOptimizer optimizer; /* Optimization state */
} LocationalProblem;

/** Convergence diagnostics for Lloyd/CVT iterations */
typedef struct {
    double centroid_displacement_max;    /* max ||p_i - C_{V_i}|| */
    double centroid_displacement_mean;
    double energy_decrease;              /* ΔH between iterations */
    double voronoi_quality;             /* Minimum angle quality measure */
    int iterations_to_converge;
    bool converged;
    char* termination_reason;
} ConvergenceDiagnostics;

/* --- L3: Mathematical Structures --- */

/** 2D point/vector with basic operations */
typedef struct {
    double x;
    double y;
} Point2D;

/** Line segment in 2D */
typedef struct {
    Point2D a;
    Point2D b;
} Segment2D;

/** Polygon represented as closed vertex list */
typedef struct {
    int n_vertices;
    Point2D* vertices;
    double area_cache;
    Point2D centroid_cache;
    bool cache_valid;
} Polygon2D;

/** Half-plane: a·x + b·y + c ≤ 0 */
typedef struct {
    double a;     /* x coefficient */
    double b;     /* y coefficient */
    double c;     /* constant term */
} HalfPlane;

/** Convex polygon as intersection of half-planes */
typedef struct {
    int n_half_planes;
    HalfPlane* half_planes;
    Polygon2D* vertex_form;    /* Cached vertex representation */
    bool vertex_cache_valid;
} ConvexPolygonHP;

/* --- Core API: Agent Management --- */

CoverageAgent* coverage_agent_create(int id, double x, double y);
void coverage_agent_free(CoverageAgent* agent);
void coverage_agent_set_sensing_radius(CoverageAgent* agent, double r);
void coverage_agent_move(CoverageAgent* agent, double dx, double dy);
double coverage_agent_distance_to(CoverageAgent* a, CoverageAgent* b);
void coverage_agent_print(CoverageAgent* agent);

/* --- Core API: Voronoi Cell --- */

VoronoiCell* voronoi_cell_create(int generator_id, CoverageAgent* generator);
void voronoi_cell_free(VoronoiCell* cell);
void voronoi_cell_compute_centroid(VoronoiCell* cell,
                                     double (*density)(double x, double y, void*),
                                     void* density_data);
void voronoi_cell_compute_mass(VoronoiCell* cell,
                                 double (*density)(double x, double y, void*),
                                 void* density_data);
bool voronoi_cell_contains_point(VoronoiCell* cell, double x, double y);
int voronoi_cell_find_neighbors(int cell_idx, VoronoiCell* cells, int n_cells,
                                 int* neighbor_buf, int buf_capacity);
void voronoi_cell_print(VoronoiCell* cell);

/* --- Core API: Domain --- */

CoverageDomain* coverage_domain_create_rectangle(double xmin, double xmax,
                                                   double ymin, double ymax);
CoverageDomain* coverage_domain_create_convex(int n, double* xs, double* ys);
CoverageDomain* coverage_domain_create_circle(double cx, double cy, double r,
                                                int n_segments);
void coverage_domain_free(CoverageDomain* domain);
bool coverage_domain_contains(CoverageDomain* domain, double x, double y);
void coverage_domain_set_uniform_density(CoverageDomain* domain);
void coverage_domain_set_gaussian_density(CoverageDomain* domain,
                                            double cx, double cy,
                                            double sigma_x, double sigma_y);
void coverage_domain_set_density_grid(CoverageDomain* domain, int nx, int ny);
double coverage_domain_sample_density(CoverageDomain* domain, double x, double y);
void coverage_domain_print(CoverageDomain* domain);

/* --- Core API: Locational Optimization --- */

LocationalProblem* locational_problem_create(CoverageDomain* domain, int n_agents);
void locational_problem_free(LocationalProblem* prob);
void locational_problem_set_sensing_cost(LocationalProblem* prob,
                                           double (*f)(double));
void locational_problem_set_density(LocationalProblem* prob,
                                      double (*phi)(double, double, void*),
                                      void* data);
void locational_problem_init_random(LocationalProblem* prob);
void locational_problem_init_grid(LocationalProblem* prob, int nx, int ny);
double locational_problem_evaluate_cost(LocationalProblem* prob);
void locational_problem_compute_voronoi(LocationalProblem* prob);
void locational_problem_print(LocationalProblem* prob);

/* --- Core API: Coverage Optimizer --- */

CoverageOptimizer* coverage_optimizer_create(CostFunctionalType type);
void coverage_optimizer_free(CoverageOptimizer* opt);
void coverage_optimizer_record_cost(CoverageOptimizer* opt, double cost);
bool coverage_optimizer_check_convergence(CoverageOptimizer* opt);
void coverage_optimizer_print(CoverageOptimizer* opt);

#endif
