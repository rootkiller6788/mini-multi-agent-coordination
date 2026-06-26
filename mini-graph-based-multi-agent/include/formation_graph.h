#ifndef FORMATION_GRAPH_H
#define FORMATION_GRAPH_H

#include "agent_graph.h"

/* ============================================================================
 * Formation Control with Graph Rigidity
 *
 * Formation control uses graph-theoretic concepts (rigidity, persistence)
 * to maintain desired geometric relationships between agents. The graph
 * encodes desired inter-agent distances, bearings, or positions.
 *
 * References:
 *   Anderson, Yu, Fidan & Hendrickx, "Rigid Graph Control Architectures
 *     for Autonomous Formations" (2008)
 *   Olfati-Saber & Murray, "Graph Rigidity and Distributed Formation
 *     Control" (2002) — gradient-based formation stabilization
 *   Krick, Broucke & Francis, "Stabilization of Infinitesimally Rigid
 *     Formations" (2009) — bearing-only formations
 *   Hendrickx, Anderson, Delvenne & Blondel, "Directed Graphs for the
 *     Analysis of Rigidity and Persistence" (2007)
 *   Laman, "On Graphs and Rigidity of Plane Skeletal Structures" (1970)
 * ============================================================================ */

/* --- Formation Types --- */

typedef enum {
    FORMATION_DISTANCE_BASED = 0,   /* Distance constraints between agents */
    FORMATION_BEARING_BASED = 1,    /* Bearing (angle) constraints */
    FORMATION_POSITION_BASED = 2,   /* Absolute position targets */
    FORMATION_DISPLACEMENT_BASED = 3,/* Relative displacement vectors */
    FORMATION_ANGLE_BASED = 4,      /* Internal angle constraints */
    FORMATION_RIGID = 5,            /* Rigid transformation preservation */
    FORMATION_AFFINE = 6            /* Affine transformation preservation */
} FormationType;

/* --- Desired Formation Shapes --- */

typedef enum {
    SHAPE_LINE = 0,
    SHAPE_CIRCLE = 1,
    SHAPE_V = 2,
    SHAPE_WEDGE = 3,
    SHAPE_DIAMOND = 4,
    SHAPE_RECTANGLE = 5,
    SHAPE_HEXAGON = 6,
    SHAPE_TRIANGLE = 7,
    SHAPE_SQUARE = 8,
    SHAPE_CUSTOM = 9,
    SHAPE_LATTICE = 10,
    SHAPE_SPIRAL = 11
} FormationShape;

/* --- Rigidity Classification --- */

typedef enum {
    RIGIDITY_FLEXIBLE = 0,      /* Non-rigid, can deform */
    RIGIDITY_RIGID = 1,         /* Rigid (locally) */
    RIGIDITY_GLOBALLY_RIGID = 2,/* Globally rigid */
    RIGIDITY_REDUNDANTLY = 3,   /* Redundantly rigid */
    RIGIDITY_MINIMALLY = 4      /* Minimally rigid (isostatic) */
} RigidityClass;

/* --- Distance Constraint --- */

typedef struct {
    int agent_i;                /* First agent */
    int agent_j;                /* Second agent */
    double desired_distance;    /* Target distance dij* */
    double current_distance;    /* Current measured distance */
    double error;               /* dij - dij* */
    double stiffness;           /* Spring constant k_ij */
    double damping;             /* Damping coefficient b_ij */
} DistanceConstraint;

/* --- Bearing Constraint --- */

typedef struct {
    int agent_i;
    int agent_j;
    double desired_bearing;     /* Target bearing angle (radians) */
    double current_bearing;
    double error;
    double gain;
} BearingConstraint;

/* --- Formation Specification --- */

typedef struct {
    FormationType type;
    FormationShape shape;

    /* Constraints */
    DistanceConstraint* dist_constraints;
    int n_dist_constraints;
    int dist_capacity;

    BearingConstraint* bearing_constraints;
    int n_bearing_constraints;
    int bearing_capacity;

    /* Shape parameters */
    double scale;               /* Overall formation scale */
    double rotation;            /* Global rotation (radians) */
    double centroid[3];         /* Formation centroid */
    double spacing;             /* Inter-agent spacing for regular shapes */
    int rows, cols;             /* Lattice dimensions */

    /* Desired positions (for position-based) */
    double** desired_positions; /* [n_agents][dim] */
    int n_desired;

    /* Rigidity */
    RigidityClass rigidity;
    int n_edges_rigid;          /* Number of edges in rigid framework */
    int dof;                    /* Degrees of freedom */
    double rigidity_matrix_rank;/* Rank of rigidity matrix */

    /* Performance */
    double total_error;         /* Sum of all constraint errors */
    double max_error;           /* Worst constraint error */
    double rms_error;           /* Root-mean-square constraint error */
    double formation_energy;    /* Total potential energy */
} FormationSpec;

/* ============================================================================
 * API: Formation Control Functions
 * ============================================================================ */

/* Formation lifecycle */
FormationSpec* formation_create(FormationType type, FormationShape shape, int n_agents);
void formation_free(FormationSpec* form);
void formation_reset_errors(FormationSpec* form);

/* Shape definitions */
void formation_define_line(FormationSpec* form, double spacing);
void formation_define_circle(FormationSpec* form, double radius);
void formation_define_v_shape(FormationSpec* form, double spacing, double angle);
void formation_define_wedge(FormationSpec* form, double spacing, double angle, int levels);
void formation_define_diamond(FormationSpec* form, double side);
void formation_define_rectangle(FormationSpec* form, int rows, int cols,
                                 double row_spacing, double col_spacing);
void formation_define_hexagon(FormationSpec* form, double radius);
void formation_define_lattice(FormationSpec* form, int rows, int cols, double spacing);
void formation_define_spiral(FormationSpec* form, double start_r, double growth, int turns);
void formation_define_custom(FormationSpec* form, const double** positions, int n);

/* Constraint management */
int formation_add_distance_constraint(FormationSpec* form, int i, int j,
                                       double d_desired, double stiffness);
int formation_add_bearing_constraint(FormationSpec* form, int i, int j,
                                      double b_desired, double gain);
void formation_remove_constraint(FormationSpec* form, int idx);
void formation_set_all_distances_from_positions(FormationSpec* form,
                                                  const double** positions, int n);

/* Distance-based control */
void formation_distance_gradient(FormationSpec* form, AgentGraph* graph, double dt);
void formation_distance_potential(FormationSpec* form, AgentGraph* graph, double dt);

/* Bearing-based control (requires at least 2D) */
void formation_bearing_control(FormationSpec* form, AgentGraph* graph, double dt);

/* Displacement-based control */
void formation_displacement_consensus(FormationSpec* form, AgentGraph* graph, double dt);

/* Rigidity analysis */
RigidityClass formation_check_rigidity(const FormationSpec* form, const AgentGraph* graph);
bool formation_is_infinitesimally_rigid(const FormationSpec* form, const AgentGraph* graph);
bool formation_is_globally_rigid(const FormationSpec* form, const AgentGraph* graph);
int formation_dof_count(const FormationSpec* form, int n_agents, int dim);
bool formation_is_minimally_rigid(const FormationSpec* form, const AgentGraph* graph);
double formation_rigidity_eigenvalue(const FormationSpec* form, const AgentGraph* graph);

/* Laman's condition: |E| = 2|V| - 3 for minimal rigidity in 2D */
bool formation_check_laman_condition(const FormationSpec* form, const AgentGraph* graph);

/* Persistence (directed graph rigidity) */
bool formation_is_persistent(const FormationSpec* form, const AgentGraph* graph);
bool formation_is_minimally_persistent(const FormationSpec* form, const AgentGraph* graph);

/* Formation error computation */
void formation_compute_errors(FormationSpec* form, const AgentGraph* graph);
double formation_potential_energy(const FormationSpec* form, const AgentGraph* graph);
double formation_local_energy(const FormationSpec* form, int agent_id,
                               const AgentGraph* graph);

/* Rigidity matrix construction */
void formation_build_rigidity_matrix(const FormationSpec* form, const AgentGraph* graph,
                                      double** R, int* rows, int* cols);
double formation_rigidity_rank(const double** R, int rows, int cols);

/* Utilities */
void formation_print_spec(const FormationSpec* form);
void formation_print_errors(const FormationSpec* form);
void formation_export_positions(const AgentGraph* graph, const char* filename);

#endif /* FORMATION_GRAPH_H */