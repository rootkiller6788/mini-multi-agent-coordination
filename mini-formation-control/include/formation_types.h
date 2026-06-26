/**
 * @file formation_types.h
 * @brief Core type definitions for multi-agent formation control.
 *
 * Knowledge Coverage: L1 Definitions, L3 Mathematical Structures
 *
 * Curriculum Mapping:
 * - MIT 6.832 Underactuated Robotics
 * - Stanford AA 274A Principles of Robot Autonomy
 * - ETH 263-5900 Multi-Agent Systems
 * - CMU 16-715 Advanced Robot Control
 *
 * References:
 * - Mesbahi & Egerstedt (2010) Graph Theoretic Methods in Multiagent Networks
 * - Oh, Park, & Ahn (2015) A survey of multi-agent formation control, Automatica
 * - Ren & Beard (2008) Distributed Consensus in Multi-vehicle Cooperative Control
 */

#ifndef FORMATION_TYPES_H
#define FORMATION_TYPES_H

#include <stdint.h>
#include <stddef.h>
#include <math.h>

#define FORM_DIM_2D          2
#define FORM_DIM_3D          3
#define FORM_MAX_AGENTS      64
#define FORM_MAX_EDGES       512
#define FORM_MAX_OBSTACLES   64
#define FORM_PI              3.14159265358979323846
#define FORM_EPS             1e-10

/*
 * L1: Agent state in SE(2) or SE(3).
 * For 2D: orientation stored as angle psi.
 * For 3D: orientation is unit quaternion.
 */
typedef struct {
    int    id;
    int    dim;
    double position[FORM_DIM_3D];
    double velocity[FORM_DIM_3D];
    double orientation[4];
    double angular_velocity[3];
    double control_input[FORM_DIM_3D];
    int    is_leader;
    int    neighbor_count;
} AgentState;

/*
 * Communication graph G = (V, E). Laplacian L = D - A.
 * lambda_2 > 0 iff G connected (algebraic connectivity).
 */
typedef struct {
    int    num_agents;
    int    num_edges;
    int    max_agents;
    double adjacency[FORM_MAX_AGENTS][FORM_MAX_AGENTS];
    double degree[FORM_MAX_AGENTS];
    double laplacian[FORM_MAX_AGENTS][FORM_MAX_AGENTS];
    int    edge_list[FORM_MAX_EDGES][2];
    int    is_directed;
} FormationGraph;

/*
 * Framework (G,p): graph + spatial realization.
 * Rigidity matrix R in R^{|E| x d|V|}.
 * Asimow & Roth (1978): infinitesimally rigid iff rank(R)=d|V|-d(d+1)/2.
 */
typedef struct {
    FormationGraph graph;
    int            dim;
    double         positions[FORM_MAX_AGENTS][FORM_DIM_3D];
    double         edge_lengths[FORM_MAX_EDGES];
    double         rigidity_matrix[FORM_MAX_EDGES][FORM_MAX_AGENTS * FORM_DIM_3D];
    int            is_rigid;
    int            is_globally_rigid;
    int            rank_rigidity_matrix;
    int            dof_internal;
} Framework;

/*
 * Virtual structure: agents track rigid virtual body.
 * Lewis & Tan (1997): p_i^d = c(t) + s*R(t)*r_i
 */
typedef struct {
    int    num_agents;
    int    dim;
    char   name[64];
    double shape[FORM_MAX_AGENTS][FORM_DIM_3D];
    double scale;
    double trajectory_center[FORM_DIM_3D];
    double trajectory_velocity[FORM_DIM_3D];
    double trajectory_acceleration[FORM_DIM_3D];
} VirtualStructure;

/*
 * Formation potential: V(p)=(1/4)*sum(||p_i-p_j||^2-d*^2)^2
 */
typedef struct {
    int    num_agents;
    int    dim;
    double potential_value;
    double gradient[FORM_MAX_AGENTS][FORM_DIM_3D];
    double hessian[FORM_MAX_AGENTS * FORM_DIM_3D][FORM_MAX_AGENTS * FORM_DIM_3D];
} FormationPotential;

/*
 * Collision avoidance barrier: B(p)=sum b(||p_i-p_j||)
 */
typedef struct {
    double r_min;
    double r_safe;
    double k_barrier;
    double barrier_value;
    double gradient[FORM_MAX_AGENTS][FORM_DIM_3D];
} CollisionBarrier;

/*
 * L2: Consensus protocol. x_dot = -L x.
 * Discrete: x[k+1] = (I - eps*L) x[k].
 */
typedef struct {
    double weights[FORM_MAX_AGENTS][FORM_MAX_AGENTS];
    double alpha;
    double lambda2;
    double convergence_rate;
    int    is_averaging;
    int    is_max_consensus;
    int    is_discrete_time;
    double step_size;
} ConsensusProtocol;

/*
 * Rigidity matrix decomposition. omega^T R = 0 = equilibrium stress.
 */
typedef struct {
    double R[FORM_MAX_EDGES][FORM_MAX_AGENTS * FORM_DIM_3D];
    double null_space[FORM_MAX_AGENTS * FORM_DIM_3D][FORM_MAX_AGENTS * FORM_DIM_3D];
    double stress_vector[FORM_MAX_EDGES];
    int    rank;
    int    nullity;
    int    num_independent_edges;
} RigidityMatrix;

/*
 * Lyapunov certificate: V_dot = -k*||grad V||^2 <= 0.
 * LaSalle: convergence to critical points of V.
 */
typedef struct {
    double V;
    double V_dot;
    int    is_negative_def;
    int    is_zero_at_goal;
    int    is_radially_unbounded;
    double convergence_rate_estimate;
} FormationLyapunov;

/*
 * L3: SE(2) = R^2 semidirect SO(2).
 */
typedef struct {
    double rotation_matrix[2][2];
    double translation[2];
} SE2Transform;

/*
 * SE(3) = R^3 semidirect SO(3).
 */
typedef struct {
    double rotation_matrix[3][3];
    double translation[3];
    double quaternion[4];
} SE3Transform;

/*
 * Stress matrix Omega (Connelly 1982, 2005).
 * PSD + rank = n-d-1 => universally rigid.
 */
typedef struct {
    double omega[FORM_MAX_EDGES];
    double stress_matrix[FORM_MAX_AGENTS][FORM_MAX_AGENTS];
    int    rank;
    int    is_PSD;
    int    target_rank;
} StressMatrix;

/*
 * Incidence matrix B: |V|x|E|. L = B W B^T.
 */
typedef struct {
    double B[FORM_MAX_AGENTS][FORM_MAX_EDGES];
    double W[FORM_MAX_EDGES];
    int    num_vertices;
    int    num_edges;
} IncidenceMatrix;

/*
 * Bearing rigidity (Zhao & Zelazo, IEEE TAC 2016).
 */
typedef struct {
    double bearings[FORM_MAX_EDGES][FORM_DIM_3D];
    double bearing_rigidity_matrix[FORM_MAX_EDGES*FORM_DIM_3D][FORM_MAX_AGENTS*FORM_DIM_3D];
    int    rank_bearing;
    int    is_bearing_rigid;
} BearingStructure;

/* === Function Declarations === */

void agent_state_init(AgentState *a, int id, int dim, double px, double py, double pz, int lead);
void agent_state_copy(const AgentState *src, AgentState *dst);
void agent_state_integrate_euler(AgentState *a, double dt);
int  agent_state_distance(const AgentState *a, const AgentState *b, double *dist);

void formation_graph_init(FormationGraph *g, int n);
int  formation_graph_add_edge(FormationGraph *g, int i, int j, double w);
int  formation_graph_remove_edge(FormationGraph *g, int i, int j);
void formation_graph_build_laplacian(FormationGraph *g);
double formation_graph_algebraic_connectivity(const FormationGraph *g);
int  formation_graph_is_connected(const FormationGraph *g);
void formation_graph_spanning_tree(const FormationGraph *g, FormationGraph *tree);
void formation_graph_complete(FormationGraph *g, int n);
void formation_graph_ring(FormationGraph *g, int n);
void formation_graph_star(FormationGraph *g, int n, int center);
void formation_graph_line(FormationGraph *g, int n);

void framework_init(Framework *fw, int n, int dim);
void framework_set_position(Framework *fw, int idx, double px, double py, double pz);
void framework_set_edge_length(Framework *fw, int e, double len);
void framework_build_rigidity_matrix(Framework *fw);
int  framework_is_infinitesimally_rigid(const Framework *fw);
int  framework_is_globally_rigid(const Framework *fw);
void framework_rigid_body_transform(Framework *fw, const SE3Transform *T);
double framework_formation_error(const Framework *fw, const double desired[]);

void virtual_structure_init(VirtualStructure *vs, int n, int dim);
void virtual_structure_set_shape_polygon(VirtualStructure *vs, int n, double r);
void virtual_structure_set_shape_line(VirtualStructure *vs, int n, double s);
void virtual_structure_set_shape_v(VirtualStructure *vs, int n, double s);
void virtual_structure_update_trajectory(VirtualStructure *vs,
    double cx, double cy, double cz, double vx, double vy, double vz,
    double ax, double ay, double az);
void virtual_structure_get_desired_position(const VirtualStructure *vs,
    int idx, double *px, double *py, double *pz);

void formation_potential_eval(const Framework *fw, FormationPotential *pot);
void formation_potential_gradient(const Framework *fw, FormationPotential *pot);
double formation_potential_line_search(const Framework *fw,
    const double dir[][FORM_DIM_3D], double amax);
void collision_barrier_init(CollisionBarrier *cb, double rmin, double rsafe, double k);
void collision_barrier_eval(const AgentState agents[], int n, CollisionBarrier *cb);
int  collision_barrier_check(const AgentState agents[], int n, double rmin);

void consensus_protocol_init(ConsensusProtocol *cp, double alpha);
void consensus_protocol_set_weights_from_graph(ConsensusProtocol *cp, const FormationGraph *g);
void consensus_protocol_step(const ConsensusProtocol *cp, const double x[], int n, double *xdot);
double consensus_protocol_convergence_time(const ConsensusProtocol *cp, double eps);
void consensus_average(const FormationGraph *g, const double init[], double conv[],
    double dt, int steps, double tol);

void rigidity_matrix_build(const Framework *fw, RigidityMatrix *rm);
int  rigidity_matrix_rank(RigidityMatrix *rm);
int  rigidity_matrix_check_laman_2d(const Framework *fw);
int  rigidity_matrix_check_henneberg_buildable(const Framework *fw);
void stress_matrix_build(const Framework *fw, const RigidityMatrix *rm, StressMatrix *sm);
int  stress_matrix_is_equilibrium(const Framework *fw, const StressMatrix *sm, double tol);
int  stress_matrix_global_rigidity_test(const StressMatrix *sm, int n, int dim);
void bearing_rigidity_build(const Framework *fw, BearingStructure *bs);
int  bearing_rigidity_check(const BearingStructure *bs);

void formation_lyapunov_eval(const FormationPotential *pot, FormationLyapunov *lyap);
int  formation_lyapunov_stable(const FormationLyapunov *lyap);
int  formation_lyapunov_asymptotically_stable(const FormationLyapunov *lyap, double *rate);
void formation_lyapunov_estimate_ROA(const Framework *fw, const FormationPotential *pot,
    double *roa);

void se2_identity(SE2Transform *T);
void se2_from_angle(SE2Transform *T, double theta);
void se2_compose(const SE2Transform *T1, const SE2Transform *T2, SE2Transform *R);
void se2_inverse(const SE2Transform *T, SE2Transform *inv);
void se2_transform_point(const SE2Transform *T, double px, double py, double *qx, double *qy);
void se3_identity(SE3Transform *T);
void se3_from_quaternion(SE3Transform *T, double qw, double qx, double qy, double qz,
    double tx, double ty, double tz);
void se3_transform_point(const SE3Transform *T, double px, double py, double pz,
    double *qx, double *qy, double *qz);

void mat_vec_mul(const double *A, int rs, int cs, const double *x, double *y);
double vec_norm(const double *v, int n);
void vec_normalize(double *v, int n);
double vec_dot(const double *a, const double *b, int n);
void vec_cross(const double *a, const double *b, double *c);
int  matrix_rank_svd(const double *A, int rs, int cs, double tol);
void matrix_transpose(const double *A, int rs, int cs, double *AT);
void eigen_power_iter(const double *A, int n, int maxit, double tol, double *lam, double *v);
void gram_schmidt_proc(double *vecs, int n, int k);

#endif /* FORMATION_TYPES_H */
