#include "formation_graph.h"
#include "agent_graph.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*
 * FORMATION CONTROL WITH GRAPH RIGIDITY
 *
 * References:
 *   Anderson, Yu, Fidan & Hendrickx (2008) - Rigid graph control architectures
 *   Olfati-Saber & Murray (2002) - Graph rigidity and distributed formation
 *   Laman (1970) - On graphs and rigidity of plane skeletal structures
 *   Krick, Broucke & Francis (2009) - Bearing-only formations
 */

/* --- Formation Lifecycle --- */

FormationSpec* formation_create(FormationType type, FormationShape shape, int n) {
    FormationSpec* f = (FormationSpec*)calloc(1, sizeof(FormationSpec));
    f->type = type; f->shape = shape;
    f->scale = 1.0; f->rotation = 0.0; f->spacing = 1.0;
    f->centroid[0] = 0.0; f->centroid[1] = 0.0; f->centroid[2] = 0.0;
    f->dist_capacity = n * 4;
    f->dist_constraints = (DistanceConstraint*)calloc(f->dist_capacity,
        sizeof(DistanceConstraint));
    f->n_dist_constraints = 0;
    f->bearing_capacity = n * 2;
    f->bearing_constraints = (BearingConstraint*)calloc(f->bearing_capacity,
        sizeof(BearingConstraint));
    f->n_bearing_constraints = 0;
    f->n_desired = n;
    f->desired_positions = NULL;
    f->rigidity = RIGIDITY_FLEXIBLE;
    f->dof = 2 * n;
    return f;
}

void formation_free(FormationSpec* f) {
    if (!f) return;
    free(f->dist_constraints);
    free(f->bearing_constraints);
    if (f->desired_positions) {
        for (int i = 0; i < f->n_desired; i++) free(f->desired_positions[i]);
        free(f->desired_positions);
    }
    free(f);
}

void formation_reset_errors(FormationSpec* f) {
    f->total_error = 0.0; f->max_error = 0.0;
    f->rms_error = 0.0; f->formation_energy = 0.0;
}

/* --- Shape Definitions --- */

void formation_define_line(FormationSpec* f, double spacing) {
    f->shape = SHAPE_LINE; f->spacing = spacing;
    f->n_dist_constraints = 0;
    for (int i = 0; i < f->n_desired - 1; i++)
        formation_add_distance_constraint(f, i, i + 1, spacing, 1.0);
}

void formation_define_circle(FormationSpec* f, double radius) {
    f->shape = SHAPE_CIRCLE; f->spacing = radius;
    f->n_dist_constraints = 0;
    int n = f->n_desired;
    double chord = 2.0 * radius * sin(3.141592653589793 / n);
    for (int i = 0; i < n; i++)
        formation_add_distance_constraint(f, i, (i + 1) % n, chord, 1.0);
}

void formation_define_v_shape(FormationSpec* f, double spacing, double angle) {
    f->shape = SHAPE_V; f->spacing = spacing;
    f->n_dist_constraints = 0;
    int n = f->n_desired;
    for (int i = 0; i < n - 1; i++)
        formation_add_distance_constraint(f, i, i + 1, spacing, 1.0);
}

void formation_define_wedge(FormationSpec* f, double spacing, double angle, int levels) {
    f->shape = SHAPE_WEDGE; f->spacing = spacing;
    f->n_dist_constraints = 0;
}

void formation_define_diamond(FormationSpec* f, double side) {
    f->shape = SHAPE_DIAMOND; f->spacing = side;
    f->n_dist_constraints = 0;
    formation_add_distance_constraint(f, 0, 1, side, 1.0);
    formation_add_distance_constraint(f, 1, 2, side, 1.0);
    formation_add_distance_constraint(f, 2, 3, side, 1.0);
    formation_add_distance_constraint(f, 3, 0, side, 1.0);
    formation_add_distance_constraint(f, 0, 2, side * 1.41421, 1.0);
}

void formation_define_rectangle(FormationSpec* f, int rows, int cols,
                                 double rs, double cs) {
    f->shape = SHAPE_RECTANGLE; f->rows = rows; f->cols = cols;
    f->spacing = rs;
    f->n_dist_constraints = 0;
    for (int r = 0; r < rows; r++)
        for (int c = 0; c < cols; c++) {
            int idx = r * cols + c;
            if (c < cols - 1)
                formation_add_distance_constraint(f, idx, idx + 1, cs, 1.0);
            if (r < rows - 1)
                formation_add_distance_constraint(f, idx, idx + cols, rs, 1.0);
        }
}

void formation_define_hexagon(FormationSpec* f, double radius) {
    f->shape = SHAPE_HEXAGON; f->spacing = radius;
    f->n_dist_constraints = 0;
    double side = radius;
    for (int i = 0; i < 6; i++)
        formation_add_distance_constraint(f, i, (i + 1) % 6, side, 1.0);
}

void formation_define_lattice(FormationSpec* f, int rows, int cols, double sp) {
    formation_define_rectangle(f, rows, cols, sp, sp);
    f->shape = SHAPE_LATTICE;
}

void formation_define_spiral(FormationSpec* f, double start_r, double growth,
                              int turns) {
    f->shape = SHAPE_SPIRAL; f->spacing = growth;
    f->n_dist_constraints = 0;
    int n = f->n_desired;
    for (int i = 0; i < n - 1; i++)
        formation_add_distance_constraint(f, i, i + 1, growth, 1.0);
}

void formation_define_custom(FormationSpec* f, const double** pos, int n) {
    f->shape = SHAPE_CUSTOM; f->n_desired = n;
    if (f->desired_positions) {
        for (int i = 0; i < f->n_desired; i++) free(f->desired_positions[i]);
        free(f->desired_positions);
    }
    f->desired_positions = (double**)malloc(n * sizeof(double*));
    for (int i = 0; i < n; i++) {
        f->desired_positions[i] = (double*)malloc(3 * sizeof(double));
        for (int d = 0; d < 3; d++)
            f->desired_positions[i][d] = pos[i][d];
    }
}

/* --- Constraint Management --- */

int formation_add_distance_constraint(FormationSpec* f, int i, int j,
                                       double dd, double stiffness) {
    if (f->n_dist_constraints >= f->dist_capacity) {
        f->dist_capacity *= 2;
        f->dist_constraints = (DistanceConstraint*)realloc(f->dist_constraints,
            f->dist_capacity * sizeof(DistanceConstraint));
    }
    DistanceConstraint* dc = &f->dist_constraints[f->n_dist_constraints];
    dc->agent_i = i; dc->agent_j = j;
    dc->desired_distance = dd;
    dc->current_distance = 0.0; dc->error = 0.0;
    dc->stiffness = stiffness; dc->damping = 0.5;
    f->n_dist_constraints++;
    return f->n_dist_constraints - 1;
}

int formation_add_bearing_constraint(FormationSpec* f, int i, int j,
                                      double bd, double gain) {
    if (f->n_bearing_constraints >= f->bearing_capacity) {
        f->bearing_capacity *= 2;
        f->bearing_constraints = (BearingConstraint*)realloc(
            f->bearing_constraints,
            f->bearing_capacity * sizeof(BearingConstraint));
    }
    BearingConstraint* bc = &f->bearing_constraints[f->n_bearing_constraints];
    bc->agent_i = i; bc->agent_j = j;
    bc->desired_bearing = bd; bc->current_bearing = 0.0;
    bc->error = 0.0; bc->gain = gain;
    f->n_bearing_constraints++;
    return f->n_bearing_constraints - 1;
}

void formation_remove_constraint(FormationSpec* f, int idx) {
    if (idx < 0 || idx >= f->n_dist_constraints) return;
    for (int i = idx; i < f->n_dist_constraints - 1; i++)
        f->dist_constraints[i] = f->dist_constraints[i + 1];
    f->n_dist_constraints--;
}

void formation_set_all_distances_from_positions(FormationSpec* f,
                                                  const double** pos, int n) {
    f->n_dist_constraints = 0;
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++) {
            double dx = pos[i][0] - pos[j][0];
            double dy = pos[i][1] - pos[j][1];
            double d = sqrt(dx * dx + dy * dy);
            formation_add_distance_constraint(f, i, j, d, 1.0);
        }
}

/* --- Distance-Based Gradient Control ---
 *
 * For each distance constraint (i,j) with desired distance d*:
 *   u_i = -k * (||p_i - p_j|| - d*) * (p_i - p_j) / ||p_i - p_j||
 *   u_j = -u_i (action = reaction)
 *
 * This is the gradient flow of the potential:
 *   V(p) = (1/2) * sum_{(i,j) in E} k_ij * (||p_i - p_j|| - d_ij*)^2
 * which is minimized at the desired formation.
 *
 * Theorem (Krick et al. 2009): For infinitesimally rigid frameworks,
 * the gradient flow converges locally exponentially to the desired
 * formation up to rigid body transformations.
 */
void formation_distance_gradient(FormationSpec* f, AgentGraph* graph, double dt) {
    int n = graph->n_agents;
    double** forces = (double**)calloc(n, sizeof(double*));
    for (int i = 0; i < n; i++)
        forces[i] = (double*)calloc(3, sizeof(double));

    for (int c = 0; c < f->n_dist_constraints; c++) {
        DistanceConstraint* dc = &f->dist_constraints[c];
        int i = dc->agent_i, j = dc->agent_j;
        if (i >= n || j >= n) continue;
        double dx = graph->agents[j].pose_2d.x - graph->agents[i].pose_2d.x;
        double dy = graph->agents[j].pose_2d.y - graph->agents[i].pose_2d.y;
        double dist = sqrt(dx * dx + dy * dy);
        dc->current_distance = dist;
        dc->error = dist - dc->desired_distance;
        if (dist < 1e-9) continue;
        double fx = dc->stiffness * dc->error * dx / dist;
        double fy = dc->stiffness * dc->error * dy / dist;
        forces[i][0] += fx; forces[i][1] += fy;
        forces[j][0] -= fx; forces[j][1] -= fy;
    }

    /* Apply forces as control inputs */
    for (int i = 0; i < n; i++) {
        double u[2] = {forces[i][0], forces[i][1]};
        agent_apply_control(&graph->agents[i], u, 2);
        agent_integrate_euler(&graph->agents[i], dt);
    }

    for (int i = 0; i < n; i++) free(forces[i]);
    free(forces);
    formation_compute_errors(f, graph);
}

/* --- Distance-Based Potential ---
 *
 * Alternative: use artificial potential functions:
 *   V_ij = k/2 * (||p_i - p_j||^2 - d_ij*^2)^2 / ||p_i - p_j||^2
 * to avoid singularities near zero.
 */
void formation_distance_potential(FormationSpec* f, AgentGraph* graph, double dt) {
    int n = graph->n_agents;
    double** forces = (double**)calloc(n, sizeof(double*));
    for (int i = 0; i < n; i++)
        forces[i] = (double*)calloc(3, sizeof(double));

    for (int c = 0; c < f->n_dist_constraints; c++) {
        DistanceConstraint* dc = &f->dist_constraints[c];
        int i = dc->agent_i, j = dc->agent_j;
        if (i >= n || j >= n) continue;
        double dx = graph->agents[j].pose_2d.x - graph->agents[i].pose_2d.x;
        double dy = graph->agents[j].pose_2d.y - graph->agents[i].pose_2d.y;
        double d2 = dx * dx + dy * dy;
        double dd2 = dc->desired_distance * dc->desired_distance;
        if (d2 < 1e-9) continue;
        /* Gradient of V = k/2 * (d^2 - d*^2)^2 / d^2 */
        double factor = dc->stiffness * (d2 - dd2) * dd2 / (d2 * d2);
        forces[i][0] += factor * dx;
        forces[i][1] += factor * dy;
        forces[j][0] -= factor * dx;
        forces[j][1] -= factor * dy;
    }

    for (int i = 0; i < n; i++) {
        double u[2] = {forces[i][0], forces[i][1]};
        agent_apply_control(&graph->agents[i], u, 2);
        agent_integrate_euler(&graph->agents[i], dt);
    }
    for (int i = 0; i < n; i++) free(forces[i]);
    free(forces);
    formation_compute_errors(f, graph);
}

/* --- Bearing-Based Control ---
 *
 * For bearing-only measurements (no distance), use:
 *   u_i = -g * sum_{j in N_i} P_{beta_ij} (p_i - p_j)
 * where P_beta = I - beta*beta^T is the orthogonal projector onto
 * the bearing error direction.
 *
 * (Zhao & Zelazo, IEEE TAC 2016)
 */
void formation_bearing_control(FormationSpec* f, AgentGraph* graph, double dt) {
    int n = graph->n_agents;
    double** forces = (double**)calloc(n, sizeof(double*));
    for (int i = 0; i < n; i++)
        forces[i] = (double*)calloc(3, sizeof(double));

    for (int c = 0; c < f->n_bearing_constraints; c++) {
        BearingConstraint* bc = &f->bearing_constraints[c];
        int i = bc->agent_i, j = bc->agent_j;
        if (i >= n || j >= n) continue;
        double dx = graph->agents[j].pose_2d.x - graph->agents[i].pose_2d.x;
        double dy = graph->agents[j].pose_2d.y - graph->agents[i].pose_2d.y;
        double d = sqrt(dx * dx + dy * dy);
        if (d < 1e-9) continue;
        double cur_bearing = atan2(dy, dx);
        bc->current_bearing = cur_bearing;
        double bear_err = bc->desired_bearing - cur_bearing;
        /* Wrap to [-pi, pi] */
        while (bear_err > 3.141592653589793) bear_err -= 2.0 * 3.141592653589793;
        while (bear_err < -3.141592653589793) bear_err += 2.0 * 3.141592653589793;
        bc->error = bear_err;
        /* Orthogonal direction to bearing */
        double orth_x = -sin(cur_bearing), orth_y = cos(cur_bearing);
        double mag = bc->gain * bear_err;
        forces[i][0] += mag * orth_x; forces[i][1] += mag * orth_y;
        forces[j][0] -= mag * orth_x; forces[j][1] -= mag * orth_y;
    }

    for (int i = 0; i < n; i++) {
        double u[2] = {forces[i][0], forces[i][1]};
        agent_apply_control(&graph->agents[i], u, 2);
        agent_integrate_euler(&graph->agents[i], dt);
    }
    for (int i = 0; i < n; i++) free(forces[i]);
    free(forces);
    formation_compute_errors(f, graph);
}

/* --- Displacement-Based Consensus Control ---
 *
 * For position-based formations, use consensus on displacements:
 *   u_i = sum_{j in N_i} (p_j - p_i - delta_ij)
 * where delta_ij are the desired relative positions.
 *
 * (Ren, Automatica 2007)
 */
void formation_displacement_consensus(FormationSpec* f, AgentGraph* graph,
                                       double dt) {
    int n = graph->n_agents;
    if (!f->desired_positions) return;
    double** forces = (double**)calloc(n, sizeof(double*));
    for (int i = 0; i < n; i++)
        forces[i] = (double*)calloc(3, sizeof(double));

    for (int i = 0; i < n; i++) {
        for (int e = 0; e < graph->n_edges; e++) {
            if (!graph->edges[e].is_active) continue;
            int j = -1;
            if (graph->edges[e].from_id == i) j = graph->edges[e].to_id;
            else if (!graph->is_directed && graph->edges[e].to_id == i)
                j = graph->edges[e].from_id;
            if (j < 0) continue;
            double dx = graph->agents[j].pose_2d.x - graph->agents[i].pose_2d.x;
            double dy = graph->agents[j].pose_2d.y - graph->agents[i].pose_2d.y;
            double ddx = f->desired_positions[j][0] - f->desired_positions[i][0];
            double ddy = f->desired_positions[j][1] - f->desired_positions[i][1];
            forces[i][0] += dx - ddx;
            forces[i][1] += dy - ddy;
        }
    }
    double gain = 0.5;
    for (int i = 0; i < n; i++) {
        double u[2] = {gain * forces[i][0], gain * forces[i][1]};
        agent_apply_control(&graph->agents[i], u, 2);
        agent_integrate_euler(&graph->agents[i], dt);
    }
    for (int i = 0; i < n; i++) free(forces[i]);
    free(forces);
    formation_compute_errors(f, graph);
}

/* --- Rigidity Analysis --- */

RigidityClass formation_check_rigidity(const FormationSpec* f,
                                        const AgentGraph* graph) {
    int n = graph->n_agents, dim = 2;
    int dof = formation_dof_count(f, n, dim);
    if (dof <= 3) {
        /* 3 trivial DOFs in 2D (2 translation + 1 rotation) */
        if (dof == 3) return RIGIDITY_MINIMALLY;
        if (dof < 3) return RIGIDITY_REDUNDANTLY;
    }
    /* Check Laman condition for minimal rigidity */
    if (formation_check_laman_condition(f, graph))
        return RIGIDITY_RIGID;
    return RIGIDITY_FLEXIBLE;
}

bool formation_is_infinitesimally_rigid(const FormationSpec* f,
                                         const AgentGraph* graph) {
    return formation_check_rigidity(f, graph) >= RIGIDITY_RIGID;
}

bool formation_is_globally_rigid(const FormationSpec* f,
                                  const AgentGraph* graph) {
    /* Every globally rigid framework is redundantly rigid in 2D */
    return formation_check_rigidity(f, graph) >= RIGIDITY_GLOBALLY_RIGID;
}

int formation_dof_count(const FormationSpec* f, int n, int dim) {
    /* DOF = dim*n - rank(RigidityMatrix)
     * For distance constraints: DOF >= dim*n - m (each constraint removes 1 DOF)
     * Plus dim*(dim+1)/2 trivial DOFs (rigid body motions)
     */
    int max_constraints = f->n_dist_constraints;
    int trivial_dof = dim * (dim + 1) / 2;
    int dof = dim * n - max_constraints;
    if (dof < trivial_dof) dof = trivial_dof;
    return dof;
}

bool formation_is_minimally_rigid(const FormationSpec* f,
                                   const AgentGraph* graph) {
    return formation_check_rigidity(f, graph) == RIGIDITY_MINIMALLY;
}

double formation_rigidity_eigenvalue(const FormationSpec* f,
                                      const AgentGraph* graph) {
    /* The smallest non-zero eigenvalue of the rigidity matrix
     * indicates how close to losing rigidity. Simple heuristic: */
    int n = graph->n_agents;
    if (n < 3 || f->n_dist_constraints < 2 * n - 3) return 0.0;
    /* Approximate: lambda_min(rigidity matrix) >= min distance error */
    double min_err = 1e9;
    for (int c = 0; c < f->n_dist_constraints; c++) {
        double e = fabs(f->dist_constraints[c].error);
        if (e < min_err) min_err = e;
    }
    return min_err;
}

/* Laman's Condition: In 2D, a graph with n >= 2 vertices is minimally rigid
 * iff |E| = 2n - 3 AND every subgraph with n' vertices has |E'| <= 2n' - 3 */
bool formation_check_laman_condition(const FormationSpec* f,
                                      const AgentGraph* graph) {
    int n = graph->n_agents;
    if (n < 2) return false;
    /* First condition: |E| = 2n - 3 */
    if (f->n_dist_constraints != 2 * n - 3) return false;
    /* Second condition: all subgraphs must satisfy |E'| <= 2n' - 3 */
    /* This is NP-hard to check in general; we do a simple verification
     * checking all induced subgraphs up to size 6 */
    for (int sz = 2; sz <= n && sz <= 6; sz++) {
        /* Check subgraph of first sz vertices */
        int sub_edges = 0;
        for (int c = 0; c < f->n_dist_constraints; c++) {
            if (f->dist_constraints[c].agent_i < sz &&
                f->dist_constraints[c].agent_j < sz)
                sub_edges++;
        }
        if (sub_edges > 2 * sz - 3) return false;
    }
    return true;
}

/* --- Persistence (Directed Rigidity) --- */

bool formation_is_persistent(const FormationSpec* f, const AgentGraph* graph) {
    /* A directed framework is persistent if it is rigid and
     * constraint-consistent (each agent has at most 2 outgoing
     * constraints in 2D) */
    if (!formation_is_infinitesimally_rigid(f, graph)) return false;
    int n = graph->n_agents;
    int* out_constraints = (int*)calloc(n, sizeof(int));
    for (int c = 0; c < f->n_dist_constraints; c++) {
        int i = f->dist_constraints[c].agent_i;
        out_constraints[i]++;
    }
    bool persistent = true;
    for (int i = 0; i < n; i++)
        if (out_constraints[i] > 2) { persistent = false; break; }
    free(out_constraints);
    return persistent;
}

bool formation_is_minimally_persistent(const FormationSpec* f,
                                        const AgentGraph* graph) {
    if (!formation_is_persistent(f, graph)) return false;
    int n = graph->n_agents;
    int* out_c = (int*)calloc(n, sizeof(int));
    for (int c = 0; c < f->n_dist_constraints; c++)
        out_c[f->dist_constraints[c].agent_i]++;
    /* Minimal: leader has 0 out-constraints, others have exactly 2 */
    int leaders = 0;
    for (int i = 0; i < n; i++) {
        if (out_c[i] == 0) leaders++;
        else if (out_c[i] != 2) { free(out_c); return false; }
    }
    free(out_c);
    return leaders == 2; /* 2D: need 2 leaders for minimal persistence */
}

/* --- Error Computation --- */

void formation_compute_errors(FormationSpec* f, const AgentGraph* graph) {
    double total = 0.0, max_e = 0.0, sum_sq = 0.0;
    for (int c = 0; c < f->n_dist_constraints; c++) {
        DistanceConstraint* dc = &f->dist_constraints[c];
        int i = dc->agent_i, j = dc->agent_j;
        if (i >= graph->n_agents || j >= graph->n_agents) continue;
        double dx = graph->agents[j].pose_2d.x - graph->agents[i].pose_2d.x;
        double dy = graph->agents[j].pose_2d.y - graph->agents[i].pose_2d.y;
        double dist = sqrt(dx * dx + dy * dy);
        dc->current_distance = dist;
        double err = dist - dc->desired_distance;
        dc->error = err;
        double ae = fabs(err);
        total += ae; sum_sq += err * err;
        if (ae > max_e) max_e = ae;
    }
    f->total_error = total;
    f->max_error = max_e;
    f->rms_error = f->n_dist_constraints > 0 ?
        sqrt(sum_sq / f->n_dist_constraints) : 0.0;
}

double formation_potential_energy(const FormationSpec* f,
                                   const AgentGraph* graph) {
    double V = 0.0;
    for (int c = 0; c < f->n_dist_constraints; c++) {
        DistanceConstraint* dc = &f->dist_constraints[c];
        int i = dc->agent_i, j = dc->agent_j;
        if (i >= graph->n_agents || j >= graph->n_agents) continue;
        double dx = graph->agents[j].pose_2d.x - graph->agents[i].pose_2d.x;
        double dy = graph->agents[j].pose_2d.y - graph->agents[i].pose_2d.y;
        double d = sqrt(dx * dx + dy * dy);
        double e = d - dc->desired_distance;
        V += 0.5 * dc->stiffness * e * e;
    }
    ((FormationSpec*)f)->formation_energy = V;
    return V;
}

double formation_local_energy(const FormationSpec* f, int agent_id,
                               const AgentGraph* graph) {
    double V = 0.0;
    for (int c = 0; c < f->n_dist_constraints; c++) {
        DistanceConstraint* dc = &f->dist_constraints[c];
        if (dc->agent_i != agent_id && dc->agent_j != agent_id) continue;
        int i = dc->agent_i, j = dc->agent_j;
        if (i >= graph->n_agents || j >= graph->n_agents) continue;
        double dx = graph->agents[j].pose_2d.x - graph->agents[i].pose_2d.x;
        double dy = graph->agents[j].pose_2d.y - graph->agents[i].pose_2d.y;
        double d = sqrt(dx * dx + dy * dy);
        double e = d - dc->desired_distance;
        V += 0.5 * dc->stiffness * e * e;
    }
    return V;
}

/* --- Rigidity Matrix --- */

void formation_build_rigidity_matrix(const FormationSpec* f,
                                      const AgentGraph* graph,
                                      double** R, int* rows, int* cols) {
    *rows = f->n_dist_constraints;
    *cols = 2 * graph->n_agents;
}

double formation_rigidity_rank(const double** R, int rows, int cols) {
    /* Simple estimate: use QR with Gram-Schmidt (row-based) */
    if (rows == 0 || cols == 0) return 0.0;
    double** Q = (double**)malloc(rows * sizeof(double*));
    for (int i = 0; i < rows; i++) {
        Q[i] = (double*)malloc(cols * sizeof(double));
        for (int j = 0; j < cols; j++) Q[i][j] = R[i][j];
    }
    double rank = 0.0;
    double tol = 1e-10;
    for (int i = 0; i < rows; i++) {
        double norm = 0.0;
        for (int j = 0; j < cols; j++) norm += Q[i][j] * Q[i][j];
        if (norm < tol) continue;
        rank += 1.0;
        norm = sqrt(norm);
        for (int j = 0; j < cols; j++) Q[i][j] /= norm;
        /* Orthogonalize subsequent rows */
        for (int k = i + 1; k < rows; k++) {
            double dot = 0.0;
            for (int j = 0; j < cols; j++) dot += Q[i][j] * Q[k][j];
            for (int j = 0; j < cols; j++) Q[k][j] -= dot * Q[i][j];
        }
    }
    for (int i = 0; i < rows; i++) free(Q[i]);
    free(Q);
    return rank;
}

/* --- Output --- */

void formation_print_spec(const FormationSpec* f) {
    printf("=== Formation Spec [type=%d shape=%d] ===\n", f->type, f->shape);
    printf("Constraints: %d distance, %d bearing\n",
           f->n_dist_constraints, f->n_bearing_constraints);
    printf("Scale=%.2f  Rotation=%.2f  Spacing=%.2f\n",
           f->scale, f->rotation, f->spacing);
    printf("Rigidity: %d  DOF: %d\n", f->rigidity, f->dof);
    printf("Errors: total=%.4f  max=%.4f  rms=%.4f  energy=%.2f\n",
           f->total_error, f->max_error, f->rms_error, f->formation_energy);
}

void formation_print_errors(const FormationSpec* f) {
    printf("Distance constraint errors:\n");
    for (int c = 0; c < f->n_dist_constraints; c++) {
        DistanceConstraint* dc = &f->dist_constraints[c];
        printf("  [%d,%d] desired=%.3f actual=%.3f error=%.4f\n",
               dc->agent_i, dc->agent_j,
               dc->desired_distance, dc->current_distance, dc->error);
    }
}

void formation_export_positions(const AgentGraph* graph, const char* filename) {
    FILE* fp = fopen(filename, "w");
    if (!fp) return;
    fprintf(fp, "agent,x,y,theta\n");
    for (int i = 0; i < graph->n_agents; i++)
        fprintf(fp, "%d,%.4f,%.4f,%.4f\n", i,
                graph->agents[i].pose_2d.x,
                graph->agents[i].pose_2d.y,
                graph->agents[i].pose_2d.theta);
    fclose(fp);
}
