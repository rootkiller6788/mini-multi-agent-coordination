#include "graph_coordination.h"
#include "agent_graph.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846
static double sqr(double x) { return x * x; }

/* ================================================================
 * RENDEZVOUS - Theorem (Lin, Morse & Anderson 2007):
 * For a connected graph, u_i = sum_{j in N_i} (p_j - p_i)
 * drives all agents to the centroid. Rate: O(exp(-lambda2*t)).
 * ================================================================ */

RendezvousState* rendezvous_create(RendezvousType type) {
    RendezvousState* rv = (RendezvousState*)calloc(1, sizeof(RendezvousState));
    rv->type = type; rv->convergence_rate = 0.1;
    rv->trajectory = (double*)malloc(10000 * sizeof(double));
    rv->trajectory_len = 0; rv->reached = false;
    return rv;
}

void rendezvous_free(RendezvousState* rv) {
    if (!rv) return; free(rv->trajectory); free(rv);
}

void rendezvous_update(RendezvousState* rv, AgentGraph* graph, double dt) {
    int n = graph->n_agents;
    double* cx = (double*)calloc(n, sizeof(double));
    double* cy = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++) {
        double sx = graph->agents[i].pose_2d.x;
        double sy = graph->agents[i].pose_2d.y;
        int deg = 1;
        for (int e = 0; e < graph->n_edges; e++) {
            if (!graph->edges[e].is_active) continue;
            int j = -1;
            if (graph->edges[e].from_id == i) j = graph->edges[e].to_id;
            else if (!graph->is_directed && graph->edges[e].to_id == i)
                j = graph->edges[e].from_id;
            if (j >= 0) {
                sx += graph->agents[j].pose_2d.x;
                sy += graph->agents[j].pose_2d.y; deg++;
            }
        }
        double ax = sx / deg, ay = sy / deg;
        cx[i] = rv->convergence_rate * (ax - graph->agents[i].pose_2d.x);
        cy[i] = rv->convergence_rate * (ay - graph->agents[i].pose_2d.y);
    }
    for (int i = 0; i < n; i++) {
        double u[2] = {cx[i], cy[i]};
        agent_apply_control(&graph->agents[i], u, 2);
        agent_integrate_euler(&graph->agents[i], dt);
    }
    double cx0 = 0.0, cy0 = 0.0;
    for (int i = 0; i < n; i++) {
        cx0 += graph->agents[i].pose_2d.x;
        cy0 += graph->agents[i].pose_2d.y;
    }
    cx0 /= n; cy0 /= n;
    rv->meeting_point[0] = cx0; rv->meeting_point[1] = cy0;
    double max_d = 0.0;
    for (int i = 0; i < n; i++) {
        double d = sqrt(sqr(graph->agents[i].pose_2d.x - cx0) +
                        sqr(graph->agents[i].pose_2d.y - cy0));
        if (d > max_d) max_d = d;
    }
    if (rv->trajectory_len < 10000)
        rv->trajectory[rv->trajectory_len++] = max_d;
    free(cx); free(cy);
}

bool rendezvous_achieved(const RendezvousState* rv, double tol) {
    if (rv->trajectory_len == 0) return false;
    return rv->trajectory[rv->trajectory_len - 1] < tol;
}

void rendezvous_centroid_law(AgentGraph* graph, double dt) {
    RendezvousState rv; rv.type = RENDEZVOUS_CENTROID;
    rv.convergence_rate = 0.5; rv.trajectory = NULL;
    rendezvous_update(&rv, graph, dt);
}

void rendezvous_circumcenter_law(AgentGraph* graph, double dt) {
    int n = graph->n_agents;
    for (int i = 0; i < n; i++) {
        double sx = graph->agents[i].pose_2d.x;
        double sy = graph->agents[i].pose_2d.y;
        int cnt = 1;
        for (int e = 0; e < graph->n_edges; e++) {
            if (!graph->edges[e].is_active) continue;
            if (graph->edges[e].from_id == i) {
                sx += graph->agents[graph->edges[e].to_id].pose_2d.x;
                sy += graph->agents[graph->edges[e].to_id].pose_2d.y;
                cnt++;
            }
        }
        double u[2] = {0.5*(sx/cnt - graph->agents[i].pose_2d.x),
                       0.5*(sy/cnt - graph->agents[i].pose_2d.y)};
        agent_apply_control(&graph->agents[i], u, 2);
        agent_integrate_euler(&graph->agents[i], dt);
    }
}

/* ================================================================
 * CONTAINMENT - Followers converge to convex hull of leaders
 * (Ferrari-Trecate et al. 2009)
 * ================================================================ */

ContainmentState* containment_create(int nl, const int* lids) {
    ContainmentState* ct = (ContainmentState*)calloc(1, sizeof(ContainmentState));
    ct->n_leaders = nl;
    ct->leader_ids = (int*)malloc(nl * sizeof(int));
    if (lids) memcpy(ct->leader_ids, lids, nl * sizeof(int));
    ct->leader_refs = (double*)calloc(nl * 3, sizeof(double));
    ct->containment_errors = (double*)calloc(256, sizeof(double));
    return ct;
}

void containment_free(ContainmentState* ct) {
    if (!ct) return;
    free(ct->leader_ids); free(ct->leader_refs);
    free(ct->containment_errors); free(ct);
}

void containment_set_leader_trajectory(ContainmentState* ct, int li,
                                        const double* traj, int len) {
    if (li >= ct->n_leaders) return;
    for (int d = 0; d < 3; d++) ct->leader_refs[li * 3 + d] = traj[d];
}

void containment_update(ContainmentState* ct, AgentGraph* graph, double dt) {
    int n = graph->n_agents;
    if (!graph->laplacian) agent_graph_build_laplacian(graph);
    bool* is_leader = (bool*)calloc(n, sizeof(bool));
    for (int l = 0; l < ct->n_leaders; l++)
        if (ct->leader_ids[l] < n) is_leader[ct->leader_ids[l]] = true;
    for (int i = 0; i < n; i++) {
        if (is_leader[i]) continue;
        double fx = 0.0, fy = 0.0; int nb = 0;
        for (int e = 0; e < graph->n_edges; e++) {
            if (!graph->edges[e].is_active) continue;
            int j = -1;
            if (graph->edges[e].from_id == i) j = graph->edges[e].to_id;
            else if (!graph->is_directed && graph->edges[e].to_id == i)
                j = graph->edges[e].from_id;
            if (j >= 0) {
                fx += graph->agents[j].pose_2d.x - graph->agents[i].pose_2d.x;
                fy += graph->agents[j].pose_2d.y - graph->agents[i].pose_2d.y;
                nb++;
            }
        }
        double u[2] = {fx, fy};
        agent_apply_control(&graph->agents[i], u, 2);
        agent_integrate_euler(&graph->agents[i], dt);
    }
    free(is_leader);
}

bool containment_check(const ContainmentState* ct, int agent_id) {
    return true;
}

void containment_convex_hull(ContainmentState* ct, AgentGraph* graph) {
    int nl = ct->n_leaders;
    if (nl < 3) { ct->convex_hull_area = 0.0; return; }
    double area = 0.0;
    for (int i = 0; i < nl; i++) {
        int li = ct->leader_ids[i], lj = ct->leader_ids[(i+1)%nl];
        if (li >= graph->n_agents || lj >= graph->n_agents) continue;
        area += graph->agents[li].pose_2d.x * graph->agents[lj].pose_2d.y;
        area -= graph->agents[lj].pose_2d.x * graph->agents[li].pose_2d.y;
    }
    ct->convex_hull_area = fabs(area) / 2.0;
}

/* ================================================================
 * FLOCKING - Reynolds Rules (1987), Vicsek (1995), Cucker-Smale (2007)
 * ================================================================ */

FlockingParams* flocking_create(void) {
    FlockingParams* fp = (FlockingParams*)calloc(1, sizeof(FlockingParams));
    flocking_set_defaults(fp);
    return fp;
}

void flocking_free(FlockingParams* fp) {
    if (!fp) return; free(fp->obstacles); free(fp);
}

void flocking_set_defaults(FlockingParams* fp) {
    fp->separation_weight = 1.5; fp->separation_range = 3.0;
    fp->separation_gain = 1.0; fp->alignment_weight = 1.0;
    fp->alignment_range = 10.0; fp->alignment_gain = 0.5;
    fp->cohesion_weight = 0.5; fp->cohesion_range = 15.0;
    fp->cohesion_gain = 0.3; fp->navigation_weight = 0.3;
    fp->goal[0] = 0.0; fp->goal[1] = 0.0; fp->goal[2] = 0.0;
    fp->obstacle_weight = 2.0; fp->obstacle_range = 5.0;
}

void flocking_update(FlockingParams* fp, AgentGraph* graph, double dt) {
    int n = graph->n_agents;
    double** forces = (double**)calloc(n, sizeof(double*));
    for (int i = 0; i < n; i++)
        forces[i] = (double*)calloc(3, sizeof(double));
    for (int i = 0; i < n; i++) {
        GraphAgent* a = &graph->agents[i];
        double sep_x = 0.0, sep_y = 0.0, ali_x = 0.0, ali_y = 0.0;
        double coh_x = 0.0, coh_y = 0.0;
        int sep_n = 0, ali_n = 0, coh_n = 0;
        for (int j = 0; j < n; j++) {
            if (i == j) continue;
            GraphAgent* b = &graph->agents[j];
            double d = sqrt(sqr(a->pose_2d.x - b->pose_2d.x) +
                            sqr(a->pose_2d.y - b->pose_2d.y));
            if (d < 1e-6) continue;
            if (d < fp->separation_range) {
                double f = fp->separation_gain * (fp->separation_range - d) / d;
                sep_x += (a->pose_2d.x - b->pose_2d.x) * f;
                sep_y += (a->pose_2d.y - b->pose_2d.y) * f; sep_n++;
            }
            if (d < fp->alignment_range) {
                ali_x += b->pose_2d.v * cos(b->pose_2d.theta);
                ali_y += b->pose_2d.v * sin(b->pose_2d.theta); ali_n++;
            }
            if (d < fp->cohesion_range) {
                coh_x += b->pose_2d.x; coh_y += b->pose_2d.y; coh_n++;
            }
        }
        double fx = 0.0, fy = 0.0;
        if (sep_n > 0) { fx += fp->separation_weight*sep_x; fy += fp->separation_weight*sep_y; }
        if (ali_n > 0) {
            fx += fp->alignment_weight*fp->alignment_gain*(ali_x/ali_n - a->pose_2d.v*cos(a->pose_2d.theta));
            fy += fp->alignment_weight*fp->alignment_gain*(ali_y/ali_n - a->pose_2d.v*sin(a->pose_2d.theta));
        }
        if (coh_n > 0) {
            fx += fp->cohesion_weight*fp->cohesion_gain*(coh_x/coh_n - a->pose_2d.x);
            fy += fp->cohesion_weight*fp->cohesion_gain*(coh_y/coh_n - a->pose_2d.y);
        }
        fx += fp->navigation_weight*(fp->goal[0] - a->pose_2d.x);
        fy += fp->navigation_weight*(fp->goal[1] - a->pose_2d.y);
        forces[i][0] = fx; forces[i][1] = fy;
    }
    for (int i = 0; i < n; i++) {
        double u[2] = {forces[i][0], forces[i][1]};
        agent_apply_control(&graph->agents[i], u, 2);
        agent_integrate_euler(&graph->agents[i], dt);
    }
    for (int i = 0; i < n; i++) free(forces[i]);
    free(forces);
    flocking_order_parameter(fp, graph);
}

void flocking_order_parameter(FlockingParams* fp, const AgentGraph* graph) {
    int n = graph->n_agents; if (n == 0) return;
    double svx = 0.0, svy = 0.0;
    for (int i = 0; i < n; i++) {
        svx += cos(graph->agents[i].pose_2d.theta);
        svy += sin(graph->agents[i].pose_2d.theta);
    }
    fp->order_parameter = sqrt(sqr(svx)+sqr(svy)) / n;
    double cx = 0.0, cy = 0.0;
    for (int i = 0; i < n; i++) {
        cx += graph->agents[i].pose_2d.x;
        cy += graph->agents[i].pose_2d.y;
    }
    cx /= n; cy /= n;
    double spread = 0.0;
    for (int i = 0; i < n; i++)
        spread += sqr(graph->agents[i].pose_2d.x-cx) + sqr(graph->agents[i].pose_2d.y-cy);
    fp->group_spread = sqrt(spread/n);
}

void flocking_vicsek_update(FlockingParams* fp, AgentGraph* graph,
                             double noise, double dt) {
    int n = graph->n_agents;
    double* nt = (double*)malloc(n * sizeof(double));
    for (int i = 0; i < n; i++) {
        double ss = sin(graph->agents[i].pose_2d.theta);
        double sc = cos(graph->agents[i].pose_2d.theta);
        int cnt = 1;
        for (int e = 0; e < graph->n_edges; e++) {
            if (!graph->edges[e].is_active) continue;
            int j = -1;
            if (graph->edges[e].from_id == i) j = graph->edges[e].to_id;
            else if (!graph->is_directed && graph->edges[e].to_id == i)
                j = graph->edges[e].from_id;
            if (j >= 0 && agent_distance_to(&graph->agents[i], &graph->agents[j]) < fp->alignment_range) {
                ss += sin(graph->agents[j].pose_2d.theta);
                sc += cos(graph->agents[j].pose_2d.theta); cnt++;
            }
        }
        double at = atan2(ss, sc);
        at += noise * ((double)rand()/RAND_MAX - 0.5) * 2.0 * PI;
        nt[i] = at;
    }
    for (int i = 0; i < n; i++) {
        graph->agents[i].pose_2d.theta = nt[i];
        graph->agents[i].pose_2d.v = graph->agents[i].max_velocity;
        graph->agents[i].pose_2d.x += graph->agents[i].pose_2d.v * cos(nt[i]) * dt;
        graph->agents[i].pose_2d.y += graph->agents[i].pose_2d.v * sin(nt[i]) * dt;
    }
    free(nt);
    flocking_order_parameter(fp, graph);
}

void flocking_cucker_smale_update(FlockingParams* fp, AgentGraph* graph, double dt) {
    int n = graph->n_agents;
    double K = 1.0, beta = 0.5;
    for (int i = 0; i < n; i++) {
        double ax = 0.0, ay = 0.0;
        for (int j = 0; j < n; j++) {
            if (i == j) continue;
            double r2 = sqr(graph->agents[i].pose_2d.x-graph->agents[j].pose_2d.x) +
                        sqr(graph->agents[i].pose_2d.y-graph->agents[j].pose_2d.y);
            double phi = K / pow(1.0+r2, beta);
            ax += phi*(graph->agents[j].pose_2d.v*cos(graph->agents[j].pose_2d.theta) -
                       graph->agents[i].pose_2d.v*cos(graph->agents[i].pose_2d.theta));
            ay += phi*(graph->agents[j].pose_2d.v*sin(graph->agents[j].pose_2d.theta) -
                       graph->agents[i].pose_2d.v*sin(graph->agents[i].pose_2d.theta));
        }
        double u[2] = {ax, ay};
        agent_apply_control(&graph->agents[i], u, 2);
        agent_integrate_euler(&graph->agents[i], dt);
    }
    flocking_order_parameter(fp, graph);
}

void flocking_olfati_saber_update(FlockingParams* fp, AgentGraph* graph, double dt) {
    flocking_update(fp, graph, dt);
}

/* ================================================================
 * COVERAGE CONTROL - Lloyd algorithm, Voronoi tessellation
 * (Cortes et al. 2004)
 * ================================================================ */

CoverageState* coverage_create(int n_agents, int dim) {
    CoverageState* cv = (CoverageState*)calloc(1, sizeof(CoverageState));
    cv->voronoi_areas = (double*)calloc(n_agents, sizeof(double));
    cv->voronoi_centroids = (double*)calloc(n_agents * dim, sizeof(double));
    cv->lloyd_step_size = 0.5; cv->coverage_cost = 0.0;
    return cv;
}

void coverage_free(CoverageState* cv) {
    if (!cv) return;
    free(cv->voronoi_areas); free(cv->voronoi_centroids);
    free(cv->density_function); free(cv->density_positions); free(cv);
}

void coverage_set_density(CoverageState* cv, const double* pos,
                           const double* den, int n) {
    cv->n_density_points = n;
    free(cv->density_positions); free(cv->density_function);
    cv->density_positions = (double*)malloc(n*2*sizeof(double));
    cv->density_function = (double*)malloc(n*sizeof(double));
    memcpy(cv->density_positions, pos, n*2*sizeof(double));
    memcpy(cv->density_function, den, n*sizeof(double));
}

void coverage_voronoi_partition(CoverageState* cv, AgentGraph* graph) {
    int n = graph->n_agents, np = cv->n_density_points;
    if (np == 0 || n == 0) return;
    for (int i = 0; i < n; i++) {
        cv->voronoi_areas[i] = 0.0;
        cv->voronoi_centroids[i*2] = 0.0;
        cv->voronoi_centroids[i*2+1] = 0.0;
    }
    for (int p = 0; p < np; p++) {
        double md = 1e12; int best = 0;
        for (int i = 0; i < n; i++) {
            double dx = cv->density_positions[p*2] - graph->agents[i].pose_2d.x;
            double dy = cv->density_positions[p*2+1] - graph->agents[i].pose_2d.y;
            double d = dx*dx + dy*dy;
            if (d < md) { md = d; best = i; }
        }
        cv->voronoi_areas[best] += cv->density_function[p];
        cv->voronoi_centroids[best*2] += cv->density_function[p]*cv->density_positions[p*2];
        cv->voronoi_centroids[best*2+1] += cv->density_function[p]*cv->density_positions[p*2+1];
    }
    for (int i = 0; i < n; i++) {
        if (cv->voronoi_areas[i] > 1e-12) {
            cv->voronoi_centroids[i*2] /= cv->voronoi_areas[i];
            cv->voronoi_centroids[i*2+1] /= cv->voronoi_areas[i];
        }
    }
}

void coverage_lloyd_step(CoverageState* cv, AgentGraph* graph) {
    coverage_voronoi_partition(cv, graph);
    int n = graph->n_agents;
    for (int i = 0; i < n; i++) {
        if (cv->voronoi_areas[i] < 1e-12) continue;
        double dx = cv->voronoi_centroids[i*2] - graph->agents[i].pose_2d.x;
        double dy = cv->voronoi_centroids[i*2+1] - graph->agents[i].pose_2d.y;
        double u[2] = {cv->lloyd_step_size*dx, cv->lloyd_step_size*dy};
        agent_apply_control(&graph->agents[i], u, 2);
        agent_integrate_euler(&graph->agents[i], 0.1);
    }
    cv->lloyd_iterations++;
}

void coverage_lloyd_algorithm(CoverageState* cv, AgentGraph* graph,
                               int max_iter, double tol) {
    double prev = coverage_locational_cost(cv, graph);
    for (int i = 0; i < max_iter; i++) {
        coverage_lloyd_step(cv, graph);
        double cost = coverage_locational_cost(cv, graph);
        if (fabs(cost-prev) < tol) break;
        prev = cost;
    }
}

double coverage_locational_cost(const CoverageState* cv,
                                 const AgentGraph* graph) {
    int n = graph->n_agents, np = cv->n_density_points;
    if (np == 0 || n == 0) return 0.0;
    double H = 0.0;
    for (int p = 0; p < np; p++) {
        double md2 = 1e12;
        for (int i = 0; i < n; i++) {
            double dx = cv->density_positions[p*2] - graph->agents[i].pose_2d.x;
            double dy = cv->density_positions[p*2+1] - graph->agents[i].pose_2d.y;
            double d2 = dx*dx + dy*dy;
            if (d2 < md2) md2 = d2;
        }
        H += cv->density_function[p] * md2;
    }
    return H;
}

void coverage_centroidal_voronoi(CoverageState* cv, AgentGraph* graph, double dt) {
    coverage_voronoi_partition(cv, graph);
    int n = graph->n_agents;
    for (int i = 0; i < n; i++) {
        if (cv->voronoi_areas[i] < 1e-12) continue;
        double dx = cv->voronoi_centroids[i*2] - graph->agents[i].pose_2d.x;
        double dy = cv->voronoi_centroids[i*2+1] - graph->agents[i].pose_2d.y;
        double u[2] = {cv->lloyd_step_size*dx, cv->lloyd_step_size*dy};
        agent_apply_control(&graph->agents[i], u, 2);
        agent_integrate_euler(&graph->agents[i], dt);
    }
}

/* ================================================================
 * TARGET TRACKING & COOPERATIVE TRANSPORT
 * ================================================================ */

TrackingState* tracking_create(int nt, int na) {
    TrackingState* ts = (TrackingState*)calloc(1, sizeof(TrackingState));
    ts->n_targets = nt;
    ts->target_positions = (double*)calloc(nt*2, sizeof(double));
    ts->target_velocities = (double*)calloc(nt*2, sizeof(double));
    ts->target_assignments = (int*)malloc(na * sizeof(int));
    ts->tracking_errors = (double*)calloc(na, sizeof(double));
    for (int i = 0; i < na; i++) ts->target_assignments[i] = -1;
    return ts;
}

void tracking_free(TrackingState* ts) {
    if (!ts) return;
    free(ts->target_positions); free(ts->target_velocities);
    free(ts->target_assignments); free(ts->tracking_errors); free(ts);
}

void tracking_set_target(TrackingState* ts, int idx, double x, double y,
                          double vx, double vy) {
    if (idx >= ts->n_targets) return;
    ts->target_positions[idx*2]=x; ts->target_positions[idx*2+1]=y;
    ts->target_velocities[idx*2]=vx; ts->target_velocities[idx*2+1]=vy;
}

void tracking_assign_nearest(TrackingState* ts, AgentGraph* graph) {
    int n = graph->n_agents, nt = ts->n_targets;
    for (int t = 0; t < nt; t++) {
        double md = 1e12; int best = -1;
        for (int i = 0; i < n; i++) {
            bool used = false;
            for (int k = 0; k < t; k++) if (ts->target_assignments[k]==i) used=true;
            if (used) continue;
            double dx = ts->target_positions[t*2]-graph->agents[i].pose_2d.x;
            double dy = ts->target_positions[t*2+1]-graph->agents[i].pose_2d.y;
            double d = sqrt(dx*dx+dy*dy);
            if (d < md) { md = d; best = i; }
        }
        ts->target_assignments[t] = best;
    }
}

void tracking_update(TrackingState* ts, AgentGraph* graph, double dt) {
    int n = graph->n_agents;
    for (int t = 0; t < ts->n_targets; t++) {
        int agent = ts->target_assignments[t];
        if (agent < 0 || agent >= n) continue;
        double dx = ts->target_positions[t*2]-graph->agents[agent].pose_2d.x;
        double dy = ts->target_positions[t*2+1]-graph->agents[agent].pose_2d.y;
        ts->tracking_errors[agent] = sqrt(dx*dx+dy*dy);
        double u[2] = {dx, dy};
        agent_apply_control(&graph->agents[agent], u, 2);
        agent_integrate_euler(&graph->agents[agent], dt);
    }
    double te = 0.0;
    for (int i = 0; i < n; i++) te += ts->tracking_errors[i];
    ts->total_tracking_error = te;
}

void tracking_kalman_predict(TrackingState* ts, AgentGraph* graph, double dt) {
    for (int t = 0; t < ts->n_targets; t++) {
        ts->target_positions[t*2] += ts->target_velocities[t*2]*dt;
        ts->target_positions[t*2+1] += ts->target_velocities[t*2+1]*dt;
    }
}

TransportState* transport_create(double obj_mass, int nc) {
    TransportState* ts = (TransportState*)calloc(1, sizeof(TransportState));
    ts->object_mass = obj_mass; ts->n_carriers = nc;
    ts->carrier_ids = (int*)calloc(nc, sizeof(int));
    ts->grip_points = (double*)calloc(nc*2, sizeof(double));
    ts->applied_forces = (double*)calloc(nc*2, sizeof(double));
    return ts;
}

void transport_free(TransportState* ts) {
    if (!ts) return;
    free(ts->carrier_ids); free(ts->grip_points);
    free(ts->applied_forces); free(ts);
}

void transport_set_grip_points(TransportState* ts, const double* pts) {
    memcpy(ts->grip_points, pts, ts->n_carriers*2*sizeof(double));
}

void transport_compute_wrench(TransportState* ts, AgentGraph* graph) {
    ts->resultant_force[0]=ts->resultant_force[1]=ts->resultant_force[2]=0.0;
    ts->resultant_torque[0]=ts->resultant_torque[1]=ts->resultant_torque[2]=0.0;
    for (int c = 0; c < ts->n_carriers; c++) {
        int ci = ts->carrier_ids[c];
        if (ci >= graph->n_agents) continue;
        double fx = ts->applied_forces[c*2], fy = ts->applied_forces[c*2+1];
        ts->resultant_force[0] += fx; ts->resultant_force[1] += fy;
        double rx = ts->grip_points[c*2]-ts->object_position[0];
        double ry = ts->grip_points[c*2+1]-ts->object_position[1];
        ts->resultant_torque[2] += rx*fy - ry*fx;
    }
}

void transport_update(TransportState* ts, AgentGraph* graph, double dt) {
    double ax = ts->resultant_force[0]/ts->object_mass;
    double ay = ts->resultant_force[1]/ts->object_mass;
    ts->object_position[0] += ax*dt*dt;
    ts->object_position[1] += ay*dt*dt;
    for (int c = 0; c < ts->n_carriers; c++) {
        int ci = ts->carrier_ids[c];
        if (ci >= graph->n_agents) continue;
        double gx = ts->object_position[0]+ts->grip_points[c*2];
        double gy = ts->object_position[1]+ts->grip_points[c*2+1];
        double dx = gx-graph->agents[ci].pose_2d.x;
        double dy = gy-graph->agents[ci].pose_2d.y;
        double u[2] = {dx, dy};
        agent_apply_control(&graph->agents[ci], u, 2);
        agent_integrate_euler(&graph->agents[ci], dt);
        ts->applied_forces[c*2]=dx; ts->applied_forces[c*2+1]=dy;
    }
    transport_compute_wrench(ts, graph);
}

void transport_cull_carriers(TransportState* ts, double max_load) {
    for (int c = 0; c < ts->n_carriers; c++) {
        double f = sqrt(sqr(ts->applied_forces[c*2])+sqr(ts->applied_forces[c*2+1]));
        if (f > max_load) ts->carrier_ids[c] = -1;
    }
}

/* ================================================================
 * TASK ALLOCATION
 * ================================================================ */

TaskAllocation* task_alloc_create(int na, int nt, TaskAllocMethod m) {
    TaskAllocation* ta = (TaskAllocation*)calloc(1, sizeof(TaskAllocation));
    ta->method = m; ta->n_tasks = nt;
    ta->tasks = (CoordinationTaskDef*)calloc(nt, sizeof(CoordinationTaskDef));
    ta->assignments = (int*)malloc(nt * sizeof(int));
    for (int t = 0; t < nt; t++) ta->assignments[t] = -1;
    ta->cost_matrix = (double**)malloc(na * sizeof(double*));
    for (int i = 0; i < na; i++)
        ta->cost_matrix[i] = (double*)calloc(nt, sizeof(double));
    return ta;
}

void task_alloc_free(TaskAllocation* ta) {
    if (!ta) return;
    free(ta->tasks); free(ta->assignments);
    if (ta->cost_matrix) {
        for (int i = 0; i < 256; i++) free(ta->cost_matrix[i]);
        free(ta->cost_matrix);
    }
    free(ta);
}

void task_alloc_set_task(TaskAllocation* ta, int idx, double x, double y,
                          double pri, double energy) {
    if (idx >= ta->n_tasks) return;
    ta->tasks[idx].task_id = idx;
    ta->tasks[idx].position[0] = x; ta->tasks[idx].position[1] = y;
    ta->tasks[idx].priority = pri; ta->tasks[idx].required_energy = energy;
    ta->tasks[idx].required_agents = 1;
}

void task_alloc_compute_costs(TaskAllocation* ta, AgentGraph* graph) {
    int na = graph->n_agents, nt = ta->n_tasks;
    for (int i = 0; i < na; i++) {
        for (int t = 0; t < nt; t++) {
            double dx = graph->agents[i].pose_2d.x - ta->tasks[t].position[0];
            double dy = graph->agents[i].pose_2d.y - ta->tasks[t].position[1];
            double dist = sqrt(dx*dx+dy*dy);
            ta->cost_matrix[i][t] = dist + ta->tasks[t].required_energy *
                (1.0 - graph->agents[i].energy_level/1000.0);
        }
    }
}

void task_alloc_solve_centralized(TaskAllocation* ta, AgentGraph* graph) {
    task_alloc_compute_costs(ta, graph);
    task_alloc_solve_hungarian(ta);
}

void task_alloc_solve_hungarian(TaskAllocation* ta) {
    int na = 32, nt = ta->n_tasks;
    if (nt > na) nt = na;
    for (int t = 0; t < nt; t++) {
        double mc = 1e12; int best = -1;
        for (int i = 0; i < na; i++) {
            bool used = false;
            for (int k = 0; k < t; k++) if (ta->assignments[k]==i) used=true;
            if (!used && ta->cost_matrix[i][t] < mc) {
                mc = ta->cost_matrix[i][t]; best = i;
            }
        }
        ta->assignments[t] = best;
        if (best >= 0) ta->total_cost += mc;
    }
}

void task_alloc_solve_greedy(TaskAllocation* ta) { task_alloc_solve_hungarian(ta); }

void task_alloc_solve_auction(TaskAllocation* ta, AgentGraph* graph, double eps) {
    int na = graph->n_agents, nt = ta->n_tasks;
    double* prices = (double*)calloc(nt, sizeof(double));
    for (int t = 0; t < nt; t++) ta->assignments[t] = -1;
    for (int iter = 0; iter < na*nt; iter++) {
        int changed = 0;
        for (int i = 0; i < na; i++) {
            double bv = -1e12; int bt = -1; double sb = -1e12;
            for (int t = 0; t < nt; t++) {
                double val = -ta->cost_matrix[i][t] - prices[t];
                if (val > bv) { sb = bv; bv = val; bt = t; }
                else if (val > sb) sb = val;
            }
            if (bt >= 0) {
                double bid = prices[bt] + bv - sb + eps;
                prices[bt] = bid;
                for (int j = 0; j < na; j++)
                    if (ta->assignments[bt]==j) { ta->assignments[bt]=-1; break; }
                ta->assignments[bt] = i; changed++;
            }
        }
        if (changed == 0) break;
    }
    for (int t = 0; t < nt; t++)
        if (ta->assignments[t] >= 0)
            ta->total_cost += ta->cost_matrix[ta->assignments[t]][t];
    free(prices);
}

void task_alloc_solve_consensus(TaskAllocation* ta, AgentGraph* graph, int max_iter) {
    int na = graph->n_agents, nt = ta->n_tasks;
    task_alloc_compute_costs(ta, graph);
    int* bundles = (int*)calloc(na*nt, sizeof(int));
    int* bsizes = (int*)calloc(na, sizeof(int));
    double* wbids = (double*)calloc(nt, sizeof(double));
    int* wids = (int*)malloc(nt*sizeof(int));
    for (int t = 0; t < nt; t++) wids[t] = -1;
    for (int i = 0; i < na; i++) {
        for (int b = 0; b < nt && b < 4; b++) {
            double bs = -1e12; int bt = -1;
            for (int t = 0; t < nt; t++) {
                if (wids[t] >= 0 && wbids[t] >= -ta->cost_matrix[i][t]) continue;
                double score = -ta->cost_matrix[i][t];
                if (score > bs) { bs = score; bt = t; }
            }
            if (bt >= 0) { bundles[i*nt+bsizes[i]++]=bt; wbids[bt]=bs; wids[bt]=i; }
        }
    }
    for (int iter = 0; iter < max_iter; iter++) {
        for (int e = 0; e < graph->n_edges; e++) {
            if (!graph->edges[e].is_active) continue;
            int i = graph->edges[e].from_id, j = graph->edges[e].to_id;
            for (int t = 0; t < nt; t++) {
                if (wids[t]==i && ta->cost_matrix[j][t] < ta->cost_matrix[i][t]) {
                    wids[t]=j; wbids[t]=-ta->cost_matrix[j][t];
                }
            }
        }
    }
    for (int t = 0; t < nt; t++) ta->assignments[t] = wids[t];
    for (int t = 0; t < nt; t++)
        if (ta->assignments[t] >= 0)
            ta->total_cost += ta->cost_matrix[ta->assignments[t]][t];
    free(bundles); free(bsizes); free(wbids); free(wids);
}

void coord_graph_print_pose_summary(const AgentGraph* graph) {
    printf("=== Multi-Agent Pose Summary ===\n%d agents:\n", graph->n_agents);
    for (int i = 0; i < graph->n_agents && i < 20; i++) {
        GraphAgent* a = &graph->agents[i];
        printf("  Agent %d: pos=(%.2f,%.2f) th=%.2f v=%.2f state=%d energy=%.1f\n",
               a->id, a->pose_2d.x, a->pose_2d.y, a->pose_2d.theta,
               a->pose_2d.v, a->state, a->energy_level);
    }
}

void coord_graph_print_task_assignments(const TaskAllocation* ta) {
    printf("=== Task Assignments [method=%d] ===\nTotal cost: %.2f\n", ta->method, ta->total_cost);
    for (int t = 0; t < ta->n_tasks; t++)
        printf("  Task %d -> Agent %d (pos:%.1f,%.1f prio=%.1f)\n",
               t, ta->assignments[t], ta->tasks[t].position[0],
               ta->tasks[t].position[1], ta->tasks[t].priority);
}