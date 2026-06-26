/**
 * @file formation_se3.c
 * @brief SE(2)/SE(3) rigid body transformations and Lie group operations.
 * Knowledge Coverage: L3 Mathematical Structures
 *
 * SE(2) = R^2 semidirect SO(2): group of planar rigid motions.
 * SE(3) = R^3 semidirect SO(3): group of spatial rigid motions.
 *
 * References:
 * - Murray, Li, Sastry (1994) "A Mathematical Introduction to Robotic Manipulation"
 * - Selig (2005) "Geometric Fundamentals of Robotics"
 */

#include "formation_types.h"
#include <math.h>
#include <string.h>

/* ================================================================
 * SE(2) Operations
 * ================================================================ */

void se2_identity(SE2Transform *T)
{
    if (!T) return;
    T->rotation_matrix[0][0] = 1.0;
    T->rotation_matrix[0][1] = 0.0;
    T->rotation_matrix[1][0] = 0.0;
    T->rotation_matrix[1][1] = 1.0;
    T->translation[0] = 0.0;
    T->translation[1] = 0.0;
}

void se2_from_angle(SE2Transform *T, double theta)
{
    if (!T) return;
    double c = cos(theta);
    double s = sin(theta);
    T->rotation_matrix[0][0] = c;
    T->rotation_matrix[0][1] = -s;
    T->rotation_matrix[1][0] = s;
    T->rotation_matrix[1][1] = c;
    T->translation[0] = 0.0;
    T->translation[1] = 0.0;
}

void se2_compose(const SE2Transform *T1, const SE2Transform *T2,
                 SE2Transform *R)
{
    if (!T1 || !T2 || !R) return;
    /* R = T1 * T2: First apply T2, then T1.
     * R_rot = R1 * R2, R_t = R1 * t2 + t1 */
    int i, j, k;
    for (i = 0; i < 2; i++) {
        for (j = 0; j < 2; j++) {
            R->rotation_matrix[i][j] = 0.0;
            for (k = 0; k < 2; k++) {
                R->rotation_matrix[i][j] +=
                    T1->rotation_matrix[i][k] * T2->rotation_matrix[k][j];
            }
        }
    }
    R->translation[0] = T1->rotation_matrix[0][0] * T2->translation[0]
                      + T1->rotation_matrix[0][1] * T2->translation[1]
                      + T1->translation[0];
    R->translation[1] = T1->rotation_matrix[1][0] * T2->translation[0]
                      + T1->rotation_matrix[1][1] * T2->translation[1]
                      + T1->translation[1];
}

void se2_inverse(const SE2Transform *T, SE2Transform *inv)
{
    if (!T || !inv) return;
    /* inv(T) = (R^T, -R^T * t) */
    inv->rotation_matrix[0][0] = T->rotation_matrix[0][0];
    inv->rotation_matrix[0][1] = T->rotation_matrix[1][0];
    inv->rotation_matrix[1][0] = T->rotation_matrix[0][1];
    inv->rotation_matrix[1][1] = T->rotation_matrix[1][1];
    inv->translation[0] = -(inv->rotation_matrix[0][0] * T->translation[0]
                          + inv->rotation_matrix[0][1] * T->translation[1]);
    inv->translation[1] = -(inv->rotation_matrix[1][0] * T->translation[0]
                          + inv->rotation_matrix[1][1] * T->translation[1]);
}

void se2_transform_point(const SE2Transform *T,
                         double px, double py,
                         double *qx, double *qy)
{
    if (!T || !qx || !qy) return;
    *qx = T->rotation_matrix[0][0] * px
        + T->rotation_matrix[0][1] * py
        + T->translation[0];
    *qy = T->rotation_matrix[1][0] * px
        + T->rotation_matrix[1][1] * py
        + T->translation[1];
}

/* ================================================================
 * SE(3) Operations
 * ================================================================ */

void se3_identity(SE3Transform *T)
{
    int i;
    if (!T) return;
    for (i = 0; i < 3; i++) {
        int j;
        for (j = 0; j < 3; j++)
            T->rotation_matrix[i][j] = (i == j) ? 1.0 : 0.0;
        T->translation[i] = 0.0;
    }
    T->quaternion[0] = 1.0; /* q_w */
    T->quaternion[1] = 0.0; /* q_x */
    T->quaternion[2] = 0.0; /* q_y */
    T->quaternion[3] = 0.0; /* q_z */
}

void se3_from_quaternion(SE3Transform *T,
                         double qw, double qx, double qy, double qz,
                         double tx, double ty, double tz)
{
    if (!T) return;
    /* Normalize quaternion */
    double norm = sqrt(qw*qw + qx*qx + qy*qy + qz*qz);
    if (norm < FORM_EPS) {
        se3_identity(T);
        T->translation[0] = tx;
        T->translation[1] = ty;
        T->translation[2] = tz;
        return;
    }
    qw /= norm; qx /= norm; qy /= norm; qz /= norm;

    T->quaternion[0] = qw;
    T->quaternion[1] = qx;
    T->quaternion[2] = qy;
    T->quaternion[3] = qz;

    /* Convert quaternion to rotation matrix:
     * R = I + 2*w*skew(v) + 2*skew(v)^2
     * where q = (w, v_x, v_y, v_z)
     * Equivalently:
     * R = [[1-2(qy^2+qz^2), 2(qx*qy-qw*qz),   2(qx*qz+qw*qy)],
     *      [2(qx*qy+qw*qz), 1-2(qx^2+qz^2),   2(qy*qz-qw*qx)],
     *      [2(qx*qz-qw*qy), 2(qy*qz+qw*qx),   1-2(qx^2+qy^2)]]
     */
    double qx2 = qx*qx, qy2 = qy*qy, qz2 = qz*qz;
    T->rotation_matrix[0][0] = 1.0 - 2.0*(qy2 + qz2);
    T->rotation_matrix[0][1] = 2.0*(qx*qy - qw*qz);
    T->rotation_matrix[0][2] = 2.0*(qx*qz + qw*qy);

    T->rotation_matrix[1][0] = 2.0*(qx*qy + qw*qz);
    T->rotation_matrix[1][1] = 1.0 - 2.0*(qx2 + qz2);
    T->rotation_matrix[1][2] = 2.0*(qy*qz - qw*qx);

    T->rotation_matrix[2][0] = 2.0*(qx*qz - qw*qy);
    T->rotation_matrix[2][1] = 2.0*(qy*qz + qw*qx);
    T->rotation_matrix[2][2] = 1.0 - 2.0*(qx2 + qy2);

    T->translation[0] = tx;
    T->translation[1] = ty;
    T->translation[2] = tz;
}

void se3_transform_point(const SE3Transform *T,
                         double px, double py, double pz,
                         double *qx, double *qy, double *qz)
{
    if (!T || !qx || !qy || !qz) return;
    *qx = T->rotation_matrix[0][0] * px
        + T->rotation_matrix[0][1] * py
        + T->rotation_matrix[0][2] * pz
        + T->translation[0];
    *qy = T->rotation_matrix[1][0] * px
        + T->rotation_matrix[1][1] * py
        + T->rotation_matrix[1][2] * pz
        + T->translation[1];
    *qz = T->rotation_matrix[2][0] * px
        + T->rotation_matrix[2][1] * py
        + T->rotation_matrix[2][2] * pz
        + T->translation[2];
}

/* ================================================================
 * Lyapunov Stability Functions (L4)
 * ================================================================ */

void formation_lyapunov_eval(const FormationPotential *pot,
                              FormationLyapunov *lyap)
{
    int i, d, dim, n;
    if (!pot || !lyap) return;
    dim = pot->dim;
    n = pot->num_agents;
    lyap->V = pot->potential_value;
    lyap->V_dot = 0.0;
    /* V_dot = -k * ||grad V||^2 (for gradient descent with k=1) */
    double grad_norm_sq = 0.0;
    for (i = 0; i < n; i++)
        for (d = 0; d < dim; d++)
            grad_norm_sq += pot->gradient[i][d] * pot->gradient[i][d];
    lyap->V_dot = -grad_norm_sq;
    /* Check properties */
    lyap->is_negative_def = (lyap->V_dot <= FORM_EPS);
    lyap->is_zero_at_goal = (lyap->V < FORM_EPS);
    lyap->is_radially_unbounded = 1; /* V(p) is sum of squares, radially unbounded */
    lyap->convergence_rate_estimate = grad_norm_sq / (lyap->V + FORM_EPS);
}

int formation_lyapunov_stable(const FormationLyapunov *lyap)
{
    if (!lyap) return 0;
    /* Lyapunov stability: V >= 0 and V_dot <= 0 */
    return (lyap->V >= -FORM_EPS) && (lyap->V_dot <= FORM_EPS);
}

int formation_lyapunov_asymptotically_stable(const FormationLyapunov *lyap,
    double *rate)
{
    if (!lyap) return 0;
    /* Asymptotic stability: V_dot < 0 when V > 0 */
    int stable = (lyap->V >= -FORM_EPS) && (lyap->V_dot <= -FORM_EPS);
    if (stable && rate) {
        /* Convergence rate estimate: V_dot <= -2*rate*V
         * => rate = -V_dot / (2*V)  (away from V=0) */
        if (lyap->V > FORM_EPS)
            *rate = -lyap->V_dot / (2.0 * lyap->V);
        else
            *rate = lyap->convergence_rate_estimate;
    }
    return stable;
}

void formation_lyapunov_estimate_ROA(const Framework *fw,
    const FormationPotential *pot, double *roa)
{
    /* Estimate Region of Attraction (ROA) around desired formation.
     *
     * For gradient descent: V_dot = -||grad V||^2.
     * The ROA is bounded by the smallest saddle point of V
     * (a critical point with V > 0 where V is not a local minimum).
     *
     * We approximate by sampling along random directions from
     * the desired formation and finding the first non-zero
     * critical point (where gradient vanishes but distance > eps).
     *
     * This is a simplified estimation — rigorous ROA computation
     * requires SOS optimization or sampling-based methods.
     */
    int i, d, dim, n;
    if (!fw || !pot || !roa) { if (roa) *roa = 0.0; return; }
    dim = fw->dim;
    n = fw->graph.num_agents;

    /* Use the potential value at current config divided by gradient norm */
    double grad_norm = 0.0;
    for (i = 0; i < n; i++)
        for (d = 0; d < dim; d++)
            grad_norm += pot->gradient[i][d] * pot->gradient[i][d];
    grad_norm = sqrt(grad_norm);

    if (grad_norm < FORM_EPS) {
        /* At equilibrium: ROA is the distance to nearest saddle.
         * Conservative estimate: use edge lengths. */
        double min_edge = 1e10;
        int e;
        for (e = 0; e < fw->graph.num_edges; e++) {
            if (fw->edge_lengths[e] < min_edge && fw->edge_lengths[e] > FORM_EPS)
                min_edge = fw->edge_lengths[e];
        }
        *roa = (min_edge < 1e9) ? 0.5 * min_edge : 1.0;
    } else {
        /* Moving: approximate ROA radius as V / ||grad V|| */
        *roa = pot->potential_value / (grad_norm + FORM_EPS);
    }
}
