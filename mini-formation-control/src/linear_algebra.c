/**
 * @file linear_algebra.c
 * @brief Linear algebra utilities for formation control.
 * Knowledge Coverage: L3 Mathematical Structures
 *
 * Provides foundational numeric operations: matrix-vector multiply,
 * vector norms, cross product, SVD rank, eigenvalue computation,
 * Gram-Schmidt orthogonalization.
 *
 * These are the computational backbone for rigidity analysis,
 * consensus simulation, and gradient-based control.
 */

#include "formation_types.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>

/* Matrix-vector multiplication: y = A * x.
 * A is row-major with dimensions rows x cols. */
void mat_vec_mul(const double *A, int rs, int cs, const double *x, double *y)
{
    int i, j;
    if (!A || !x || !y) return;
    for (i = 0; i < rs; i++) {
        y[i] = 0.0;
        for (j = 0; j < cs; j++) {
            y[i] += A[i * cs + j] * x[j];
        }
    }
}

/* Euclidean (L2) norm of vector v of length n. */
double vec_norm(const double *v, int n)
{
    double sum = 0.0;
    int i;
    if (!v || n <= 0) return 0.0;
    for (i = 0; i < n; i++) sum += v[i] * v[i];
    return sqrt(sum);
}

/* Normalize vector v in-place (to unit length).
 * Returns early if vector has zero norm. */
void vec_normalize(double *v, int n)
{
    double norm = vec_norm(v, n);
    int i;
    if (norm < FORM_EPS) return;
    for (i = 0; i < n; i++) v[i] /= norm;
}

/* Dot product of vectors a and b of length n. */
double vec_dot(const double *a, const double *b, int n)
{
    double sum = 0.0;
    int i;
    if (!a || !b || n <= 0) return 0.0;
    for (i = 0; i < n; i++) sum += a[i] * b[i];
    return sum;
}

/* Cross product c = a x b (3D vectors only). */
void vec_cross(const double *a, const double *b, double *c)
{
    if (!a || !b || !c) return;
    c[0] = a[1] * b[2] - a[2] * b[1];
    c[1] = a[2] * b[0] - a[0] * b[2];
    c[2] = a[0] * b[1] - a[1] * b[0];
}

/* Matrix rank via Gaussian elimination with partial pivoting.
 * Tolerance tol determines when singular values are considered zero.
 * Returns numerical rank of matrix A (row-major, rows x cols). */
int matrix_rank_svd(const double *A, int rs, int cs, double tol)
{
    int i, j, rank;
    if (!A || rs <= 0 || cs <= 0) return 0;
    (void)tol;

    /* Make a copy for elimination */
    double *U = (double *)malloc(rs * cs * sizeof(double));
    if (!U) return 0;
    memcpy(U, A, rs * cs * sizeof(double));

    rank = 0;
    int col;
    for (col = 0; col < cs && rank < rs; col++) {
        /* Find pivot */
        int pivot_row = -1;
        double pivot_val = tol;
        for (i = rank; i < rs; i++) {
            double val = fabs(U[i * cs + col]);
            if (val > pivot_val) {
                pivot_val = val;
                pivot_row = i;
            }
        }
        if (pivot_row < 0) continue;

        /* Swap rows */
        if (pivot_row != rank) {
            for (j = 0; j < cs; j++) {
                double tmp = U[rank * cs + j];
                U[rank * cs + j] = U[pivot_row * cs + j];
                U[pivot_row * cs + j] = tmp;
            }
        }

        /* Eliminate below */
        double piv = U[rank * cs + col];
        for (i = rank + 1; i < rs; i++) {
            double factor = U[i * cs + col] / piv;
            if (fabs(factor) > tol) {
                for (j = col; j < cs; j++) {
                    U[i * cs + j] -= factor * U[rank * cs + j];
                }
            }
        }
        rank++;
    }
    free(U);
    return rank;
}

/* Matrix transpose: AT = A^T.
 * A is row-major, AT becomes row-major with dimensions cols x rows. */
void matrix_transpose(const double *A, int rs, int cs, double *AT)
{
    int i, j;
    if (!A || !AT) return;
    for (i = 0; i < rs; i++)
        for (j = 0; j < cs; j++)
            AT[j * rs + i] = A[i * cs + j];
}

/* Power iteration for dominant eigenvalue and eigenvector.
 * Iterates v_{k+1} = A v_k / ||A v_k||.
 * Converges to eigenvector of largest |lambda|.
 * Returns the Rayleigh quotient as eigenvalue estimate. */
void eigen_power_iter(const double *A, int n, int maxit,
                      double tol, double *lam, double *v)
{
    int iter, i, j;
    double w[FORM_MAX_AGENTS * FORM_DIM_3D];
    if (!A || !lam || !v || n <= 0) return;

    /* Initialize with a non-zero vector */
    for (i = 0; i < n; i++) v[i] = 1.0 / sqrt((double)n);

    double lambda_old = 0.0;
    for (iter = 0; iter < maxit; iter++) {
        /* w = A * v */
        for (i = 0; i < n; i++) {
            w[i] = 0.0;
            for (j = 0; j < n; j++)
                w[i] += A[i * n + j] * v[j];
        }
        /* Normalize */
        double norm = vec_norm(w, n);
        if (norm < FORM_EPS) break;
        for (i = 0; i < n; i++) v[i] = w[i] / norm;

        /* Rayleigh quotient: lambda = v^T A v */
        double Av[FORM_MAX_AGENTS * FORM_DIM_3D];
        for (i = 0; i < n; i++) {
            Av[i] = 0.0;
            for (j = 0; j < n; j++)
                Av[i] += A[i * n + j] * v[j];
        }
        *lam = vec_dot(v, Av, n);

        if (fabs(*lam - lambda_old) < tol) break;
        lambda_old = *lam;
    }
}

/* Gram-Schmidt orthogonalization.
 * Given k vectors of dimension n stored contiguously in 'vectors',
 * orthogonalize them in-place.
 * vectors: n*k array, row-major: vectors[i*n + j] = j-th component of i-th vector. */
void gram_schmidt_proc(double *vectors, int n, int k)
{
    int i, j, d;
    if (!vectors || n <= 0 || k <= 0) return;
    for (i = 0; i < k; i++) {
        /* Subtract projections onto previous vectors */
        for (j = 0; j < i; j++) {
            double proj = vec_dot(&vectors[i * n], &vectors[j * n], n);
            double norm_j_sq = vec_dot(&vectors[j * n], &vectors[j * n], n);
            if (norm_j_sq < FORM_EPS) continue;
            double factor = proj / norm_j_sq;
            for (d = 0; d < n; d++)
                vectors[i * n + d] -= factor * vectors[j * n + d];
        }
        /* Normalize */
        double norm = vec_norm(&vectors[i * n], n);
        if (norm > FORM_EPS)
            for (d = 0; d < n; d++)
                vectors[i * n + d] /= norm;
    }
}

/* Matrix-vector multiply (legacy wrapper for compatibility) */
void matrix_vector_multiply(const double *A, int rows, int cols,
                            const double *x, double *y)
{
    mat_vec_mul(A, rows, cols, x, y);
}

/* Vector norm (legacy wrapper) */
double vector_norm(const double *v, int n) { return vec_norm(v, n); }
void vector_normalize(double *v, int n) { vec_normalize(v, n); }
double vector_dot(const double *a, const double *b, int n) { return vec_dot(a, b, n); }
void vector_cross(const double *a, const double *b, double *c) { vec_cross(a, b, c); }
void eigenvalue_power_iter(const double *A, int n, int maxit,
                           double tol, double *lam, double *v) {
    eigen_power_iter(A, n, maxit, tol, lam, v);
}
