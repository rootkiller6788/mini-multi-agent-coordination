#include "dist_opt_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static double do_max(double a, double b) { return a>b?a:b; }
static double do_sgn(double x) { return (x>0.0)?1.0:((x<0.0)?-1.0:0.0); }

static int cmp_double_asc(const void* a, const void* b) {
    double da = *(const double*)a, db = *(const double*)b;
    return (da>db)?1:((da<db)?-1:0);
}

/* ===== Projections onto Convex Sets ===== */

/* Project onto L1 ball {x: ||x||_1 <= radius}
 * Algorithm: Duchi et al. (2008) - Efficient projections onto the l1-ball
 * Complexity: O(n log n) due to sorting
 */
double do_proj_l1_ball(double* v, int n, double radius) {
    if(n <= 0) return 0.0;
    /* Check if already inside */
    double sum_abs = 0.0;
    for(int i=0; i<n; i++) sum_abs += fabs(v[i]);
    if(sum_abs <= radius) return 0.0;  /* No projection needed */

    /* Sort absolute values descending */
    double* abs_v = (double*)malloc(n*sizeof(double));
    for(int i=0; i<n; i++) abs_v[i] = fabs(v[i]);
    qsort(abs_v, n, sizeof(double), cmp_double_asc);
    /* Reverse for descending */
    for(int i=0; i<n/2; i++) {
        double tmp = abs_v[i];
        abs_v[i] = abs_v[n-1-i];
        abs_v[n-1-i] = tmp;
    }

    /* Find threshold theta */
    double cumsum = 0.0;
    double theta = 0.0;
    for(int i=0; i<n; i++) {
        cumsum += abs_v[i];
        double t = (cumsum - radius)/(i+1.0);
        if(abs_v[i] > t) theta = t;
    }
    free(abs_v);

    /* Apply soft-thresholding */
    for(int i=0; i<n; i++)
        v[i] = do_sgn(v[i])*do_max(fabs(v[i])-theta, 0.0);

    return theta;
}

/* Project onto L2 ball {x: ||x||_2 <= radius} */
void do_proj_l2_ball(const double* v, int n, double radius, double* out) {
    double norm_sq = 0.0;
    for(int i=0; i<n; i++) norm_sq += v[i]*v[i];
    double norm_val = sqrt(norm_sq);
    if(norm_val <= radius) {
        for(int i=0; i<n; i++) out[i] = v[i];
    } else {
        double scale = radius/norm_val;
        for(int i=0; i<n; i++) out[i] = scale*v[i];
    }
}

/* Project onto probability simplex {x: sum_i x_i=1, x_i>=0}
 * Algorithm: Chen & Ye (2011) O(n log n) via sorting
 */
void do_proj_simplex(double* v, int n) {
    if(n <= 0) return;
    double* sorted = (double*)malloc(n*sizeof(double));
    memcpy(sorted, v, n*sizeof(double));
    qsort(sorted, n, sizeof(double), cmp_double_asc);
    /* Reverse to descending */
    for(int i=0; i<n/2; i++) {
        double tmp = sorted[i];
        sorted[i] = sorted[n-1-i];
        sorted[n-1-i] = tmp;
    }

    double cumsum = 0.0;
    double theta = 0.0;
    for(int i=0; i<n; i++) {
        cumsum += sorted[i];
        double t = (cumsum-1.0)/(i+1.0);
        if(sorted[i] > t) theta = t;
    }
    free(sorted);

    for(int i=0; i<n; i++)
        v[i] = do_max(v[i]-theta, 0.0);
}

/* ===== Additional Vector Utilities ===== */

/* Compute mean of vector components */
double do_vector_mean(const DOVector* v) {
    if(!v || v->dim == 0) return 0.0;
    double sum = 0.0;
    for(int i=0; i<v->dim; i++) sum += v->data[i];
    return sum/v->dim;
}

/* Compute variance of vector components */
double do_vector_variance(const DOVector* v) {
    if(!v || v->dim <= 1) return 0.0;
    double mean = do_vector_mean(v);
    double sum_sq = 0.0;
    for(int i=0; i<v->dim; i++) {
        double d = v->data[i]-mean;
        sum_sq += d*d;
    }
    return sum_sq/(v->dim-1);
}

/* Compute median of vector (sorts a copy) */
double do_vector_median(DOVector* v) {
    if(!v || v->dim == 0) return 0.0;
    double* copy = (double*)malloc(v->dim*sizeof(double));
    memcpy(copy, v->data, v->dim*sizeof(double));
    qsort(copy, v->dim, sizeof(double), cmp_double_asc);
    double med;
    if(v->dim % 2 == 0)
        med = 0.5*(copy[v->dim/2-1] + copy[v->dim/2]);
    else
        med = copy[v->dim/2];
    free(copy);
    return med;
}

/* Check if vector has any NaN or Inf entries */
bool do_vector_is_finite(const DOVector* v) {
    if(!v) return false;
    for(int i=0; i<v->dim; i++)
        if(!isfinite(v->data[i])) return false;
    return true;
}

/* Compute element-wise product (Hadamard) c = a .* b */
void do_vector_hadamard(const DOVector* a, const DOVector* b, DOVector* c) {
    if(!a||!b||!c||a->dim!=b->dim||a->dim!=c->dim) return;
    for(int i=0; i<a->dim; i++)
        c->data[i] = a->data[i]*b->data[i];
}

/* Compute element-wise division c = a ./ b (safe) */
void do_vector_element_div(const DOVector* a, const DOVector* b, DOVector* c,
                            double eps) {
    if(!a||!b||!c||a->dim!=b->dim||a->dim!=c->dim) return;
    for(int i=0; i<a->dim; i++)
        c->data[i] = a->data[i]/(b->data[i]+eps);
}

/* Normalize vector to unit L2 norm */
void do_vector_normalize(DOVector* v) {
    if(!v) return;
    double nrm = do_vector_norm2(v);
    if(nrm > 1e-15) do_vector_scale(v, 1.0/nrm);
}

/* Compute cosine similarity between two vectors */
double do_vector_cosine_similarity(const DOVector* a, const DOVector* b) {
    if(!a||!b||a->dim!=b->dim) return 0.0;
    double dot = do_vector_dot(a, b);
    double na = do_vector_norm2(a);
    double nb = do_vector_norm2(b);
    if(na < 1e-15 || nb < 1e-15) return 0.0;
    return dot/(na*nb);
}

/* ===== Matrix Utilities ===== */

/* Compute trace of a square matrix */
double do_matrix_trace(const DOMatrix* A) {
    if(!A || A->rows != A->cols) return 0.0;
    double tr = 0.0;
    for(int i=0; i<A->rows; i++)
        tr += do_matrix_get(A, i, i);
    return tr;
}

/* Matrix-vector multiplication: y = alpha*A*x + beta*y (GEMV) */
void do_matrix_gemv(double alpha, const DOMatrix* A, const DOVector* x,
                     double beta, DOVector* y) {
    if(!A||!x||!y||A->cols!=x->dim||A->rows!=y->dim) return;
    /* y = beta*y */
    if(beta != 1.0) do_vector_scale(y, beta);
    /* y += alpha*A*x */
    for(int i=0; i<A->rows; i++) {
        double s = 0.0;
        for(int j=0; j<A->cols; j++)
            s += do_matrix_get(A,i,j)*x->data[j];
        y->data[i] += alpha*s;
    }
}

/* Matrix-matrix multiplication: C = A*B (C must be pre-allocated) */
void do_matrix_mul_mat(const DOMatrix* A, const DOMatrix* B, DOMatrix* C) {
    if(!A||!B||!C||A->cols!=B->rows||C->rows!=A->rows||C->cols!=B->cols) return;
    for(int i=0; i<A->rows; i++) {
        for(int j=0; j<B->cols; j++) {
            double s = 0.0;
            for(int k=0; k<A->cols; k++)
                s += do_matrix_get(A,i,k)*do_matrix_get(B,k,j);
            do_matrix_set(C,i,j,s);
        }
    }
}

/* Check if matrix is symmetric within tolerance */
bool do_matrix_is_symmetric(const DOMatrix* A, double tol) {
    if(!A||A->rows!=A->cols) return false;
    for(int i=0; i<A->rows; i++)
        for(int j=i+1; j<A->cols; j++)
            if(fabs(do_matrix_get(A,i,j)-do_matrix_get(A,j,i)) > tol)
                return false;
    return true;
}

/* Check if matrix is doubly stochastic:
   all entries >= 0, row sums = 1, col sums = 1 */
bool do_matrix_is_doubly_stochastic(const DOMatrix* A, double tol) {
    if(!A||A->rows!=A->cols) return false;
    for(int i=0; i<A->rows; i++) {
        double rsum = 0.0, csum = 0.0;
        for(int j=0; j<A->cols; j++) {
            double val = do_matrix_get(A,i,j);
            if(val < 0.0) return false;
            rsum += val;
            csum += do_matrix_get(A,j,i);
        }
        if(fabs(rsum-1.0) > tol || fabs(csum-1.0) > tol) return false;
    }
    return true;
}

/* Compute matrix infinity norm */
double do_matrix_norm_inf(const DOMatrix* A) {
    if(!A) return 0.0;
    double max_sum = 0.0;
    for(int i=0; i<A->rows; i++) {
        double rsum = 0.0;
        for(int j=0; j<A->cols; j++)
            rsum += fabs(do_matrix_get(A,i,j));
        if(rsum > max_sum) max_sum = rsum;
    }
    return max_sum;
}

/* Compute matrix 1-norm (max column sum) */
double do_matrix_norm_1(const DOMatrix* A) {
    if(!A) return 0.0;
    double max_sum = 0.0;
    for(int j=0; j<A->cols; j++) {
        double csum = 0.0;
        for(int i=0; i<A->rows; i++)
            csum += fabs(do_matrix_get(A,i,j));
        if(csum > max_sum) max_sum = csum;
    }
    return max_sum;
}

/* Compute condition number estimate via power iteration */
double do_matrix_cond_estimate(const DOMatrix* A) {
    if(!A||A->rows!=A->cols) return 0.0;
    /* Simple: lambda_max via power iteration, lambda_min via inverse */
    int n = A->rows;
    DOVector* v = do_vector_create(n);
    DOVector* w = do_vector_create(n);
    /* Power iteration for largest eigenvalue */
    do_vector_fill(v, 1.0/sqrt(n));
    double lambda_max = 0.0;
    for(int iter=0; iter<50; iter++) {
        do_matrix_mul_vec(A, v, w);
        double nw = do_vector_norm2(w);
        if(nw < 1e-15) break;
        do_vector_copy_data(w, v);
        do_vector_scale(v, 1.0/nw);
        lambda_max = do_vector_dot(v, w);
    }
    if(lambda_max < 1e-15) { do_vector_free(v); do_vector_free(w); return 1e15; }

    /* Inverse power iteration for smallest eigenvalue:
       Solve A*x = v via simple Richardson */
    do_vector_fill(w, 1.0/sqrt(n));
    double lambda_min = lambda_max;
    for(int iter=0; iter<100; iter++) {
        /* x^{k+1} = x^k - alpha*(A*x^k - w) */
        DOVector* Ax = do_vector_create(n);
        do_matrix_mul_vec(A, w, Ax);
        do_vector_sub(Ax, v);  /* Ax = A*w - v */
        double alpha = 0.1/lambda_max;
        for(int i=0; i<n; i++)
            w->data[i] -= alpha*Ax->data[i];
        do_vector_free(Ax);
        double nw = do_vector_norm2(w);
        if(nw < 1e-15) break;
        do_vector_scale(w, 1.0/nw);
    }
    /* Estimate lambda_min via Rayleigh quotient */
    DOVector* Aw = do_vector_create(n);
    do_matrix_mul_vec(A, w, Aw);
    lambda_min = do_vector_dot(w, Aw);
    if(lambda_min < 1e-15) lambda_min = 1e-15;

    do_vector_free(v); do_vector_free(w); do_vector_free(Aw);
    return lambda_max/lambda_min;
}
