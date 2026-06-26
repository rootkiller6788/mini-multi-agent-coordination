#include "dist_opt_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ===== DOVector Operations ===== */
DOVector* do_vector_create(int dim) {
    DOVector* v = (DOVector*)malloc(sizeof(DOVector));
    if(!v) return NULL;
    v->dim = dim;
    v->data = (double*)calloc(dim, sizeof(double));
    if(!v->data) { free(v); return NULL; }
    return v;
}

DOVector* do_vector_copy(const DOVector* src) {
    if(!src) return NULL;
    DOVector* dst = do_vector_create(src->dim);
    if(!dst) return NULL;
    memcpy(dst->data, src->data, src->dim*sizeof(double));
    return dst;
}

void do_vector_free(DOVector* v) {
    if(!v) return;
    free(v->data);
    free(v);
}

void do_vector_zero(DOVector* v) {
    if(!v) return;
    memset(v->data, 0, v->dim*sizeof(double));
}

void do_vector_fill(DOVector* v, double val) {
    if(!v) return;
    for(int i=0; i<v->dim; i++) v->data[i] = val;
}

void do_vector_scale(DOVector* v, double alpha) {
    if(!v) return;
    for(int i=0; i<v->dim; i++) v->data[i] *= alpha;
}

void do_vector_add(DOVector* a, const DOVector* b) {
    if(!a||!b||a->dim!=b->dim) return;
    for(int i=0; i<a->dim; i++) a->data[i] += b->data[i];
}

void do_vector_sub(DOVector* a, const DOVector* b) {
    if(!a||!b||a->dim!=b->dim) return;
    for(int i=0; i<a->dim; i++) a->data[i] -= b->data[i];
}

void do_vector_axpy(double alpha, const DOVector* x, DOVector* y) {
    if(!x||!y||x->dim!=y->dim) return;
    for(int i=0; i<x->dim; i++) y->data[i] += alpha*x->data[i];
}

double do_vector_dot(const DOVector* a, const DOVector* b) {
    if(!a||!b||a->dim!=b->dim) return 0.0;
    double s = 0.0;
    for(int i=0; i<a->dim; i++) s += a->data[i]*b->data[i];
    return s;
}

double do_vector_norm2(const DOVector* v) {
    if(!v) return 0.0;
    return sqrt(do_vector_dot(v,v));
}

double do_vector_norm1(const DOVector* v) {
    if(!v) return 0.0;
    double s = 0.0;
    for(int i=0; i<v->dim; i++) s += fabs(v->data[i]);
    return s;
}

double do_vector_norm_inf(const DOVector* v) {
    if(!v) return 0.0;
    double m = 0.0;
    for(int i=0; i<v->dim; i++) {
        double a = fabs(v->data[i]);
        if(a>m) m = a;
    }
    return m;
}

double do_vector_max(const DOVector* v) {
    if(!v||v->dim==0) return 0.0;
    double m = v->data[0];
    for(int i=1; i<v->dim; i++)
        if(v->data[i]>m) m = v->data[i];
    return m;
}

double do_vector_min(const DOVector* v) {
    if(!v||v->dim==0) return 0.0;
    double m = v->data[0];
    for(int i=1; i<v->dim; i++)
        if(v->data[i]<m) m = v->data[i];
    return m;
}

int do_vector_argmax(const DOVector* v) {
    if(!v||v->dim==0) return -1;
    int idx = 0;
    for(int i=1; i<v->dim; i++)
        if(v->data[i] > v->data[idx]) idx = i;
    return idx;
}

int do_vector_argmin(const DOVector* v) {
    if(!v||v->dim==0) return -1;
    int idx = 0;
    for(int i=1; i<v->dim; i++)
        if(v->data[i] < v->data[idx]) idx = i;
    return idx;
}

void do_vector_print(const DOVector* v, const char* label) {
    if(!v) return;
    printf("%s [dim=%d]:", label?label:"v", v->dim);
    for(int i=0; i<v->dim && i<16; i++)
        printf(" %.4f", v->data[i]);
    if(v->dim>16) printf(" ...");
    printf("\n");
}

void do_vector_clip(DOVector* v, double lower, double upper) {
    if(!v) return;
    for(int i=0; i<v->dim; i++) {
        if(v->data[i] < lower) v->data[i] = lower;
        if(v->data[i] > upper) v->data[i] = upper;
    }
}

void do_vector_soft_threshold(DOVector* v, double lambda) {
    if(!v) return;
    for(int i=0; i<v->dim; i++)
        v->data[i] = do_soft_threshold_scalar(v->data[i], lambda);
}

void do_vector_copy_data(const DOVector* src, DOVector* dst) {
    if(!src||!dst||src->dim!=dst->dim) return;
    memcpy(dst->data, src->data, src->dim*sizeof(double));
}

/* ===== DOMatrix Operations (row-major) ===== */
static int mat_idx(const DOMatrix* m, int i, int j) {
    return i * m->ld + j;
}

DOMatrix* do_matrix_create(int rows, int cols) {
    DOMatrix* m = (DOMatrix*)malloc(sizeof(DOMatrix));
    if(!m) return NULL;
    m->rows = rows;
    m->cols = cols;
    m->ld = cols;
    m->data = (double*)calloc(rows*cols, sizeof(double));
    if(!m->data) { free(m); return NULL; }
    return m;
}

DOMatrix* do_matrix_identity(int n) {
    DOMatrix* m = do_matrix_create(n, n);
    if(!m) return NULL;
    for(int i=0; i<n; i++) m->data[mat_idx(m,i,i)] = 1.0;
    return m;
}

DOMatrix* do_matrix_copy(const DOMatrix* src) {
    if(!src) return NULL;
    DOMatrix* dst = do_matrix_create(src->rows, src->cols);
    if(!dst) return NULL;
    for(int i=0; i<src->rows*src->cols; i++)
        dst->data[i] = src->data[i];
    return dst;
}

void do_matrix_free(DOMatrix* m) {
    if(!m) return;
    free(m->data);
    free(m);
}

void do_matrix_set(DOMatrix* m, int i, int j, double val) {
    if(!m||i<0||i>=m->rows||j<0||j>=m->cols) return;
    m->data[mat_idx(m,i,j)] = val;
}

double do_matrix_get(const DOMatrix* m, int i, int j) {
    if(!m||i<0||i>=m->rows||j<0||j>=m->cols) return 0.0;
    return m->data[mat_idx(m,i,j)];
}

void do_matrix_mul_vec(const DOMatrix* A, const DOVector* x, DOVector* y) {
    if(!A||!x||!y) return;
    if(A->cols!=x->dim||A->rows!=y->dim) return;
    do_vector_zero(y);
    for(int i=0; i<A->rows; i++) {
        double s = 0.0;
        for(int j=0; j<A->cols; j++)
            s += A->data[mat_idx(A,i,j)] * x->data[j];
        y->data[i] = s;
    }
}

void do_matrix_transpose_mul_vec(const DOMatrix* A, const DOVector* x,
                                  DOVector* y) {
    if(!A||!x||!y) return;
    if(A->rows!=x->dim||A->cols!=y->dim) return;
    do_vector_zero(y);
    for(int j=0; j<A->cols; j++) {
        double s = 0.0;
        for(int i=0; i<A->rows; i++)
            s += A->data[mat_idx(A,i,j)] * x->data[i];
        y->data[j] = s;
    }
}

void do_matrix_add(DOMatrix* A, const DOMatrix* B) {
    if(!A||!B||A->rows!=B->rows||A->cols!=B->cols) return;
    int n = A->rows*A->cols;
    for(int i=0; i<n; i++) A->data[i] += B->data[i];
}

void do_matrix_scale(DOMatrix* A, double alpha) {
    if(!A) return;
    int n = A->rows*A->cols;
    for(int i=0; i<n; i++) A->data[i] *= alpha;
}

double do_matrix_norm_fro(const DOMatrix* A) {
    if(!A) return 0.0;
    double s = 0.0;
    int n = A->rows*A->cols;
    for(int i=0; i<n; i++) s += A->data[i]*A->data[i];
    return sqrt(s);
}

void do_matrix_print(const DOMatrix* A, const char* label) {
    if(!A) return;
    printf("%s [%dx%d]:\n", label?label:"A", A->rows, A->cols);
    for(int i=0; i<A->rows && i<12; i++) {
        printf("  ");
        for(int j=0; j<A->cols && j<12; j++)
            printf("%8.4f", A->data[mat_idx(A,i,j)]);
        if(A->cols>12) printf(" ...");
        printf("\n");
    }
    if(A->rows>12) printf("  ...\n");
}

void do_matrix_extract_diag(const DOMatrix* A, DOVector* diag) {
    if(!A||!diag) return;
    int n = (A->rows < A->cols) ? A->rows : A->cols;
    if(n > diag->dim) n = diag->dim;
    for(int i=0; i<n; i++)
        diag->data[i] = A->data[mat_idx(A,i,i)];
}

void do_matrix_set_diag(DOMatrix* A, const DOVector* diag) {
    if(!A||!diag) return;
    int n = (A->rows < A->cols) ? A->rows : A->cols;
    if(n > diag->dim) n = diag->dim;
    for(int i=0; i<n; i++)
        A->data[mat_idx(A,i,i)] = diag->data[i];
}

void do_matrix_diag_from_vec(const DOVector* v, DOMatrix* D) {
    if(!v||!D||D->rows!=D->cols||D->rows!=v->dim) return;
    for(int i=0; i<D->rows*D->cols; i++) D->data[i] = 0.0;
    for(int i=0; i<v->dim; i++)
        D->data[mat_idx(D,i,i)] = v->data[i];
}
