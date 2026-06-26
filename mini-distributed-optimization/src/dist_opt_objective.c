#include "dist_opt_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static double do_sgn(double x) { return (x>0.0)?1.0:((x<0.0)?-1.0:0.0); }

/* ====================================================================
 * Quadratic: f(x) = 0.5*x'Px + q'x + r
 * Gradient: Px + q
 * Proximal: (I + P/rho)^{-1}(v - q/rho)
 * ==================================================================== */
static double quadratic_eval(const DOVector* x, void* params) {
    DOQuadraticParams* p = (DOQuadraticParams*)params;
    double val = p->r;
    /* q'x */
    for(int i=0; i<x->dim; i++) val += p->q->data[i]*x->data[i];
    /* 0.5*x'Px */
    if(p->P) {
        for(int i=0; i<x->dim; i++) {
            double row_sum = 0.0;
            for(int j=0; j<x->dim; j++)
                row_sum += do_matrix_get(p->P,i,j)*x->data[j];
            val += 0.5*x->data[i]*row_sum;
        }
    }
    return val;
}

static void quadratic_gradient(const DOVector* x, DOVector* grad, void* params) {
    DOQuadraticParams* p = (DOQuadraticParams*)params;
    do_vector_copy_data(p->q, grad);
    if(p->P) {
        for(int i=0; i<x->dim; i++) {
            double s = 0.0;
            for(int j=0; j<x->dim; j++)
                s += do_matrix_get(p->P,i,j)*x->data[j];
            grad->data[i] += s;
        }
    }
}

static void quadratic_proximal(const DOVector* v, double rho, DOVector* out,
                                void* params) {
    /* Solve: min_x 0.5*||x-v||^2 + (1/rho)*(0.5*x'Px+q'x)
       => (I + P/rho)x = v - q/rho
       Use Richardson iteration for simplicity */
    DOQuadraticParams* p = (DOQuadraticParams*)params;
    int n = v->dim;
    DOVector* rhs = do_vector_create(n);
    DOVector* tmp = do_vector_create(n);
    for(int i=0; i<n; i++)
        rhs->data[i] = v->data[i] - p->q->data[i]/rho;
    do_vector_copy_data(v, out);
    if(p->P) {
        for(int iter=0; iter<100; iter++) {
            for(int i=0; i<n; i++) {
                double prow = 0.0;
                for(int j=0; j<n; j++)
                    prow += do_matrix_get(p->P,i,j)*out->data[j];
                tmp->data[i] = rhs->data[i] - prow/rho;
            }
            do_vector_copy_data(tmp, out);
        }
    } else {
        for(int i=0; i<n; i++)
            out->data[i] = rhs->data[i];
    }
    do_vector_free(rhs);
    do_vector_free(tmp);
}

/* ====================================================================
 * Logistic Regression:
 * f(w) = (1/m)*sum_i log(1+exp(-y_i*w'x_i)) + (lambda/2)*||w||^2
 * Gradient: (1/m)*X'*(sigma(Xw)-y) + lambda*w
 * (where sigma is sigmoid and y in {-1,+1} needs careful handling)
 * ==================================================================== */
static double logistic_eval(const DOVector* w, void* params) {
    DOLogisticParams* p = (DOLogisticParams*)params;
    double loss = 0.0;
    for(int i=0; i<p->m_samples; i++) {
        double dot = 0.0;
        for(int j=0; j<p->d_features; j++)
            dot += do_matrix_get(p->X,i,j)*w->data[j];
        /* log(1+exp(-y*dot)) -- numerically stable */
        double z = -p->y[i]*dot;
        if(z > 0.0)
            loss += z + log(1.0+exp(-z));
        else
            loss += log(1.0+exp(z));
    }
    loss /= p->m_samples;
    if(p->lambda > 0.0)
        loss += 0.5*p->lambda*do_vector_dot(w,w);
    return loss;
}

static void logistic_gradient(const DOVector* w, DOVector* grad, void* params) {
    DOLogisticParams* p = (DOLogisticParams*)params;
    do_vector_zero(grad);
    for(int i=0; i<p->m_samples; i++) {
        double dot = 0.0;
        for(int j=0; j<p->d_features; j++)
            dot += do_matrix_get(p->X,i,j)*w->data[j];
        double sig = do_sigmoid(-p->y[i]*dot);
        double coeff = -p->y[i]*sig/p->m_samples;
        for(int j=0; j<p->d_features; j++)
            grad->data[j] += coeff*do_matrix_get(p->X,i,j);
    }
    if(p->lambda > 0.0)
        for(int j=0; j<p->d_features; j++)
            grad->data[j] += p->lambda*w->data[j];
}

/* ====================================================================
 * L1 Regularization: f(x) = lambda*||x||_1
 * Subgradient: lambda*sign(x)
 * Proximal = soft-thresholding operator
 * ==================================================================== */
static double l1_eval(const DOVector* x, void* params) {
    double lambda = *(double*)params;
    double sum = 0.0;
    for(int i=0; i<x->dim; i++) sum += fabs(x->data[i]);
    return lambda*sum;
}

static void l1_subgradient(const DOVector* x, DOVector* grad, void* params) {
    double lambda = *(double*)params;
    for(int i=0; i<x->dim; i++)
        grad->data[i] = lambda*do_sgn(x->data[i]);
}

static void l1_proximal(const DOVector* v, double rho, DOVector* out,
                         void* params) {
    double lambda = *(double*)params;
    do_vector_copy_data(v, out);
    double thresh = lambda/rho;
    for(int i=0; i<out->dim; i++)
        out->data[i] = do_soft_threshold_scalar(out->data[i], thresh);
}

/* ====================================================================
 * Huber Loss: sum_i h_delta(r_i)
 * h_delta(r) = 0.5*r^2      if |r| <= delta
 *            = delta(|r|-0.5*delta)  otherwise
 * ==================================================================== */
typedef struct { double delta; int n; } HuberParams;

static double huber_eval(const DOVector* x, void* params) {
    HuberParams* hp = (HuberParams*)params;
    double sum = 0.0;
    int n = hp->n < x->dim ? hp->n : x->dim;
    for(int i=0; i<n; i++)
        sum += do_huber_loss(x->data[i], hp->delta);
    return sum;
}

static void huber_gradient(const DOVector* x, DOVector* grad, void* params) {
    HuberParams* hp = (HuberParams*)params;
    int n = hp->n < x->dim ? hp->n : x->dim;
    for(int i=0; i<n; i++) {
        double r = x->data[i];
        double a = fabs(r);
        grad->data[i] = (a <= hp->delta) ? r : hp->delta*do_sgn(r);
    }
}

/* ====================================================================
 * Elastic Net: f(x) = alpha*||x||_1 + (1-alpha)/2*||x||_2^2
 * Gradient: alpha*sign(x) + (1-alpha)*x
 * ==================================================================== */
typedef struct { double alpha; double lambda; int n; } ElasticNetParams;

static double elastic_net_eval(const DOVector* x, void* params) {
    ElasticNetParams* ep = (ElasticNetParams*)params;
    double l1=0.0, l2=0.0;
    for(int i=0; i<ep->n; i++) {
        l1 += fabs(x->data[i]);
        l2 += x->data[i]*x->data[i];
    }
    return ep->lambda*(ep->alpha*l1 + 0.5*(1.0-ep->alpha)*l2);
}

static void elastic_net_gradient(const DOVector* x, DOVector* grad,
                                  void* params) {
    ElasticNetParams* ep = (ElasticNetParams*)params;
    for(int i=0; i<ep->n; i++)
        grad->data[i] = ep->lambda*(ep->alpha*do_sgn(x->data[i]) +
                                     (1.0-ep->alpha)*x->data[i]);
}

/* ====================================================================
 * Factory Functions
 * ==================================================================== */
DOObjective* do_objective_create(DOFunctionType type, int n_vars, void* params) {
    DOObjective* obj = (DOObjective*)calloc(1, sizeof(DOObjective));
    if(!obj) return NULL;
    obj->type = type;
    obj->n_variables = n_vars;
    obj->params = params;
    obj->is_strongly_convex = false;
    obj->mu_strong_convexity = 0.0;
    obj->is_lipschitz_gradient = false;
    obj->L_lipschitz = 100.0;
    return obj;
}

void do_objective_free(DOObjective* obj) {
    /* params owned externally */
    free(obj);
}

double do_objective_eval(const DOObjective* obj, const DOVector* x) {
    if(!obj||!x||!obj->eval) return 0.0;
    return obj->eval(x, obj->params);
}

void do_objective_gradient(const DOObjective* obj, const DOVector* x,
                            DOVector* grad) {
    if(!obj||!x||!grad||!obj->gradient) return;
    obj->gradient(x, grad, obj->params);
}

void do_objective_proximal(const DOObjective* obj, const DOVector* v,
                            double rho, DOVector* out) {
    if(!obj||!v||!out) return;
    if(obj->proximal) {
        obj->proximal(v, rho, out, obj->params);
    } else {
        do_vector_copy_data(v, out);
    }
}

DOObjective* do_objective_quadratic(const DOVector* q, const DOMatrix* P,
                                     double r, int n) {
    DOQuadraticParams* params = (DOQuadraticParams*)malloc(sizeof(DOQuadraticParams));
    params->P = (DOMatrix*)P;
    params->q = (DOVector*)q;
    params->r = r;
    DOObjective* obj = do_objective_create(DO_FUNC_QUADRATIC, n, params);
    obj->eval = quadratic_eval;
    obj->gradient = quadratic_gradient;
    obj->proximal = quadratic_proximal;
    obj->is_lipschitz_gradient = true;
    obj->L_lipschitz = 10.0;
    return obj;
}

DOObjective* do_objective_logistic(const DOMatrix* X, const double* y,
                                    int m, int d, double lambda) {
    DOLogisticParams* params = (DOLogisticParams*)malloc(sizeof(DOLogisticParams));
    params->X = (DOMatrix*)X;
    params->y = (double*)y;
    params->m_samples = m;
    params->d_features = d;
    params->lambda = lambda;
    DOObjective* obj = do_objective_create(DO_FUNC_LOGISTIC, d, params);
    obj->eval = logistic_eval;
    obj->gradient = logistic_gradient;
    obj->proximal = NULL;
    if(lambda>0.0) {
        obj->is_strongly_convex = true;
        obj->mu_strong_convexity = lambda;
    }
    obj->is_lipschitz_gradient = true;
    obj->L_lipschitz = 1.0+lambda;
    return obj;
}

DOObjective* do_objective_l1(double lambda, int n) {
    double* lp = (double*)malloc(sizeof(double));
    *lp = lambda;
    DOObjective* obj = do_objective_create(DO_FUNC_L1, n, lp);
    obj->eval = l1_eval;
    obj->gradient = l1_subgradient;
    obj->proximal = l1_proximal;
    obj->is_lipschitz_gradient = false;
    return obj;
}

DOObjective* do_objective_huber(double delta, int n) {
    HuberParams* hp = (HuberParams*)malloc(sizeof(HuberParams));
    hp->delta = delta;
    hp->n = n;
    DOObjective* obj = do_objective_create(DO_FUNC_HUBER, n, hp);
    obj->eval = huber_eval;
    obj->gradient = huber_gradient;
    obj->proximal = NULL;
    obj->is_lipschitz_gradient = true;
    obj->L_lipschitz = 1.0;
    return obj;
}

DOObjective* do_objective_elastic_net(double alpha, double lambda, int n) {
    ElasticNetParams* ep = (ElasticNetParams*)malloc(sizeof(ElasticNetParams));
    ep->alpha = alpha;
    ep->lambda = lambda;
    ep->n = n;
    DOObjective* obj = do_objective_create(DO_FUNC_ELASTIC_NET, n, ep);
    obj->eval = elastic_net_eval;
    obj->gradient = elastic_net_gradient;
    obj->proximal = NULL;
    obj->is_strongly_convex = (alpha < 1.0);
    obj->mu_strong_convexity = lambda*(1.0-alpha);
    obj->is_lipschitz_gradient = true;
    obj->L_lipschitz = lambda;
    return obj;
}

/* ====================================================================
 * Scalar Utilities
 * ==================================================================== */
double do_sigmoid(double x) {
    if(x >= 0.0) return 1.0/(1.0+exp(-x));
    double ex = exp(x);
    return ex/(1.0+ex);
}

double do_logistic_loss(double y, double wx) {
    double z = -y*wx;
    if(z > 0.0) return z + log(1.0+exp(-z));
    return log(1.0+exp(z));
}

double do_huber_loss(double r, double delta) {
    double a = fabs(r);
    return (a <= delta) ? 0.5*r*r : delta*(a-0.5*delta);
}

double do_soft_threshold_scalar(double x, double lambda) {
    if(x > lambda) return x-lambda;
    if(x < -lambda) return x+lambda;
    return 0.0;
}
