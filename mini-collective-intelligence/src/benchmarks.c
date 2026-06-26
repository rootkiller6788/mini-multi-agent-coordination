/*
 * benchmarks.c - Standard Benchmark Functions for Optimization (L6 Canonical)
 *
 * Each function is a well-known test problem for optimization algorithms.
 * All are minimization problems with known global minima.
 *
 * Reference:
 *   Jamil, Yang (2013) "A Literature Survey of Benchmark Functions
 *     For Global Optimization Problems", Int. J. Math. Modelling
 *
 * Courses: Used across all optimization courses (Stanford CS229,
 *          MIT 6.883, Berkeley CS287, CMU 15-494, ETH 263-4200)
 */

#include "swarm_optimization.h"
#include <math.h>
#include <string.h>

/* Sphere: f(x) = sum x_i^2, global min f(0,...,0) = 0 */
double ci_benchmark_sphere(const double* x, int dim) {
    double sum = 0.0;
    for (int i = 0; i < dim; i++) sum += x[i] * x[i];
    return sum;
}

/*
 * Rastrigin: f(x) = 10*d + sum[x_i^2 - 10*cos(2*pi*x_i)]
 * Highly multimodal, many local minima.
 * Global min f(0,...,0) = 0, search range [-5.12, 5.12]
 */
double ci_benchmark_rastrigin(const double* x, int dim) {
    double sum = 10.0 * dim;
    for (int i = 0; i < dim; i++)
        sum += x[i] * x[i] - 10.0 * cos(2.0 * CI_PI * x[i]);
    return sum;
}

/*
 * Rosenbrock (banana function):
 * f(x) = sum_{i=1}^{d-1} [100*(x_{i+1} - x_i^2)^2 + (1 - x_i)^2]
 * Non-convex, global min f(1,...,1) = 0, search [-5, 10]
 */
double ci_benchmark_rosenbrock(const double* x, int dim) {
    double sum = 0.0;
    for (int i = 0; i < dim - 1; i++) {
        double t1 = x[i+1] - x[i] * x[i];
        double t2 = 1.0 - x[i];
        sum += 100.0 * t1 * t1 + t2 * t2;
    }
    return sum;
}

/*
 * Ackley: f(x) = -20*exp(-0.2*sqrt(1/d * sum x_i^2))
 *                - exp(1/d * sum cos(2*pi*x_i)) + 20 + e
 * Nearly flat outer region with many local minima.
 * Global min f(0,...,0) = 0, search [-32, 32]
 */
double ci_benchmark_ackley(const double* x, int dim) {
    double sum1 = 0.0, sum2 = 0.0;
    for (int i = 0; i < dim; i++) {
        sum1 += x[i] * x[i];
        sum2 += cos(2.0 * CI_PI * x[i]);
    }
    double term1 = -20.0 * exp(-0.2 * sqrt(sum1 / dim));
    double term2 = -exp(sum2 / dim);
    return term1 + term2 + 20.0 + CI_E;
}

/*
 * Griewank: f(x) = 1 + 1/4000 * sum x_i^2 - prod cos(x_i / sqrt(i+1))
 * Global min f(0,...,0) = 0, search [-600, 600]
 */
double ci_benchmark_griewank(const double* x, int dim) {
    double sum = 0.0, prod = 1.0;
    for (int i = 0; i < dim; i++) {
        sum += x[i] * x[i];
        prod *= cos(x[i] / sqrt((double)(i + 1)));
    }
    return 1.0 + sum / 4000.0 - prod;
}

/*
 * Schwefel: f(x) = 418.9829*d - sum x_i * sin(sqrt(|x_i|))
 * Global min f(420.9687,...,420.9687) = 0, search [-500, 500]
 */
double ci_benchmark_schwefel(const double* x, int dim) {
    double sum = 0.0;
    for (int i = 0; i < dim; i++)
        sum += x[i] * sin(sqrt(fabs(x[i])));
    return 418.9829 * dim - sum;
}

/*
 * Michalewicz: f(x) = -sum sin(x_i) * [sin((i+1)*x_i^2 / pi)]^{2*m}
 * with m = 10. Multimodal, search [0, pi]
 */
double ci_benchmark_michalewicz(const double* x, int dim) {
    double sum = 0.0;
    for (int i = 0; i < dim; i++) {
        double term = sin((i + 1) * x[i] * x[i] / CI_PI);
        sum += sin(x[i]) * pow(term, 20);
    }
    return -sum;
}

/*
 * Levy N.13: complex multimodal benchmark
 * f(x) = sin^2(3*pi*x_1) + (x_1 - 1)^2*(1 + sin^2(3*pi*x_2))
 *        + (x_2 - 1)^2*(1 + sin^2(2*pi*x_2))
 * For 2D: global min f(1,1) = 0, search [-10, 10]
 */
double ci_benchmark_levy_n13(const double* x, int dim) {
    if (dim < 2) return ci_benchmark_sphere(x, dim);
    double w1 = 1.0 + (x[0] - 1.0) / 4.0;
    double w2 = 1.0 + (x[1] - 1.0) / 4.0;
    double term1 = sin(CI_PI * w1) * sin(CI_PI * w1);
    double term2 = (w1 - 1.0) * (w1 - 1.0)
                 * (1.0 + 10.0 * sin(CI_PI * w1 + 1.0) * sin(CI_PI * w1 + 1.0));
    double term3 = (w2 - 1.0) * (w2 - 1.0)
                 * (1.0 + sin(2.0 * CI_PI * w2) * sin(2.0 * CI_PI * w2));
    return term1 + term2 + term3;
}

/* =========================================================================
 * Benchmark lookup
 * ========================================================================= */

typedef struct {
    const char* name;
    FitnessFunction func;
    double global_min;
} BenchmarkEntry;

static BenchmarkEntry bench_table[] = {
    {"sphere",     ci_benchmark_sphere,     0.0},
    {"rastrigin",  ci_benchmark_rastrigin,  0.0},
    {"rosenbrock", ci_benchmark_rosenbrock, 0.0},
    {"ackley",     ci_benchmark_ackley,     0.0},
    {"griewank",   ci_benchmark_griewank,   0.0},
    {"schwefel",   ci_benchmark_schwefel,   0.0},
    {"michalewicz",ci_benchmark_michalewicz,-1.8013}, /* approx for 2D */
    {"levy_n13",   ci_benchmark_levy_n13,   0.0},
    {NULL, NULL, 0.0}
};

FitnessFunction ci_benchmark_get(const char* name) {
    if (!name) return NULL;
    for (int i = 0; bench_table[i].name; i++)
        if (strcmp(bench_table[i].name, name) == 0)
            return bench_table[i].func;
    return NULL;
}

double ci_benchmark_global_minimum(const char* name) {
    if (!name) return 0.0;
    for (int i = 0; bench_table[i].name; i++)
        if (strcmp(bench_table[i].name, name) == 0)
            return bench_table[i].global_min;
    return 0.0;
}

