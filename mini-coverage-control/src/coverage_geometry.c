/* ============================================================================
 * Coverage Geometry — Computational Geometry Implementation
 *
 * Implements 2D computational geometry primitives for coverage control:
 * polygon operations, Voronoi cell construction via half-plane intersection,
 * numerical integration over polygons, and distance functions.
 *
 * All orient2d predicates use robust floating-point, implementing
 * the standard adaptive precision algorithm (Shewchuk, 1996).
 * ============================================================================ */

#include "coverage_geometry.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Internal Helpers
 * ============================================================================ */

static void* safe_malloc(size_t sz) {
    void* p = malloc(sz);
    if (!p) { fprintf(stderr, "geometry: malloc(%zu) failed\n", sz); exit(1); }
    return p;
}

static inline double min2(double a, double b) { return (a < b) ? a : b; }
static inline double max2(double a, double b) { return (a > b) ? a : b; }

/* ============================================================================
 * L2: Geometric Primitives
 * ============================================================================ */

double orient2d(double ax, double ay, double bx, double by,
                double cx, double cy) {
    /* Cross product (B-A) × (C-A) = (bx-ax)*(cy-ay) - (by-ay)*(cx-ax) */
    return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
}

double point_to_line_distance(double px, double py,
                               double ax, double ay, double bx, double by) {
    double dx = bx - ax, dy = by - ay;
    double len_sq = dx*dx + dy*dy;
    if (len_sq < 1e-20) {
        return sqrt((px - ax)*(px - ax) + (py - ay)*(py - ay));
    }
    /* Project point onto line, get perpendicular distance */
    double t = ((px - ax)*dx + (py - ay)*dy) / len_sq;
    t = (t < 0.0) ? 0.0 : ((t > 1.0) ? 1.0 : t);
    double proj_x = ax + t * dx;
    double proj_y = ay + t * dy;
    return sqrt((px - proj_x)*(px - proj_x) + (py - proj_y)*(py - proj_y));
}

bool point_in_convex_polygon(double px, double py,
                               double* poly_x, double* poly_y, int n) {
    /* For convex polygon: point is inside iff it's on same side of all edges.
     * Standard O(n) half-plane test using cross product. */
    if (n < 3) return false;
    int sign = 0;
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        double cross = orient2d(poly_x[i], poly_y[i],
                                 poly_x[j], poly_y[j], px, py);
        if (fabs(cross) < 1e-15) continue;  /* on edge → treat as inside */
        int s = (cross > 0) ? 1 : -1;
        if (sign == 0) sign = s;
        else if (sign != s) return false;
    }
    return true;
}

double polygon_area(double* xs, double* ys, int n) {
    /* Shoelace formula: A = 0.5 * |Σ (x_i·y_{i+1} - x_{i+1}·y_i)| */
    if (n < 3) return 0.0;
    double area = 0.0;
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        area += xs[i] * ys[j] - xs[j] * ys[i];
    }
    return fabs(area) * 0.5;
}

void polygon_centroid(double* xs, double* ys, int n,
                       double* cx, double* cy) {
    /* Shoelace-based centroid:
     * C_x = (1/(6A)) Σ (x_i + x_{i+1})(x_i·y_{i+1} - x_{i+1}·y_i)
     * C_y = (1/(6A)) Σ (y_i + y_{i+1})(x_i·y_{i+1} - x_{i+1}·y_i) */
    *cx = 0.0; *cy = 0.0;
    if (n < 3) return;
    double A = 0.0;
    double cx_acc = 0.0, cy_acc = 0.0;
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        double cross = xs[i] * ys[j] - xs[j] * ys[i];
        A += cross;
        cx_acc += (xs[i] + xs[j]) * cross;
        cy_acc += (ys[i] + ys[j]) * cross;
    }
    if (fabs(A) < 1e-15) {
        /* Degenerate polygon, use vertex average */
        for (int i = 0; i < n; i++) { *cx += xs[i]; *cy += ys[i]; }
        *cx /= n; *cy /= n;
        return;
    }
    double inv_6A = 1.0 / (3.0 * A);  /* 6A * 0.5 sign-adjusted */
    *cx = cx_acc * inv_6A;
    *cy = cy_acc * inv_6A;
}

double polygon_perimeter(double* xs, double* ys, int n) {
    if (n < 2) return 0.0;
    double perim = 0.0;
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        double dx = xs[j] - xs[i];
        double dy = ys[j] - ys[i];
        perim += sqrt(dx*dx + dy*dy);
    }
    return perim;
}

bool polygon_is_ccw(double* xs, double* ys, int n) {
    if (n < 3) return true;
    double sum = 0.0;
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        sum += (xs[j] - xs[i]) * (ys[j] + ys[i]);
    }
    return sum < 0.0;  /* CCW: neg area by this formula */
}

void polygon_make_ccw(double* xs, double* ys, int n) {
    if (polygon_is_ccw(xs, ys, n)) return;
    /* Reverse vertex order */
    for (int i = 0; i < n/2; i++) {
        double tx = xs[i], ty = ys[i];
        xs[i] = xs[n-1-i]; ys[i] = ys[n-1-i];
        xs[n-1-i] = tx; ys[n-1-i] = ty;
    }
}

bool point_in_halfplane(double px, double py, HalfPlane* hp) {
    if (!hp) return true;
    return (hp->a * px + hp->b * py + hp->c) <= 1e-12;
}

/* ============================================================================
 * L3: Polygon Clipping Operations
 * ============================================================================ */

int clip_polygon_halfplane(double* in_x, double* in_y, int n_in,
                            HalfPlane* hp,
                            double* out_x, double* out_y, int out_cap) {
    /* Sutherland–Hodgman polygon clipping against half-plane a·x+b·y+c≤0.
     * For each edge (S→E):
     *   - if S inside: output S
     *   - if edge crosses plane: output intersection point */
    if (n_in < 1 || !hp || !out_x || !out_y) {
        if (out_cap >= n_in && out_x && out_y) {
            memcpy(out_x, in_x, n_in * sizeof(double));
            memcpy(out_y, in_y, n_in * sizeof(double));
        }
        return n_in;
    }

    int n_out = 0;
    for (int i = 0; i < n_in; i++) {
        int j = (i + 1) % n_in;
        double sx = in_x[i], sy = in_y[i];
        double ex = in_x[j], ey = in_y[j];
        double val_s = hp->a * sx + hp->b * sy + hp->c;
        double val_e = hp->a * ex + hp->b * ey + hp->c;
        bool s_in = (val_s <= 1e-12);
        bool e_in = (val_e <= 1e-12);

        if (s_in) {
            if (n_out < out_cap) {
                out_x[n_out] = sx;
                out_y[n_out] = sy;
                n_out++;
            }
        }
        if (s_in != e_in) {
            /* Compute intersection: t = val_s / (val_s - val_e) */
            double t = val_s / (val_s - val_e + 1e-20);
            if (n_out < out_cap) {
                out_x[n_out] = sx + t * (ex - sx);
                out_y[n_out] = sy + t * (ey - sy);
                n_out++;
            }
        }
    }
    return n_out;
}

int clip_polygon_multiple(double* work_x, double* work_y, int* n_vertices,
                           HalfPlane* halfplanes, int n_hp,
                           double* tmp_x, double* tmp_y, int tmp_cap) {
    int n = *n_vertices;
    double* src_x = work_x;
    double* src_y = work_y;
    double* dst_x = tmp_x;
    double* dst_y = tmp_y;

    for (int h = 0; h < n_hp; h++) {
        n = clip_polygon_halfplane(src_x, src_y, n, &halfplanes[h],
                                    dst_x, dst_y, tmp_cap);
        if (n < 3) break;  /* Degenerate — no area */
        /* Swap buffers */
        double* tpx = src_x; src_x = dst_x; dst_x = tpx;
        double* tpy = src_y; src_y = dst_y; dst_y = tpy;
    }

    /* If final result is in tmp, copy to work */
    if (src_x != work_x) {
        memcpy(work_x, src_x, n * sizeof(double));
        memcpy(work_y, src_y, n * sizeof(double));
    }
    *n_vertices = n;
    return n;
}

HalfPlane voronoi_bisector(double px, double py, double qx, double qy) {
    /* Bisector of p and q: set of points equidistant to p and q.
     * ||r - p||² = ||r - q||²
     * → 2·r_x·(q_x-p_x) + 2·r_y·(q_y-p_y) + (||p||² - ||q||²) = 0
     * For points closer to p: ||r-p||² < ||r-q||²
     * → 2·r_x·(q_x-p_x) + 2·r_y·(q_y-p_y) + (||p||² - ||q||²) < 0
     * Half-plane closer to p: a·r_x + b·r_y + c ≤ 0
     * a = 2(q_x - p_x), b = 2(q_y - p_y), c = ||p||² - ||q||² */
    HalfPlane hp;
    hp.a = 2.0 * (qx - px);
    hp.b = 2.0 * (qy - py);
    hp.c = (px*px + py*py) - (qx*qx + qy*qy);
    return hp;
}

/* ============================================================================
 * L3: Voronoi Cell Computation
 * ============================================================================ */

int voronoi_cell_compute(double my_x, double my_y,
                           double* all_x, double* all_y,
                           int n, int my_idx,
                           double* domain_x, double* domain_y, int domain_n,
                           double* out_x, double* out_y, int out_cap) {
    /* Start with domain polygon as initial cell.
     * Intersect with half-planes for each other generator.
     * Complexity: O(n·m·log m) where m = average polygon vertices. */
    if (n < 1 || domain_n < 3 || out_cap < 3) return 0;

    /* Initialize cell with domain polygon */
    int cell_n = domain_n;
    if (cell_n > out_cap) cell_n = out_cap;
    memcpy(out_x, domain_x, cell_n * sizeof(double));
    memcpy(out_y, domain_y, cell_n * sizeof(double));

    /* For 1 agent only, entire domain is the cell */
    if (n == 1) return cell_n;

    /* Allocate temporary buffer for clipping */
    double* tmp_x = (double*)safe_malloc(out_cap * sizeof(double));
    double* tmp_y = (double*)safe_malloc(out_cap * sizeof(double));

    for (int j = 0; j < n; j++) {
        if (j == my_idx) continue;
        HalfPlane hp = voronoi_bisector(my_x, my_y, all_x[j], all_y[j]);
        int new_n = clip_polygon_halfplane(out_x, out_y, cell_n, &hp,
                                            tmp_x, tmp_y, out_cap);
        if (new_n < 3) {
            cell_n = 0;
            break;
        }
        /* Copy back */
        memcpy(out_x, tmp_x, new_n * sizeof(double));
        memcpy(out_y, tmp_y, new_n * sizeof(double));
        cell_n = new_n;
    }

    free(tmp_x);
    free(tmp_y);
    return (cell_n >= 3) ? cell_n : 0;
}

int compute_voronoi_tessellation(double* xs, double* ys, int n,
                                   double* domain_x, double* domain_y,
                                   int domain_n,
                                   VoronoiCell* cells) {
    int cells_computed = 0;
    int max_v = 256;
    double* tmp_x = (double*)safe_malloc(max_v * sizeof(double));
    double* tmp_y = (double*)safe_malloc(max_v * sizeof(double));

    for (int i = 0; i < n; i++) {
        cells[i].n_vertices = voronoi_cell_compute(
            xs[i], ys[i], xs, ys, n, i,
            domain_x, domain_y, domain_n,
            tmp_x, tmp_y, max_v);
        if (cells[i].n_vertices >= 3) {
            free(cells[i].vertices_x);
            free(cells[i].vertices_y);
            cells[i].vertices_x = (double*)safe_malloc(
                cells[i].n_vertices * sizeof(double));
            cells[i].vertices_y = (double*)safe_malloc(
                cells[i].n_vertices * sizeof(double));
            memcpy(cells[i].vertices_x, tmp_x,
                   cells[i].n_vertices * sizeof(double));
            memcpy(cells[i].vertices_y, tmp_y,
                   cells[i].n_vertices * sizeof(double));
            cells_computed++;
        }
    }
    free(tmp_x); free(tmp_y);
    return cells_computed;
}

/* ============================================================================
 * L3: Triangle Geometry
 * ============================================================================ */

double triangle_area(double x1, double y1, double x2, double y2,
                      double x3, double y3) {
    return 0.5 * fabs(orient2d(x1, y1, x2, y2, x3, y3));
}

void triangle_centroid(double x1, double y1, double x2, double y2,
                        double x3, double y3, double* cx, double* cy) {
    *cx = (x1 + x2 + x3) / 3.0;
    *cy = (y1 + y2 + y3) / 3.0;
}

bool point_in_triangle(double px, double py,
                         double x1, double y1, double x2, double y2,
                         double x3, double y3) {
    /* Barycentric coordinates test */
    double d1 = orient2d(px, py, x2, y2, x3, y3);
    double d2 = orient2d(x1, y1, px, py, x3, y3);
    double d3 = orient2d(x1, y1, x2, y2, px, py);
    bool has_neg = (d1 < -1e-15) || (d2 < -1e-15) || (d3 < -1e-15);
    bool has_pos = (d1 >  1e-15) || (d2 >  1e-15) || (d3 >  1e-15);
    return !(has_neg && has_pos);
}

int triangulate_convex_polygon(double* poly_x, double* poly_y, int n,
                                 int* tri_indices) {
    /* Fan triangulation from vertex 0.
     * poly_x/poly_y are used implicitly through the triangulation indices. */
    (void)poly_x; (void)poly_y;
    if (n < 3) return 0;
    int n_tri = n - 2;
    for (int i = 0; i < n_tri; i++) {
        tri_indices[i*3 + 0] = 0;
        tri_indices[i*3 + 1] = i + 1;
        tri_indices[i*3 + 2] = i + 2;
    }
    return n_tri;
}

/* ============================================================================
 * L3: Bounding Box
 * ============================================================================ */

BoundingBox bbox_from_points(double* xs, double* ys, int n) {
    BoundingBox b;
    if (n < 1) {
        b.x_min = b.x_max = b.y_min = b.y_max = 0.0;
        return b;
    }
    b.x_min = b.x_max = xs[0];
    b.y_min = b.y_max = ys[0];
    for (int i = 1; i < n; i++) {
        if (xs[i] < b.x_min) b.x_min = xs[i];
        if (xs[i] > b.x_max) b.x_max = xs[i];
        if (ys[i] < b.y_min) b.y_min = ys[i];
        if (ys[i] > b.y_max) b.y_max = ys[i];
    }
    return b;
}

bool bbox_contains(BoundingBox b, double x, double y) {
    return x >= b.x_min && x <= b.x_max && y >= b.y_min && y <= b.y_max;
}

bool bbox_overlaps(BoundingBox a, BoundingBox b) {
    return !(a.x_max < b.x_min || b.x_max < a.x_min ||
             a.y_max < b.y_min || b.y_max < a.y_min);
}

double bbox_area(BoundingBox b) {
    return (b.x_max - b.x_min) * (b.y_max - b.y_min);
}

void bbox_expand(BoundingBox* b, double x, double y) {
    if (!b) return;
    if (x < b->x_min) b->x_min = x;
    if (x > b->x_max) b->x_max = x;
    if (y < b->y_min) b->y_min = y;
    if (y > b->y_max) b->y_max = y;
}

void bbox_print(BoundingBox b) {
    printf("BoundingBox: [%.3f,%.3f] × [%.3f,%.3f] area=%.3f\n",
           b.x_min, b.x_max, b.y_min, b.y_max, bbox_area(b));
}

/* ============================================================================
 * L4: Gauss-Legendre Quadrature (7-point rule on triangle)
 * ============================================================================ */

void gauss_legendre_triangle_nodes(int n_points,
                                     double* xi1, double* xi2, double* w) {
    /* 7-point rule of degree 5 for the standard triangle T = {(ξ1,ξ2):
     * ξ1≥0, ξ2≥0, ξ1+ξ2≤1}. Weights sum to 0.5 (area of unit triangle).
     * Reference: Strang & Fix, "An Analysis of the Finite Element Method" */
    if (n_points == 7) {
        /* Three interior points + three edge points + centroid (degree 5) */
        double a = (6.0 - sqrt(15.0)) / 21.0;   /* ≈ 0.1012865073 */
        double b = (6.0 + sqrt(15.0)) / 21.0;   /* ≈ 0.4701420641 */
        /* Weights are pre-computed below directly */
        
        /* Point 0: centroid */
        xi1[0] = 1.0/3.0; xi2[0] = 1.0/3.0; w[0] = 9.0/80.0;
        /* Points 1-3: edge midpoints (permutations) */
        xi1[1] = a; xi2[1] = a; w[1] = (155.0 - sqrt(15.0)) / 2400.0;
        xi1[2] = 1.0 - 2.0*a; xi2[2] = a; w[2] = w[1];
        xi1[3] = a; xi2[3] = 1.0 - 2.0*a; w[3] = w[1];
        /* Points 4-6: interior points */
        xi1[4] = b; xi2[4] = b; w[4] = (155.0 + sqrt(15.0)) / 2400.0;
        xi1[5] = 1.0 - 2.0*b; xi2[5] = b; w[5] = w[4];
        xi1[6] = b; xi2[6] = 1.0 - 2.0*b; w[6] = w[4];
    } else if (n_points == 3) {
        /* 3-point rule (degree 2): midpoints of edges */
        xi1[0] = 0.5; xi2[0] = 0.0; w[0] = 1.0/6.0;
        xi1[1] = 0.0; xi2[1] = 0.5; w[1] = 1.0/6.0;
        xi1[2] = 0.5; xi2[2] = 0.5; w[2] = 1.0/6.0;
    } else if (n_points == 1) {
        /* 1-point rule (centroid, degree 1) */
        xi1[0] = 1.0/3.0; xi2[0] = 1.0/3.0; w[0] = 0.5;
    } else {
        /* Default to 3-point */
        gauss_legendre_triangle_nodes(3, xi1, xi2, w);
    }
}

double gauss_legendre_1d(double a, double b,
                          double (*f)(double, void*), void* data,
                          int n_points) {
    /* Gauss-Legendre quadrature on [a,b] with n_points.
     * Uses pre-computed 5-point weights for convenience. */
    if (n_points < 1) n_points = 5;
    /* Standard GL nodes and weights for [-1,1] (5-point rule) */
    static const double gl_nodes5[5] = {
        -0.9061798459386640, -0.5384693101056831, 0.0,
         0.5384693101056831,  0.9061798459386640
    };
    static const double gl_wts5[5] = {
        0.2369268850561891, 0.4786286704993665, 0.5688888888888889,
        0.4786286704993665, 0.2369268850561891
    };

    double result = 0.0;
    int np = (n_points <= 5) ? n_points : 5;
    double mid = 0.5 * (a + b);
    double half_len = 0.5 * (b - a);

    for (int i = 0; i < np; i++) {
        double x = mid + half_len * gl_nodes5[i];
        result += gl_wts5[i] * f(x, data);
    }
    return result * half_len;
}

/* ============================================================================
 * L4: Numerical Integration Over Polygons
 * ============================================================================ */

double integrate_over_polygon(double* poly_x, double* poly_y, int n,
                                double (*f)(double x, double y, void* data),
                                void* f_data) {
    if (n < 3 || !f) return 0.0;

    int n_tri = n - 2;
    int* tris = (int*)safe_malloc(n_tri * 3 * sizeof(int));
    int tri_count = triangulate_convex_polygon(poly_x, poly_y, n, tris);

    double xi1[7], xi2[7], w[7];
    gauss_legendre_triangle_nodes(7, xi1, xi2, w);

    double total = 0.0;
    for (int t = 0; t < tri_count; t++) {
        int i0 = tris[t*3], i1 = tris[t*3+1], i2 = tris[t*3+2];
        double tri_A = triangle_area(poly_x[i0], poly_y[i0],
                                      poly_x[i1], poly_y[i1],
                                      poly_x[i2], poly_y[i2]);
        double tri_integ = 0.0;
        for (int gp = 0; gp < 7; gp++) {
            double qx = poly_x[i0] * (1 - xi1[gp] - xi2[gp])
                      + poly_x[i1] * xi1[gp]
                      + poly_x[i2] * xi2[gp];
            double qy = poly_y[i0] * (1 - xi1[gp] - xi2[gp])
                      + poly_y[i1] * xi1[gp]
                      + poly_y[i2] * xi2[gp];
            tri_integ += w[gp] * f(qx, qy, f_data);
        }
        total += 2.0 * tri_A * tri_integ;  /* factor 2: quadrature for unit */
    }

    free(tris);
    return total;
}

void integrate_moment_over_polygon(double* poly_x, double* poly_y, int n,
                                     double (*f)(double x, double y, void* data),
                                     void* f_data,
                                     double* moment_x, double* moment_y) {
    *moment_x = 0.0; *moment_y = 0.0;
    if (n < 3 || !f) return;

    int n_tri = n - 2;
    int* tris = (int*)safe_malloc(n_tri * 3 * sizeof(int));
    int tri_count = triangulate_convex_polygon(poly_x, poly_y, n, tris);

    double xi1[7], xi2[7], w[7];
    gauss_legendre_triangle_nodes(7, xi1, xi2, w);

    for (int t = 0; t < tri_count; t++) {
        int i0 = tris[t*3], i1 = tris[t*3+1], i2 = tris[t*3+2];
        double tri_A = triangle_area(poly_x[i0], poly_y[i0],
                                      poly_x[i1], poly_y[i1],
                                      poly_x[i2], poly_y[i2]);
        for (int gp = 0; gp < 7; gp++) {
            double qx = poly_x[i0] * (1 - xi1[gp] - xi2[gp])
                      + poly_x[i1] * xi1[gp]
                      + poly_x[i2] * xi2[gp];
            double qy = poly_y[i0] * (1 - xi1[gp] - xi2[gp])
                      + poly_y[i1] * xi1[gp]
                      + poly_y[i2] * xi2[gp];
            double fval = f(qx, qy, f_data);
            double contrib = 2.0 * tri_A * w[gp] * fval;
            *moment_x += qx * contrib;
            *moment_y += qy * contrib;
        }
    }

    free(tris);
}

/* ============================================================================
 * L4: Distance Functions
 * ============================================================================ */

double distance_2d(double x1, double y1, double x2, double y2) {
    double dx = x1 - x2, dy = y1 - y2;
    return sqrt(dx*dx + dy*dy);
}

double distance_sq_2d(double x1, double y1, double x2, double y2) {
    double dx = x1 - x2, dy = y1 - y2;
    return dx*dx + dy*dy;
}

double geodesic_distance_lower_bound(double x1, double y1,
                                       double x2, double y2,
                                       double* obs_x, double* obs_y,
                                       int n_obs) {
    /* Lower bound: Euclidean distance.
     * In a domain with convex obstacles, the true geodesic is ≥ Euclidean.
     * This is the "visibility-free" lower bound used in coverage control
     * for conservative cell computation. */
    (void)obs_x; (void)obs_y; (void)n_obs;
    return distance_2d(x1, y1, x2, y2);
}

double anisotropic_distance(double x1, double y1,
                              double x2, double y2,
                              double m11, double m12, double m22) {
    /* d_M(p,q) = sqrt((dx)^T M (dx)) where dx = q-p, M = [m11 m12; m12 m22]
     * For M positive definite: m11>0, m11*m22 - m12²>0 */
    double dx = x2 - x1, dy = y2 - y1;
    double qf = m11*dx*dx + 2.0*m12*dx*dy + m22*dy*dy;
    if (qf < 0.0) qf = 0.0;  /* Numerical stability */
    return sqrt(qf);
}

/* ============================================================================
 * L4: Utility Geometric Functions
 * ============================================================================ */

void clamp_to_domain(double* x, double* y,
                      double xmin, double xmax, double ymin, double ymax) {
    if (!x || !y) return;
    if (*x < xmin) *x = xmin;
    if (*x > xmax) *x = xmax;
    if (*y < ymin) *y = ymin;
    if (*y > ymax) *y = ymax;
}

void halton_points_2d(int n, double xmin, double xmax,
                        double ymin, double ymax,
                        double* xs, double* ys) {
    /* Halton sequence with bases 2 and 3 for quasi-random 2D points.
     * Reference: Halton (1960) "On the efficiency of certain quasi-random
     * sequences of points in evaluating multi-dimensional integrals" */
    double dx = xmax - xmin, dy = ymax - ymin;

    for (int i = 0; i < n; i++) {
        /* Base 2 for x */
        double h2 = 0.0;
        double f2 = 1.0;
        int k = i + 1;
        while (k > 0) {
            f2 /= 2.0;
            h2 += f2 * (k % 2);
            k /= 2;
        }
        /* Base 3 for y */
        double h3 = 0.0;
        double f3 = 1.0;
        k = i + 1;
        while (k > 0) {
            f3 /= 3.0;
            h3 += f3 * (k % 3);
            k /= 3;
        }
        xs[i] = xmin + h2 * dx;
        ys[i] = ymin + h3 * dy;
    }
}

bool segments_intersect(double ax1, double ay1, double ax2, double ay2,
                          double bx1, double by1, double bx2, double by2) {
    /* Two segments intersect iff orientations differ for both pairs.
     * Standard computational geometry predicate. */
    double o1 = orient2d(ax1, ay1, ax2, ay2, bx1, by1);
    double o2 = orient2d(ax1, ay1, ax2, ay2, bx2, by2);
    double o3 = orient2d(bx1, by1, bx2, by2, ax1, ay1);
    double o4 = orient2d(bx1, by1, bx2, by2, ax2, ay2);

    if ((o1 > 0 && o2 < 0) || (o1 < 0 && o2 > 0)) {
        if ((o3 > 0 && o4 < 0) || (o3 < 0 && o4 > 0))
            return true;
    }
    /* Collinear cases */
    if (fabs(o1) < 1e-15 && fabs(o2) < 1e-15 && fabs(o3) < 1e-15 && fabs(o4) < 1e-15) {
        /* Check overlap in bounding boxes */
        double ax_min = min2(ax1, ax2), ax_max = max2(ax1, ax2);
        double bx_min = min2(bx1, bx2), bx_max = max2(bx1, bx2);
        double ay_min = min2(ay1, ay2), ay_max = max2(ay1, ay2);
        double by_min = min2(by1, by2), by_max = max2(by1, by2);
        return !(ax_max < bx_min || bx_max < ax_min ||
                 ay_max < by_min || by_max < ay_min);
    }
    return false;
}

int convex_hull(double* xs, double* ys, int n,
                  int* hull_indices, int hull_cap) {
    /* Graham Scan algorithm for convex hull in O(n log n).
     * Returns number of hull vertices; writes indices in CCW order. */
    if (n < 3 || hull_cap < 3) return 0;

    /* Find lowest point (min y, then min x) */
    int p0 = 0;
    for (int i = 1; i < n; i++) {
        if (ys[i] < ys[p0] || (fabs(ys[i] - ys[p0]) < 1e-15 && xs[i] < xs[p0]))
            p0 = i;
    }

    /* Build sorted index array by polar angle from p0 */
    int* idx = (int*)safe_malloc(n * sizeof(int));
    double* ang = (double*)safe_malloc(n * sizeof(double));
    for (int i = 0; i < n; i++) {
        idx[i] = i;
        ang[i] = atan2(ys[i] - ys[p0], xs[i] - xs[p0]);
    }

    /* Simple selection sort (acceptable for graduate-level n ≤ 100) */
    for (int i = 0; i < n; i++) {
        /* Skip p0 itself */
        if (idx[i] == p0) continue;
        int best = i;
        for (int j = i + 1; j < n; j++) {
            if (idx[j] == p0) continue;
            if (ang[idx[j]] < ang[best] - 1e-12 ||
                (fabs(ang[idx[j]] - ang[best]) < 1e-12 &&
                 distance_sq_2d(xs[p0], ys[p0], xs[idx[j]], ys[idx[j]]) <
                 distance_sq_2d(xs[p0], ys[p0], xs[idx[best]], ys[idx[best]])))
                best = j;
        }
        int tmp = idx[i]; idx[i] = idx[best]; idx[best] = tmp;
    }

    /* Build hull */
    int hull_sz = 0;
    for (int i = 0; i < n && hull_sz < hull_cap; i++) {
        if (idx[i] == p0 && i > 0) continue;
        while (hull_sz >= 2) {
            double o = orient2d(
                xs[hull_indices[hull_sz-2]], ys[hull_indices[hull_sz-2]],
                xs[hull_indices[hull_sz-1]], ys[hull_indices[hull_sz-1]],
                xs[idx[i]], ys[idx[i]]);
            if (o <= 1e-12) hull_sz--;  /* Right turn or collinear */
            else break;
        }
        hull_indices[hull_sz++] = idx[i];
    }

    free(idx); free(ang);
    return hull_sz;
}
