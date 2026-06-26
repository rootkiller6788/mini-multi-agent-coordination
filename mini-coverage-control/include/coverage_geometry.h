#ifndef COVERAGE_GEOMETRY_H
#define COVERAGE_GEOMETRY_H

#include "coverage_core.h"
#include <stdbool.h>

/* ============================================================================
 * Coverage Geometry — Computational Geometry Primitives
 *
 * All geometric operations needed for Voronoi tessellation, centroid
 * computation, polygon clipping, and numerical integration over cells.
 *
 * The module implements standard computational geometry algorithms:
 *   - Shewchuk (1996) robust orientation predicates
 *   - Sutherland–Hodgman polygon clipping
 *   - Shoelace formula for polygon area/centroid
 *   - Fortune's sweep-line for Voronoi (via half-plane intersection)
 *   - Gauss-Legendre quadrature for cell integration
 * ============================================================================ */

/* --- L2: Geometric Primitives --- */

/** Orientation test: 2D cross product sign
 *  >0: counter-clockwise, <0: clockwise, =0: collinear */
double orient2d(double ax, double ay, double bx, double by,
                double cx, double cy);

/** Signed distance from point to line defined by two points */
double point_to_line_distance(double px, double py,
                               double ax, double ay, double bx, double by);

/** Point-in-convex-polygon test via winding number */
bool point_in_convex_polygon(double px, double py,
                               double* poly_x, double* poly_y, int n);

/** Convex polygon area via shoelace formula
 *  Area = 0.5 * |Σ (x_i y_{i+1} - x_{i+1} y_i)| */
double polygon_area(double* xs, double* ys, int n);

/** Polygon centroid via shoelace formula */
void polygon_centroid(double* xs, double* ys, int n,
                       double* cx, double* cy);

/** Polygon perimeter */
double polygon_perimeter(double* xs, double* ys, int n);

/** Check if polygon vertices are ordered counter-clockwise */
bool polygon_is_ccw(double* xs, double* ys, int n);

/** Orient polygon to counter-clockwise order (in-place) */
void polygon_make_ccw(double* xs, double* ys, int n);

/** Whether a point is inside a convex polygon (half-plane test) */
bool point_in_halfplane(double px, double py, HalfPlane* hp);

/* --- L3: Polygon Clipping Operations --- */

/** Clip a convex polygon against a half-plane.
 *  Returns the clipped polygon vertex count.
 *  Requires input/output buffers of sufficient size. */
int clip_polygon_halfplane(double* in_x, double* in_y, int n_in,
                            HalfPlane* hp,
                            double* out_x, double* out_y, int out_cap);

/** Clip polygon against multiple half-planes in sequence.
 *  Returns final vertex count. */
int clip_polygon_multiple(double* work_x, double* work_y, int* n_vertices,
                           HalfPlane* halfplanes, int n_hp,
                           double* tmp_x, double* tmp_y, int tmp_cap);

/** Construct half-plane of points closer to p than to q (Voronoi bisector) */
HalfPlane voronoi_bisector(double px, double py, double qx, double qy);

/* --- L3: Voronoi Cell Geometry --- */

/** Compute one Voronoi cell by intersecting half-planes relative to
 *  all other generators, clipped to domain boundary.
 *
 *  @param my_x, my_y    position of this cell's generator
 *  @param all_x, all_y  positions of all generators
 *  @param n             total generator count
 *  @param my_idx        index of this generator in the arrays
 *  @param domain_x, domain_y  domain boundary vertices
 *  @param domain_n      number of domain boundary vertices
 *  @param out_x, out_y  output arrays for cell vertices
 *  @param out_cap       capacity of output arrays
 *  @return              number of vertices in the cell */
int voronoi_cell_compute(double my_x, double my_y,
                           double* all_x, double* all_y,
                           int n, int my_idx,
                           double* domain_x, double* domain_y, int domain_n,
                           double* out_x, double* out_y, int out_cap);

/** Vornoi tessellation: compute all cells for all generators
 *  @return total number of cells successfully computed */
int compute_voronoi_tessellation(double* xs, double* ys, int n,
                                   double* domain_x, double* domain_y,
                                   int domain_n,
                                   VoronoiCell* cells);

/* --- L3: Triangle Geometry (for integration) --- */

/** Area of triangle given three vertices */
double triangle_area(double x1, double y1, double x2, double y2,
                      double x3, double y3);

/** Centroid of triangle */
void triangle_centroid(double x1, double y1, double x2, double y2,
                        double x3, double y3, double* cx, double* cy);

/** Check if point lies inside triangle (barycentric test) */
bool point_in_triangle(double px, double py,
                         double x1, double y1, double x2, double y2,
                         double x3, double y3);

/** Triangulate a convex polygon into triangle fan.
 *  @param poly_x, poly_y  polygon vertices (n >= 3)
 *  @param n               vertex count
 *  @param tri_indices     output: (n-2)*3 ints, each triplet = one triangle
 *                          indices into poly_x/poly_y
 *  @return                number of triangles (= n-2) */
int triangulate_convex_polygon(double* poly_x, double* poly_y, int n,
                                 int* tri_indices);

/* --- L3: Bounding Volume Hierarchy (for efficient region queries) --- */

typedef struct {
    double x_min, x_max;
    double y_min, y_max;
} BoundingBox;

BoundingBox bbox_from_points(double* xs, double* ys, int n);
BoundingBox bbox_from_bbox(BoundingBox b); /* identity */
bool bbox_contains(BoundingBox b, double x, double y);
bool bbox_overlaps(BoundingBox a, BoundingBox b);
double bbox_area(BoundingBox b);
void bbox_expand(BoundingBox* b, double x, double y);
void bbox_print(BoundingBox b);

/* --- L4: Numerical Integration Over Polygons --- */

/** Integrate a scalar function over a convex polygon using
 *  triangle decomposition + Gauss-Legendre quadrature (7-point rule).
 *
 *  @param poly_x, poly_y  polygon vertices
 *  @param n               vertex count
 *  @param f               integrand function (x,y) -> value
 *  @param f_data          user data pointer passed to f
 *  @return                numerical integral */
double integrate_over_polygon(double* poly_x, double* poly_y, int n,
                                double (*f)(double x, double y, void* data),
                                void* f_data);

/** Integrate with momentum: returns (∫x·f, ∫y·f) for centroid calculation.
 *  Uses the same triangle decomposition and 7-point Gauss-Legendre rule. */
void integrate_moment_over_polygon(double* poly_x, double* poly_y, int n,
                                     double (*f)(double x, double y, void* data),
                                     void* f_data,
                                     double* moment_x, double* moment_y);

/** 7-point Gauss-Legendre quadrature weights and nodes for triangle */
void gauss_legendre_triangle_nodes(int n_points,
                                     double* xi1, double* xi2, double* w);

/** Generic Gauss-Legendre quadrature over [a,b] */
double gauss_legendre_1d(double a, double b,
                          double (*f)(double, void*), void* data,
                          int n_points);

/* --- L4: Distance Functions --- */

/** Euclidean distance between two 2D points */
double distance_2d(double x1, double y1, double x2, double y2);

/** Squared Euclidean distance (avoids sqrt for performance) */
double distance_sq_2d(double x1, double y1, double x2, double y2);

/** Geodesic distance on a rectangular domain with obstacles approximated
 *  by straight-line distance (serves as lower bound) */
double geodesic_distance_lower_bound(double x1, double y1,
                                       double x2, double y2,
                                       double* obs_x, double* obs_y,
                                       int n_obs);

/** Anisotropic distance with metric tensor M (2x2 symmetric positive def.)
 *  d_M(p,q) = sqrt((q-p)^T M (q-p)) */
double anisotropic_distance(double x1, double y1,
                              double x2, double y2,
                              double m11, double m12, double m22);

/* --- Utility geometric functions --- */

/** Clamp a point to stay within domain boundaries */
void clamp_to_domain(double* x, double* y,
                      double xmin, double xmax, double ymin, double ymax);

/** Generate n quasi-random points in a rectangle using Halton sequence */
void halton_points_2d(int n, double xmin, double xmax,
                        double ymin, double ymax,
                        double* xs, double* ys);

/** Line segment intersection test, returns true if segments intersect */
bool segments_intersect(double ax1, double ay1, double ax2, double ay2,
                          double bx1, double by1, double bx2, double by2);

/** Convex hull (Graham scan) of point set, returns hull size */
int convex_hull(double* xs, double* ys, int n,
                  int* hull_indices, int hull_cap);

#endif
