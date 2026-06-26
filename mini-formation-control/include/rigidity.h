/**
 * @file rigidity.h
 * @brief Graph rigidity theory for formation control.
 *
 * Knowledge Coverage: L3 Mathematical Structures, L8 Advanced Topics
 *
 * Rigidity theory characterizes when a framework (graph + positions)
 * uniquely determines inter-agent distances, which is essential
 * for formation shape uniqueness.
 *
 * Key results:
 * - Laman's theorem (1970): 2D generic minimal rigidity
 * - Asimow & Roth (1978): infinitesimal rigidity in all dimensions
 * - Connelly (1982, 2005): global and universal rigidity via stress matrices
 * - Gortler & Thurston (2014): universal rigidity characterization
 *
 * Curriculum:
 * - CMU 16-715 (rigidity theory in formation control)
 * - ETH 263-5900 (graph rigidity for multi-agent systems)
 * - Cambridge Part III (structural rigidity)
 */

#ifndef RIGIDITY_H
#define RIGIDITY_H

#include "formation_types.h"

/* L3: Rigidity classification */

/* Check if framework is globally rigid: distances uniquely determine
 * positions up to rigid body motions. Weaker than universal rigidity. */
int framework_is_globally_rigid_full(const Framework *fw, double tol);

/* Check if framework is universally rigid: unique in ALL dimensions.
 * Requires PSD stress matrix of rank n-d-1 (Connelly/Gortler-Thurston). */
int framework_is_universally_rigid(const Framework *fw);

/* L5: Henneberg construction operations */

/* Henneberg type I: Add vertex, connect to d existing vertices.
 * For 2D: connect to 2 vertices. Preserves minimal rigidity. */
void henneberg_type_I(Framework *fw, double px, double py);

/* Henneberg type II: Add vertex, remove edge, add 3 edges (2D).
 * More complex operation that also preserves minimal rigidity.
 * Together with Type I, generates ALL minimally rigid graphs in 2D. */
int  henneberg_type_II(Framework *fw, int edge_to_remove,
                       double px, double py);

/* Laman's theorem verification (2D): |E|=2|V|-3 and all subgraphs
 * satisfy |E'| <= 2|V'|-3. This is necessary and sufficient for
 * generic minimal rigidity in R^2. */
int  laman_condition_check(const FormationGraph *g);

/* Subgraph counting for Laman check: enumerate all non-empty subsets. */
int  laman_subgraph_check(const FormationGraph *g);

/* L8: Global rigidity characterization */

/* Check stress matrix positive semidefiniteness via Cholesky attempt. */
int  stress_matrix_is_PSD(const StressMatrix *sm);

/* Compute stress from framework equilibrium: solve omega^T R = 0.
 * For overdetermined systems, find least-squares stress. */
int  stress_compute_equilibrium(const Framework *fw, StressMatrix *sm);

/* Test if framework is redundantly rigid: still rigid after removing
 * any single edge. Important for fault tolerance. */
int  framework_is_redundantly_rigid(const Framework *fw);

/* Maximum number of independent edges in d-dimensions:
 * m_max = d*n - d(d+1)/2. For 2D: 2n-3. For 3D: 3n-6. */
int  rigidity_max_independent_edges(int n, int dim);

/* Compute infinitesimal flexes (null space of rigidity matrix).
 * These are motions that preserve all edge lengths to first order. */
int  rigidity_compute_flexes(const RigidityMatrix *rm,
                              double flexes[][FORM_MAX_AGENTS * FORM_DIM_3D]);

/* Bearing rigidity: check if framework is bearing rigid.
 * Equivalent to: rank(B_r) = d*n - d - 1 (in d dimensions). */
int  bearing_rigidity_full_check(const Framework *fw, double tol);

/* Compute bearing Laplacian for bearing-based control.
 * Bearing Laplacian L_B = B_r^T B_r where B_r is bearing rigidity matrix.
 * Spectrum determines convergence of bearing-only formation control. */
void bearing_laplacian(const Framework *fw,
                        double L_B[][FORM_MAX_AGENTS]);

/* Infinitesimal rigidity in 3D: rank(R) = 3n - 6.
 * 3D is fundamentally harder than 2D — no combinatorial
 * characterization of generic rigidity is known.
 * The "double banana" is the classic counterexample. */
int  rigidity_3d_test(const Framework *fw);

/* Consequence of Laman: construct minimally rigid graph by
 * Henneberg sequence from a triangle (base case K_3). */
int  rigidity_henneberg_sequence(int n, FormationGraph *g);

#endif /* RIGIDITY_H */
