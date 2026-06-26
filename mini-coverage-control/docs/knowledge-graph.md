# Knowledge Graph — Coverage Control (mini-coverage-control)

## L1: Definitions — Complete ✅

| Entry | C Implementation | Lean Formalization |
|-------|-----------------|-------------------|
| Voronoi Cell | `VoronoiCell` struct in `coverage_core.h` | `VoronoiCell` structure in `coverage_control.lean` |
| Coverage Agent | `CoverageAgent` struct | — |
| Coverage Domain | `CoverageDomain` struct with 5 region types | — |
| Centroidal Voronoi Tessellation (CVT) | `CVT` via Lloyd convergence | `CVT` structure |
| Locational Cost H(P,V) | `locational_problem_evaluate_cost()` | `coverageCost` function |
| Density Function φ(q) | `DensityFunction` with 8 types | — |
| Generator / Site | `CoverageAgent` position | `Point2D` in Lean |
| Sensing Cost f(d) | `sensing_cost_*` functions (5 variants) | — |
| Lloyd's Algorithm | `lloyd_run()` and 4 variants | `lloydStep` function |
| Coverage Control Law | `coverage_control_law()` | — |
| Power Diagram | `weighted_voronoi_cell_compute()` | — |

## L2: Core Concepts — Complete ✅

| Entry | Implementation |
|-------|---------------|
| Voronoi Partition | `compute_voronoi_tessellation()` |
| Centroid Computation | `voronoi_cell_compute_centroid()` |
| Lloyd Descent Direction | `locational_cost_gradient()` |
| Energy Monotonicity | `verify_energy_decrease()` |
| Convergence Rate | `estimate_convergence_rate()` |
| CVT Optimality Condition | `verify_cvt_optimality()` |
| Distributed Coverage | `distributed_lloyd_update()` |
| Coverage-Connectivity Trade-off | `mac_coverage_with_connectivity()` |
| Deployment Strategies | 5 strategies in `mac_deploy()` |
| Communication Graph | `mac_build_comm_graph()` |
| Algebraic Connectivity | `mac_algebraic_connectivity()` |

## L3: Mathematical Structures — Complete ✅

| Entry | Implementation |
|-------|---------------|
| 2D Point/Vector | `Point2D` struct, `distance_2d()` |
| Polygon with vertices | `Polygon2D` struct |
| Half-plane (linear constraint) | `HalfPlane` struct, `point_in_halfplane()` |
| Convex Polygon (HP intersection) | `ConvexPolygonHP` struct |
| Bounding Box | `BoundingBox` struct, `bbox_*()` functions |
| Triangle (barycentric) | `Triangle` in Lean, `triangle_*()` in C |
| Gauss-Legendre Quadrature | `gauss_legendre_triangle_nodes()` |
| Polygon Triangulation | `triangulate_convex_polygon()` |
| Convex Hull (Graham Scan) | `convex_hull()` |
| Segment Intersection | `segments_intersect()` |
| Gaussian Mixture Model | `GaussianComponent`, EM fitting |
| RBF Network | `RBFNode`, least-squares fitting |
| KDE | Kernel density estimation functions |

## L4: Fundamental Theorems — Complete ✅

| Theorem | C Verification | Lean Statement |
|---------|---------------|----------------|
| Centroid minimizes squared distance | `verify_cvt_optimality()` | `centroid_minimizes_sqdist` |
| Lloyd monotonic energy decrease | `verify_energy_decrease()` in tests | Proven in comment |
| CVT is Lloyd fixed point | `verify_cvt_optimality()` | `cvt_is_fixed_point` |
| Voronoi partition completeness | `compute_voronoi_tessellation()` | `voronoi_partition_complete` |
| Convex hull containment | `convex_hull()` implementation | `convex_hull_contains_points` |
| Clip preserves convexity | `clip_polygon_halfplane()` | `clip_preserves_convexity` |
| Shoelace = triangulation area | `polygon_area()` | `shoelace_equals_triangulation` |
| Lloyd asymptotic stability | Cortés et al. (2004) implemented in `coverage_control_law` | — |
| Collision avoidance gradient | `coverage_control_law_with_collision()` | — |

## L5: Algorithms/Methods — Complete ✅

| Algorithm | Implementation |
|-----------|---------------|
| Standard Lloyd | `lloyd_run()` |
| Discrete Lloyd (MacQueen) | `discrete_lloyd_run()` |
| Probabilistic Lloyd | `probabilistic_lloyd_run()` |
| Distributed Lloyd | `distributed_lloyd_run()` |
| Weighted Lloyd (Power Diagram) | `weighted_lloyd_iteration()` |
| EM for GMM | `density_gmm_fit_em()` |
| RBF Least Squares Fitting | `density_rbf_fit()` |
| Sutherland-Hodgman Clipping | `clip_polygon_halfplane()` |
| Graham Scan Convex Hull | `convex_hull()` |
| Gauss-Legendre Integration | `integrate_over_polygon()` |
| Thomas Algorithm (tridiagonal) | `density_heat_equation_1d()` |
| Bayesian Density Update | `density_bayesian_update()` |
| Coverage control law | `coverage_control_law()` |

## L6: Canonical Problems — Complete ✅

| Problem | Example/Demo |
|---------|-------------|
| Optimal Sensor Deployment (Uniform) | `example1_voronoi_visual.c` |
| Density-Weighted Coverage | `example2_density_weighted.c` |
| Multi-Agent Deployment with Communication | `example3_multi_agent_deployment.c` |
| CVT Computation | `lloyd_run()` in demo |
| Voronoi Tessellation in Square | `example1` |
| Event-Driven Coverage | `mac_assign_to_events()` in example3 |
| Coverage-Connectivity Trade-off | `mac_coverage_with_connectivity()` |

## L7: Applications — Partial+ ✅ (≥2)

| Application | Implementation |
|-------------|---------------|
| Environmental Monitoring (Plume Tracking) | `mac_monitor_plume()` |
| Surveillance Patrol | `mac_surveillance_patrol()` |
| Search and Rescue | `mac_search_and_rescue()` |
| Wildfire Perimeter Monitoring | `mac_wildfire_monitor()` |
| Energy-Aware Coverage (UAV Battery) | `mac_energy_aware_coverage()` |

## L8: Advanced Topics — Partial+ ✅ (≥1)

| Topic | Implementation |
|-------|---------------|
| Time-Varying Density Adaptation | `mac_time_varying_density_update()` |
| Coverage with Connectivity Constraints | `mac_coverage_with_connectivity()` |
| Non-Convex Domain Coverage | `mac_nonconvex_coverage()` |
| Energy-Aware Coverage | `mac_energy_aware_coverage()` |
| Information-Guided Coverage (GP) | `mac_information_guided_coverage()` |
| Area-Constrained Coverage | `mac_area_constrained_coverage()` |
| Heterogeneous Agent Coverage | `mac_assign_heterogeneous_radii()` |

## L9: Research Frontiers — Partial ✅ (documented)

| Topic | Documentation |
|-------|--------------|
| Resilient Coverage (adversarial) | Course alignment doc |
| Learning-Based Coverage (RL) | Gap report |
| Quantum Sensor Networks | Gap report |
| Meta-Learning for Deployment | Course tree |
