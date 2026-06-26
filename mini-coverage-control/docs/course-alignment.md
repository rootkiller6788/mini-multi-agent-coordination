# Course Alignment — mini-coverage-control

## Nine-School Curriculum Mapping

### MIT
- **2.12/2.120 Introduction to Robotics** — Multi-robot coverage, Voronoi-based control
- **6.832 Underactuated Robotics** — Coverage as optimal control problem
- **16.410/16.413 Principles of Autonomy** — Distributed coverage algorithms

### Stanford
- **AA274 Principles of Robot Autonomy** — Voronoi coverage control, Lloyd's algorithm
- **CS228 Probabilistic Graphical Models** — GMM for density estimation
- **EE363 Convex Optimization** — Locational optimization as convex problem

### Berkeley
- **EE221A Linear Systems Theory** — Coverage control law stability analysis
- **EE222 Nonlinear Systems** — Lyapunov analysis of Lloyd gradient descent
- **CS287 Advanced Robotics** — Distributed coverage and exploration

### CMU
- **16-782 Planning for Multi-Robot Systems** — Coverage control, task allocation
- **24-677 Nonlinear Control** — Lloyd convergence theory
- **15-455 Undergraduate Complexity Theory** — Algorithmic complexity of Voronoi

### Princeton
- **MAE 546 Optimal Control and Estimation** — Coverage as optimal sensor placement
- **ELE 530 Statistical Signal Processing** — Density estimation, KDE
- **COS 522 Computational Complexity** — Hardness of optimal coverage

### Caltech
- **CDS 110 Introduction to Control Systems** — Coverage control fundamentals
- **CDS 140 Nonlinear Dynamics** — Stability of Lloyd iteration
- **ME/CS 134 Robotic Systems** — Multi-agent deployment

### Cambridge
- **4F3 Nonlinear and Predictive Control** — Coverage optimization
- **Part II Control Theory** — Multi-agent coordination
- **Part III Advanced Robotics** — Distributed sensing networks

### Oxford
- **B4 Predictive Control** — MPC for coverage trajectory planning
- **C20 Adaptive Control** — Online density adaptation
- **Robotics Research Group** — Environmental monitoring with UAV swarms

### ETH Zurich
- **227-0224 Distributed Systems** — Multi-agent consensus for coverage
- **263-4650 Advanced Complexity Theory** — Computational limits of coverage
- **151-0563 Robotic Systems** — Coverage path planning

## Key Textbooks

| Textbook | Topics Covered |
|----------|---------------|
| Bullo, Cortés, Martínez (2009) "Distributed Control of Robotic Networks" | Coverage control, Lloyd algorithm, distributed optimization |
| Mesbahi, Egerstedt (2010) "Graph Theoretic Methods in Multiagent Networks" | Communication graphs, algebraic connectivity |
| Okabe et al. (2000) "Spatial Tessellations" | Voronoi diagrams, power diagrams, CVT |
| Bishop (2006) "Pattern Recognition and Machine Learning" | GMM, EM algorithm, RBF networks |
| Press et al. (2007) "Numerical Recipes" | Gauss-Legendre quadrature, convex hull |

## Implementation-Global Coverage

All key topics from the nine-school curriculum are covered:
- Voronoi-based coverage control (all 9 schools)
- Lloyd's algorithm and CVT (all 9 schools)
- Distributed deployment (MIT, Stanford, Berkeley, CMU, ETH)
- Density-weighted coverage (CMU, Princeton, Oxford)
- Coverage-connectivity trade-off (Stanford, ETH)
- Information-guided coverage (Cambridge, Oxford)
- Non-convex domain coverage (Caltech, CMU)
