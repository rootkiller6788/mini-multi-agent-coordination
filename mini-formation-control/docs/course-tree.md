# Course Tree — Mini Formation Control

## Prerequisites
```
Linear Algebra
  └── Graph Theory (adjacency, Laplacian, spectrum)
       └── Consensus Theory (x_dot = -Lx)
            ├── Formation Control (gradient descent on potential)
            │   ├── Distance-based (range sensors)
            │   ├── Bearing-based (camera/vision)
            │   └── Affine formation
            ├── Rigidity Theory
            │   ├── Laman (2D combinatorial)
            │   ├── Asimow-Roth (infinitesimal)
            │   ├── Connelly (global via stress)
            │   └── Bearing rigidity (Zhao-Zelazo)
            └── Flocking
                ├── Reynolds (behavioral)
                ├── Olfati-Saber (alpha-lattice)
                ├── Cucker-Smale (rigorous convergence)
                └── Vicsek (phase transitions)

Differential Geometry
  └── SE(2) / SE(3) Lie groups
       └── Formation control on SE(d)^n

Nonlinear Control
  └── Lyapunov Stability Theory
       ├── LaSalle's Invariance Principle
       └── Control Barrier Functions

Optimization
  └── QP-based safety filters
       └── Safety-critical formation control
```

## Downstream Dependencies
This module is foundational for:
- mini-swarm-intelligence (particle swarm, ant colony)
- mini-distributed-optimization (consensus-based)
- mini-uav-path-planning (formation flight paths)
- mini-collaborative-perception (sensor fusion)
