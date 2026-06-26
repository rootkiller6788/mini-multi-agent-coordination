# Course Tree — Mini-Consensus Protocol

## Prerequisites
- Graph Theory (adjacency matrix, Laplacian, spectral properties)
- Linear Algebra (eigenvalues, eigenvectors, PSD matrices)
- Dynamical Systems (stability, Lyapunov functions)
- Probability Theory (randomized algorithms, gossip)

## Dependency Graph

```
Graph Theory ─────────────────────────────────────────┐
    │                                                   │
    ├── Laplacian Spectrum (λ₂, Fiedler) ─────────────┤
    │                                                   │
    ├── Connectivity & Spanning Trees ─────────────────┤
    │                                                   │
Linear Algebra ────────────────────────────────────────┤
    │                                                   │
    ├── Eigenvalue Computation (Jacobi/QR) ────────────┤
    │                                                   │
    ├── Perron-Frobenius Theory ───────────────────────┤
    │                                                   │
    ├── Rayleigh Quotient ─────────────────────────────┤
    │                                                   │
Dynamical Systems ─────────────────────────────────────┤
    │                                                   │
    ├── Lyapunov Stability ────────────────────────────┤
    │                                                   │
    ├── LaSalle's Invariance Principle ────────────────┤
    │                                                   │
    └── Convergence Rate Analysis ─────────────────────┤
                                                        │
                    ┌───────────────────────────────────┘
                    │
            CONSENSUS PROTOCOLS
                    │
    ┌───────────────┼───────────────────────┐
    │               │                       │
Continuous    Discrete              Asynchronous
ẋ = -Lx     x[k+1] = Px[k]        Gossip/Max-Min
    │               │                       │
    ├── Average     ├── Average             ├── Pairwise
    ├── Weighted    ├── Weighted            ├── Broadcast
    ├── PI/PID      ├── Ratio               ├── Push-Sum
    ├── Formation   ├── Metropolis          └── Quantized
    └── Flocking    └── Push-Sum
```

## What This Module Enables

- Distributed optimization (ADMM, dual decomposition)
- Formation control (UAV swarms, satellite constellations)
- Distributed estimation (Kalman consensus, sensor fusion)
- Resilient coordination (Byzantine fault tolerance)
- Privacy-preserving computation