# Mini Graph-Based Multi-Agent Coordination

Graph-theoretic foundations for distributed multi-agent coordination.

## Module Status: COMPLETE

- **L1-L6**: Complete
- **L7**: Partial (flocking, coverage, target tracking)
- **L8**: Partial (spectral sparsification, network design)
- **L9**: Partial (documented only)

## Knowledge Coverage (L1-L9)

| Level | Name | Status | Key Items |
|-------|------|--------|-----------|
| L1 | Definitions | Complete | AgentGraph, GraphAgent, AgentEdge, ConsensusState, FormationSpec, FlockingParams |
| L2 | Core Concepts | Complete | Connectivity, topology types, spectral properties, rigidity |
| L3 | Math Structures | Complete | Laplacian matrix, adjacency, incidence, normalized Laplacian, rigidity matrix |
| L4 | Fundamental Laws | Complete | Fiedler (lambda2>0 iff connected), Cheeger inequality, Kirchhoff Matrix-Tree, Laman condition |
| L5 | Algorithms | Complete | Average/max/min consensus, finite-time, event-triggered, quantized, push-sum, gossip, distance-gradient formation, bearing-based formation, Lloyd coverage, QR spectral decomposition |
| L6 | Canonical Problems | Complete | Consensus, formation control, rendezvous, flocking, containment, coverage, task allocation |
| L7 | Applications | Partial+ | Cooperative transport, target tracking, Vicsek model, Cucker-Smale model |
| L8 | Advanced Topics | Partial+ | Spectral clustering, Cheeger constant, network sensitivity, optimal weight design |
| L9 | Research Frontiers | Partial | Documented (quantized consensus, event-triggered control) |

## Core Definitions

- **AgentGraph**: Multi-agent system as a weighted (di)graph
- **GraphAgent**: Individual agent with pose, dynamics, communication, sensing
- **AgentEdge**: Communication/interaction link between agents
- **ConsensusState**: Distributed agreement protocol state
- **FormationSpec**: Geometric formation with distance/bearing constraints
- **FlockingParams**: Reynolds rules parameters (separation, alignment, cohesion)

## Core Theorems

1. **Fiedler (1973)**: lambda2(L) > 0 iff G is connected
2. **Olfati-Saber & Murray (2004)**: Discrete consensus converges iff 0 < eps < 2/lambda_max
3. **Cheeger Inequality**: lambda2/2 <= h(G) <= sqrt(2*lambda2*d_max)
4. **Kirchhoff Matrix-Tree**: tau(G) = (1/n) * prod_{i=2..n} lambda_i
5. **Laman (1970)**: A graph is minimally rigid in 2D iff |E| = 2n - 3 and every subgraph satisfies |E| <= 2n - 3

## Core Algorithms

1. **Average Consensus** (Olfati-Saber & Murray 2004): x(k+1) = (I - eps*L) x(k)
2. **Max/Min Consensus**: Converges in diam(G) iterations
3. **Ratio Consensus** (Dominguez-Garcia & Hadjicostis 2011): For directed graphs
4. **Finite-Time Consensus** (Cortes 2006): Non-smooth sign-based
5. **Event-Triggered Consensus** (Dimarogonas et al. 2012): Communication-efficient
6. **Push-Sum** (Kempe et al. 2003): Directed/time-varying graphs
7. **Gossip Protocol** (Boyd et al. 2006): Randomized pairwise averaging
8. **Distance-Gradient Formation**: Gradient flow of formation potential
9. **Bearing-Based Formation** (Zhao & Zelazo 2016): Orientation-only constraints
10. **Lloyd Algorithm** (Cortes et al. 2004): Centroidal Voronoi coverage
11. **Vicsek Model** (1995): Neighbor-alignment with noise
12. **Cucker-Smale Model** (2007): Flocking with distance-dependent coupling
13. **Spectral Clustering** (Ng-Jordan-Weiss 2002): Laplacian eigenvector clustering
14. **Auction-Based Task Allocation**: Distributed bidding for task assignment
15. **QR/Jacobi Spectral Decomposition**: Eigenvalue computation

## Course Mapping (9-School Curriculum)

| School | Course | Topic Alignment |
|--------|--------|----------------|
| MIT | 6.841 Adv Complexity | Spectral graph theory, Laplacian eigenvalues |
| Stanford | CS358 Circuit Complexity | Graph-theoretic lower bounds |
| Berkeley | CS278 Comp Complexity | Cheeger inequality, expander graphs |
| CMU | 15-855 Grad Complexity | Distributed algorithms, consensus |
| Princeton | COS 522 | Network coordination, spectral methods |
| Caltech | CS 151 | Algebraic graph theory, rigidity |
| Cambridge | Part II | Graph connectivity, matrix-tree theorem |
| Oxford | Adv Complexity | Spectral clustering, random graphs |
| ETH | 263-4650 | Distributed control, formation rigidity |

## Building

```bash
make          # Build static library
make test     # Build and run tests
make examples # Build examples
make demo     # Run all demos
make clean    # Clean build artifacts
```