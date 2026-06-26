# Course Tree — mini-collective-intelligence

## Prerequisites

```
mini-collective-intelligence
├── basic: C programming, data structures
├── math: linear algebra (matrices, eigenvalues)
│         calculus (gradients, ODEs)
│         probability (random variables, Bayes rule)
│         graph theory (adjacency, Laplacian, connectivity)
├── algorithms: complexity analysis (O-notation)
└── domain: multi-agent systems concepts
```

## Dependency Graph (within nano-everything)

```
mini-collective-intelligence
├── [PREREQ] mini-graph-based-multi-agent (communication graphs)
├── [PREREQ] mini-distributed-optimization (consensus basics)
├── [RELATED] mini-flocking-swarming (boids/flocking)
├── [RELATED] mini-formation-control (formation topologies)
├── [RELATED] mini-consensus-protocol (distributed agreement)
├── [RELATED] mini-task-allocation (optimization for MAS)
└── [RELATED] mini-coverage-control (sensor networks)
```

## Knowledge Dependencies

| This Module Requires | From Module |
|---------------------|-------------|
| Communication graph data structures | mini-graph-based-multi-agent |
| Consensus protocol fundamentals | mini-consensus-protocol |
| Optimization algorithm patterns | mini-distributed-optimization |

| Modules That Depend On This | Needs |
|---------------------------|-------|
| mini-flocking-swarming | PSO, boids, emergence metrics |
| mini-formation-control | Consensus, graph topologies |
| mini-task-allocation | ACO, bee algorithm optimization |
| mini-coverage-control | Sensor fusion, consensus |

