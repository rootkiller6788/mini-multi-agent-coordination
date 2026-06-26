# Mini Multi-Agent Coordination

A collection of **from-scratch, zero-dependency C implementations** of multi-agent coordination theory, covering consensus protocols, distributed optimization, collective intelligence, flocking/swarming, formation control, coverage control, graph-based coordination, and task allocation. Each module maps to MIT (and other top-tier university) courses, bridging theory and practice by translating textbook equations into runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|------------|--------|-------------|
| [mini-collective-intelligence](mini-collective-intelligence/) | Swarm intelligence, ant colony optimization, stigmergy, wisdom of crowds, information cascades, emergence quantification | MIT 6.883, Stanford CS223A, Berkeley CS287 |
| [mini-consensus-protocol](mini-consensus-protocol/) | Continuous/discrete consensus, average/max/min/weighted consensus, graph Laplacian, algebraic connectivity, Perron matrix, convergence analysis | MIT 6.241J, Caltech CMS/EE 144, UCSB ECE 271A |
| [mini-coverage-control](mini-coverage-control/) | Voronoi tessellations, Lloyd's algorithm, centroidal Voronoi, locational optimization, density-based coverage, multi-agent sensing networks | MIT 2.12, UCSD MAE 247, UPenn MEAM 620 |
| [mini-distributed-optimization](mini-distributed-optimization/) | DGD, subgradient methods, ADMM, primal-dual, EXTRA, push-sum, distributed consensus optimization, proximal operators | Stanford EE364B, MIT 6.253, CMU 10-725 |
| [mini-flocking-swarming](mini-flocking-swarming/) | Reynolds boids (separation/alignment/cohesion), Vicsek model (phase transitions), Cucker-Smale (emergent alignment), order parameter analysis | Princeton COS 522, ETH 263-4650, Cambridge Part III |
| [mini-formation-control](mini-formation-control/) | Gradient-based formation, distance-based formation, graph rigidity theory, consensus-based formation, formation stabilization | MIT 6.241J, KTH FEL4000, UCSB ECE 594 |
| [mini-graph-based-multi-agent](mini-graph-based-multi-agent/) | Spectral graph methods, rendezvous, containment, graph-based flocking/coverage/tracking, cooperative transport | Georgia Tech AE 6531, Princeton MAE 345 |
| [mini-task-allocation](mini-task-allocation/) | Market-based allocation, auction algorithms, Hungarian method, consensus-based allocation, coalition formation, MRTA | CMU 15-887, USC CSCI 545, MIT 16.410 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`
- **Theory-to-code mapping** — every module maps directly to classic papers and graduate-level coursework
- **Practical demos** — phase transition diagrams, order parameter tracking, consensus convergence, coverage optimization, task allocation benchmarks

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-collective-intelligence
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-multi-agent-coordination/
├── mini-collective-intelligence/   # Swarm intelligence, stigmergy, wisdom of crowds
├── mini-consensus-protocol/        # Distributed consensus, Laplacian, convergence
├── mini-coverage-control/          # Voronoi partitions, Lloyd algorithm, locational optimization
├── mini-distributed-optimization/  # ADMM, DGD, EXTRA, push-sum, proximal methods
├── mini-flocking-swarming/         # Reynolds, Vicsek, Cucker-Smale, order parameters
├── mini-formation-control/         # Gradient/distance formation, graph rigidity
├── mini-graph-based-multi-agent/   # Rendezvous, containment, spectral coordination
└── mini-task-allocation/           # Auction, Hungarian, consensus-based, coalition formation
```

## License

MIT
