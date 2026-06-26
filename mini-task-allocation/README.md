# mini-task-allocation

Multi-agent task allocation -- the core coordination problem of assigning tasks to agents to maximize system utility under constraints.

## Module Status: COMPLETE ✅

- **L1 Definitions**: Complete (8+ struct typedefs, Lean type definitions)
- **L2 Core Concepts**: Complete (task lifecycle, capability matching, coalition formation)
- **L3 Math Structures**: Complete (assignment matrix, Hungarian state, auction state, CBBA state)
- **L4 Fundamental Laws**: Complete (Hungarian optimality, Gale-Shapley stability, CBBA convergence bound)
- **L5 Algorithms/Methods**: Complete (Hungarian, Gale-Shapley, Bertsekas Auction, CBBA, Genetic Algorithm, Simulated Annealing, Frank-Wolfe LP)
- **L6 Canonical Problems**: Complete (3 end-to-end examples: UAV swarm, warehouse robots, disaster response)
- **L7 Applications**: Complete (UAV swarm/Boeing, warehouse coordination, Fukushima-style disaster response)
- **L8 Advanced Topics**: Complete (Pareto front/NSGA-II, LP relaxation, VCG mechanism, coalition stability)
- **L9 Research Frontiers**: Partial (documented: learning-based allocation, game-theoretic stability, quantum optimization)

**Score: 17/18**

## Core Definitions

| Type | Description |
|------|-------------|
| TATask | Task with id, type, priority, location, requirements, dependencies |
| TAAgent | Agent with id, position, speed, energy, capabilities, task queue |
| TAAllocation | Assignment record mapping task->agent with utility and cost |
| TACoalition | Set of agents cooperating on a multi-agent task |
| TAAssignmentMatrix | Cost/utility matrix for assignment problems |
| TACapabilitySet | Vector of named capability levels |
| TASystemConfig | System-wide allocation parameters |

## Core Theorems

| Theorem | Statement | Implementation |
|---------|-----------|---------------|
| Hungarian Algorithm Optimality | Min-cost assignment in O(n^3) (Kuhn 1955) | ta_hungarian_solve() |
| Gale-Shapley Stability | Deferred acceptance yields stable matching (1962) | ta_stable_match_solve() |
| Bertsekas epsilon-Complementarity | Auction achieves epsilon-optimal assignment (1988) | ta_auction_run() |
| CBBA Convergence | At most N*L_t iterations (Choi et al. 2009) | ta_cbba_run() |
| Metropolis Convergence | SA converges to global optimum with cooling (1953) | ta_sa_run() |

## Core Algorithms

1. **Hungarian Algorithm** -- O(n^3) primal-dual min-cost assignment
2. **Gale-Shapley** -- O(n^2) deferred acceptance stable matching
3. **Bertsekas Auction** -- epsilon-relaxation for assignment
4. **CBBA** -- Consensus-Based Bundle Algorithm (bundle construction + consensus phases)
5. **Genetic Algorithm** -- Tournament selection, uniform crossover, elitism
6. **Simulated Annealing** -- Geometric cooling, Metropolis acceptance
7. **Frank-Wolfe LP** -- Linear programming relaxation for assignment
8. **NSGA-II** -- Non-dominated sorting for multi-objective Pareto front
9. **VCG Mechanism** -- Truthful payment computation
10. **EDF Scheduling** -- Earliest deadline first for time-critical tasks

## Canonical Problems

| Problem | Example | Description |
|---------|---------|-------------|
| UAV Swarm Search-and-Rescue | demo_uav_swarm.c | 5 UAVs, 8 tasks, greedy vs optimal vs CBBA |
| Warehouse Robot Coordination | demo_warehouse_robots.c | 10 robots, 20 tasks, auction + GA + workload balance |
| Disaster Response | demo_disaster_response.c | 6 heterogeneous robots, 10 time-critical tasks, constraints |

## Nine-School Curriculum Mapping

| School | Course | Relevant Topics |
|--------|--------|-----------------|
| MIT | 6.832 Underactuated Robotics, 16.410 Autonomy | Multi-robot coordination, CBBA |
| Stanford | AA274 Multi-agent, CS364A Game Theory | Consensus allocation, VCG auctions |
| Berkeley | EE291E Hybrid Systems | Temporal constraint handling |
| CMU | 16-782 Multi-Robot Planning | CBBA, market-based coordination |
| Princeton | MAE 546 Optimal Control | Optimal assignment, scheduling |
| Caltech | CDS 244 Networked Control | Consensus-based distributed decision |
| Cambridge | 4F3 Nonlinear Control | Swarm robotics task allocation |
| Oxford | C20 Adaptive Control | Adaptive task assignment |
| ETH | 227-0216 System Identification | Multi-agent system modeling |

## Building

```
make          # Build static library
make test     # Build and run 24 tests
make examples # Build example programs
make demo     # Run all demos
make clean    # Remove build artifacts
```

## File Structure

```
mini-task-allocation/
  Makefile
  README.md
  include/          (6 headers)
    ta_core.h           Core types and utilities
    ta_assignment.h     Assignment problem structures
    ta_auction.h        Auction mechanisms
    ta_consensus.h      CBBA consensus structures
    ta_optimization.h   Metaheuristic optimization
    ta_utility.h        Spatial, workload, performance metrics
  src/              (6 C + 1 Lean)
    ta_core.c           Core implementation
    ta_assignment.c     Hungarian, Gale-Shapley, greedy
    ta_auction.c        Bertsekas auction, VCG
    ta_consensus.c      CBBA implementation
    ta_optimization.c   GA, SA, LP, Pareto
    ta_utility.c        Spatial stats, workload, scheduling
    task_allocation.lean Formal definitions and theorems
  tests/            test_task_allocation.c (24 tests)
  examples/         (3 end-to-end demos)
  docs/             (5 knowledge documents)
```
