# Knowledge Graph: mini-task-allocation

## L1: Definitions
- Task, Agent, Allocation, Coalition definitions (C struct + Lean type)
- Priority levels (enum)
- Task/Agency states (enum)
- Capability vector and set
- Allocation strategy types
- Position types (2D, 3D)
- System configuration
- Allocation result

## L2: Core Concepts
- Task decomposition and types (single-agent, multi-agent, optional, sequential, parallel)
- Capability matching
- Agent capacity and energy constraints
- Coalition formation and stability
- Allocation lifecycle (pending -> assigned -> in-progress -> completed/failed)
- System configuration with communication ranges

## L3: Mathematical Structures
- Assignment matrix (cost/utility) with rows=agents, cols=tasks
- Hungarian algorithm state (dual variables u, v, matchings)
- Stable matching state (Gale-Shapley)
- Auction state (prices, bids, winners)
- CBBA bundle and consensus data structures
- Genetic algorithm population/chromosome encoding
- Simulated annealing state
- LP relaxation fractional assignment matrix

## L4: Fundamental Laws/Theorems
- Hungarian Algorithm Optimality (Kuhn 1955, Munkres 1957): O(n^3) min-cost perfect matching
- Gale-Shapley Stability Theorem (1962): Deferred acceptance always yields stable matching
- Bertsekas Auction epsilon-Complementary Slackness (1988)
- CBBA Convergence: At most N * L_t iterations (Choi et al. 2009)
- Metropolis-Hastings Convergence (simulated annealing, 1953)
- Frank-Wolfe Convergence (LP relaxation, 1956)

## L5: Algorithms/Methods
- Hungarian Algorithm (primal-dual, O(n^3))
- Gale-Shapley Deferred Acceptance (O(n^2))
- Greedy Assignment (O(n*m))
- Response Threshold Model
- Bertsekas Auction Algorithm (epsilon-relaxation)
- CBBA: Bundle Construction + Consensus phases
- Genetic Algorithm (tournament selection, uniform crossover, elitism)
- Simulated Annealing (geometric cooling)
- Frank-Wolfe LP Relaxation
- NSGA-II Non-Dominated Sorting (Pareto front)
- VCG Payment Computation
- Earliest Deadline First (EDF) Scheduling
- k-Nearest Neighbors (spatial)

## L6: Canonical Problems
- Min-Cost Assignment Problem (Hungarian)
- Stable Marriage Problem (Gale-Shapley)
- UAV Swarm Search-and-Rescue
- Warehouse Robot Coordination (Amazon/Boeing-style)
- Disaster Response (Fukushima-style) with temporal constraints
- Constraint Satisfaction (mutual exclusion, ordering, time windows)

## L7: Applications
- **UAV swarm search-and-rescue**: 5 UAVs, 8 tasks, comparison of greedy/optimal/CBBA
- **Warehouse robot coordination**: 10 robots, 20 tasks, auction+GA+workload balance
- **Disaster response**: 6 heterogeneous robots, 10 time-critical tasks, constraint handling
- Workload balancing metrics (Gini coefficient, Jain fairness)
- Performance metrics (assignment rate, response time, energy efficiency)
- VCG mechanism for truthful task allocation
- EDF scheduling for time-critical missions

## L8: Advanced Topics
- Multi-Objective Optimization (Pareto front, NSGA-II)
- LP Relaxation for Assignment (Frank-Wolfe)
- Combinatorial Auctions (task bundles)
- Vickrey-Clarke-Groves (VCG) mechanism
- Coalition Formation and Core Stability
- Asynchronous CBBA
- Dynamic Task Arrival Handling

## L9: Research Frontiers
- Learning-based task allocation (meta-learning for policy adaptation)
- Game-theoretic stability of coalition structures
- Quantum optimization for assignment problems (QAOA)
- Meta-complexity of allocation problems
- Online task allocation with adversarial arrivals
