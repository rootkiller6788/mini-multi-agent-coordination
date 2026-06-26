# Knowledge Graph — mini-collective-intelligence

## L1: Definitions (Complete)

| # | Concept | C Implementation | File |
|---|---------|-----------------|------|
| 1 | Agent | `CIAgent` struct | include/collective_intelligence.h |
| 2 | Swarm | `CISwarm` struct | include/collective_intelligence.h |
| 3 | Environment | `CIEnvironment` struct | include/collective_intelligence.h |
| 4 | Collective Intelligence | Module concept | include/collective_intelligence.h |
| 5 | Swarm Intelligence | Swarm optimization algorithms | include/swarm_optimization.h |
| 6 | Stigmergy | `CIStigmergy` struct | include/collective_intelligence.h |
| 7 | Emergence | `CIEmergenceMetrics` struct | include/collective_intelligence.h |
| 8 | Self-Organization | Cellular automaton, sandpile | include/emergence.h |
| 9 | Multi-Agent System | swarm + communication graph | include/collective_intelligence.h |
| 10 | Wisdom of Crowds | `CIWisdomOfCrowds` struct | include/collective_intelligence.h |
| 11 | Information Cascade | `CIInformationCascade` struct | include/collective_intelligence.h |
| 12 | Collective IQ | `CICollectiveIQ` struct (Woolley 2010) | include/collective_intelligence.h |

## L2: Core Concepts (Complete)

| # | Concept | Implementation | File |
|---|---------|---------------|------|
| 1 | Reynolds Flocking (separation/alignment/cohesion) | `boids_flock_step()` | src/emergence.c |
| 2 | Fitness Landscape (Wright 1932) | `CIFitnessLandscape` + evaluate | src/collective_intelligence.c |
| 3 | Communication Topologies (6 types) | `ci_graph_create()` | src/collective_intelligence.c |
| 4 | Graph Properties (connectivity, Laplacian, clustering) | graph analysis functions | src/collective_intelligence.c |
| 5 | Wisdom of Crowds conditions | `ci_wisdom_compute()` | src/collective_intelligence.c |
| 6 | Information Cascade dynamics | `ci_cascade_simulate()` | src/collective_intelligence.c |
| 7 | Stigmergy mechanism | pheromone deposit/evaporate | src/collective_intelligence.c |
| 8 | Emergence quantification | `ci_emergence_compute()` | src/collective_intelligence.c |
| 9 | Swarm diversity metric | `ci_swarm_diversity()` | src/collective_intelligence.c |
| 10 | Collective decision making | consensus protocols | src/consensus.c |
| 11 | Diversity-trumps-ability theorem | wisdom of crowds + metrics | src/collective_metrics.c |

## L3: Mathematical Structures (Complete)

| # | Structure | Implementation | File |
|---|-----------|---------------|------|
| 1 | Agent state space (R^d position + velocity) | `CIAgent` double arrays | include/collective_intelligence.h |
| 2 | Graph Laplacian L = D - A | `ci_graph_laplacian()` | src/collective_intelligence.c |
| 3 | Row-stochastic update matrix W | `consensus_metropolis_weights()` | src/consensus.c |
| 4 | Pheromone matrix tau_ij | `CIStigmergy::pheromone[][]` | include/collective_intelligence.h |
| 5 | PSO velocity/position update equations | `pso_update_velocity()` | src/pso.c |
| 6 | ACO transition probability formula | `aco_transition_probabilities()` | src/ant_colony.c |
| 7 | Firefly attractiveness beta(r)=beta0*exp(-gamma*r^2) | `firefly_move_toward()` | src/firefly_algorithm.c |
| 8 | Kuramoto phase dynamics dtheta_i/dt | `kuramoto_step()` | src/emergence.c |
| 9 | Gray-Scott reaction-diffusion PDE | `rd_step()` | src/emergence.c |
| 10 | Continuous-time consensus dx/dt = -Lx | `ct_consensus_step()` | src/consensus.c |
| 11 | Algebraic connectivity (Fiedler value) | `ci_graph_algebraic_connectivity()` | src/collective_intelligence.c |

## L4: Fundamental Theorems (Complete)

| # | Theorem | Verification | File |
|---|---------|-------------|------|
| 1 | PSO Convergence (Clerc & Kennedy 2002) | constriction factor chi derivation | src/pso.c |
| 2 | Consensus Convergence (Perron-Frobenius) | error convergence test | src/consensus.c, tests/ |
| 3 | ACO Convergence (Gutjahr 2002) | convergence conditions check | src/ant_colony.c |
| 4 | Wisdom of Crowds (Condorcet Jury) | crowd_beats_average test | src/collective_intelligence.c, tests/ |
| 5 | Reynolds Flocking emergence | order parameter computation | src/emergence.c |
| 6 | Kuramoto synchronization threshold | K_c = 2/(pi*g(0)) | src/emergence.c |
| 7 | Turing instability condition | D_v >> D_u pattern formation | src/emergence.c |
| 8 | Metropolis weight optimality | doubly stochastic property | src/consensus.c |
| 9 | Algebraic connectivity bounds convergence | spectral gap computation | src/collective_intelligence.c |
| 10 | Arrow's Impossibility (documented) | collective decision limits | docs/gap-report.md |

## L5: Algorithms (Complete)

| # | Algorithm | Implementation | File |
|---|-----------|---------------|------|
| 1 | Standard PSO 2007 | `pso_optimize()` | src/pso.c |
| 2 | Inertia Weight PSO (Shi-Eberhart 1998) | `pso_update_velocity()` variant | src/pso.c |
| 3 | Constriction PSO (Clerc-Kennedy 2002) | `pso_update_velocity()` variant | src/pso.c |
| 4 | Fully Informed PSO (Mendes 2004) | `pso_iterate()` FIPS mode | src/pso.c |
| 5 | Ant System (Dorigo 1992) | `aco_optimize()` AS variant | src/ant_colony.c |
| 6 | Ant Colony System (Dorigo-Gambardella 1997) | `aco_optimize()` ACS variant | src/ant_colony.c |
| 7 | MAX-MIN Ant System (Stutzle-Hoos 2000) | `aco_optimize()` MMAS variant | src/ant_colony.c |
| 8 | Bees Algorithm (Pham 2006) | `bee_optimize()` | src/bee_algorithm.c |
| 9 | Firefly Algorithm (Yang 2008) | `firefly_optimize()` | src/firefly_algorithm.c |
| 10 | Metropolis Consensus | `consensus_metropolis()` | src/consensus.c |
| 11 | Max/Min Consensus | `consensus_max()` / `consensus_min()` | src/consensus.c |
| 12 | Gossip Consensus (Boyd 2006) | `consensus_gossip()` | src/consensus.c |
| 13 | Push-Sum Consensus (Kempe 2003) | `consensus_push_sum()` | src/consensus.c |
| 14 | Cuckoo Search (Yang-Deb 2009) | `cuckoo_optimize()` | src/firefly_algorithm.c (Levy) |
| 15 | 2-opt Local Search | `aco_two_opt()` | src/ant_colony.c |

## L6: Canonical Problems (Complete)

| # | Problem | Solver | File |
|---|---------|--------|------|
| 1 | Sphere minimization | PSO / Bee / Firefly | examples/example_pso_optimization.c |
| 2 | Rastrigin minimization | PSO | examples/example_pso_optimization.c |
| 3 | Rosenbrock minimization | PSO | examples/example_pso_optimization.c |
| 4 | Ackley minimization | Firefly | examples/example_bee_colony.c |
| 5 | Griewank minimization | Firefly+Levy | examples/example_bee_colony.c |
| 6 | TSP (Traveling Salesman) | ACO | examples/example_aco_tsp.c |
| 7 | Consensus reaching | Metropolis/Gossip | examples/example_consensus_network.c |
| 8 | Distributed sensor fusion | Weighted consensus | examples/example_consensus_network.c |
| 9 | Schwefel minimization | benchmark function | src/benchmarks.c |
| 10 | Michalewicz minimization | benchmark function | src/benchmarks.c |

## L7: Applications (Partial+)

| # | Application | Implementation | File |
|---|-------------|---------------|------|
| 1 | Distributed Sensor Fusion | `sensor_fusion_*()` | src/consensus.c |
| 2 | UAV Swarm Coordination (Boids) | `boids_flock_*()` | src/emergence.c |
| 3 | Traffic Flow Optimization | ACO-based routing | src/ant_colony.c |
| 4 | Smart Grid Consensus | consensus protocols | src/consensus.c |
| 5 | Collective Decision Making | wisdom of crowds + cascade | src/collective_intelligence.c |
| 6 | Swarm Robotics | PSO + Bees + Firefly | examples/ |

## L8: Advanced Topics (Partial+)

| # | Topic | Implementation | File |
|---|-------|---------------|------|
| 1 | Byzantine Fault-Tolerant Consensus | `consensus_byzantine_approximate()` | src/consensus.c |
| 2 | Kuramoto Synchronization (phase transition) | `kuramoto_*()` | src/emergence.c |
| 3 | Gray-Scott Pattern Formation | `rd_*()` | src/emergence.c |
| 4 | Self-Organized Criticality (Sandpile) | `sandpile_*()` | src/emergence.c |
| 5 | Levy Flight Randomization | `ci_levy_step()` | src/firefly_algorithm.c |
| 6 | Time-Varying Topologies | documented | docs/coverage-report.md |
| 7 | Push-Sum for Directed Graphs | `consensus_push_sum()` | src/consensus.c |

## L9: Research Frontiers (Partial)

| # | Topic | Status |
|---|-------|--------|
| 1 | Meta-Learning in Swarms | Documented only |
| 2 | Human-Swarm Interaction | Documented only |
| 3 | Quantum-Inspired Swarm Algorithms | Documented only |
| 4 | Collective Intelligence in LLMs | Documented only |
| 5 | Evolutionary Swarm Robotics | Documented only |

