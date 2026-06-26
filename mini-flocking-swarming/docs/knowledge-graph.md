# Knowledge Graph — mini-flocking-swarming

## L1: Definitions
- Agent state: position, velocity, heading, speed (agent_state_t)
- Swarm configuration: num_agents, time_step, boundary (swarm_config_t)
- Neighborhood: proximity-based sensing, kNN (agent_neighborhood_t)
- Vector operations: vec2d_init, vec2d_add, vec2d_sub, vec2d_norm
- Dynamics types: single integrator, double integrator, unicycle
- Sensing models: metric, topological, visibility, Delaunay
- Interaction graph: vertices=agents, edges=communication links
- Formation specification: offsets, distances, bearings

## L2: Core Concepts
- Emergent flocking from local rules (Reynolds 1987)
- Non-equilibrium phase transition (Vicsek 1995)
- Decentralized control (no leader, local info only)
- Velocity alignment via consensus
- Self-organization and self-assembly
- Communication range limited interactions
- Symmetry breaking in collective motion
- Critical phenomena in active matter

## L3: Mathematical Structures
- Vector space R^2, R^3 operations
- Graph Laplacian L = D - A (algebraic graph theory)
- Pairwise potential functions (Lennard-Jones, Morse, polynomial)
- Rigidity matrix for framework analysis
- Voronoi tessellation for coverage
- Procrustes alignment for formation error
- Eigenvalues of Laplacian (spectral graph theory)
- Laman condition for generic rigidity

## L4: Fundamental Laws
- Reynolds flocking: separation + alignment + cohesion -> emergence
- Vicsek phase transition: order parameter vs noise/density
- Cucker-Smale theorem: beta < 1/2 -> unconditional flocking
- Consensus convergence: dx/dt = -Lx -> average consensus
- Fiedler theorem: lambda_2(L) > 0 iff graph connected
- Laman theorem: rigidity condition in 2D
- Olfati-Saber flocking algorithm: gradient + consensus
- Tanner et al. stability: coercive potential + connected graph -> flocking

## L5: Algorithms/Methods
- Reynolds boids algorithm (three-rule steering)
- Vicsek model update (direction averaging + noise)
- Cucker-Smale flocking (communication weight + velocity alignment)
- Discrete-time consensus (Metropolis weights)
- Continuous-time consensus (Euler integration of dx/dt = -Lx)
- Max/min consensus (diameter-bounded convergence)
- Potential-based flocking (gradient descent on collective potential)
- Lloyd algorithm for coverage control (Voronoi centroid iteration)
- Displacement-based formation control
- Distance-based rigid formation control (gradient descent)
- Virtual structure formation
- k-nearest neighbor graph construction
- Proximity graph construction (disk graph)

## L6: Canonical Problems
- Reynolds flocking simulation (N agents, 3 rules, emergent order)
- Vicsek phase transition (order parameter vs noise)
- Rendezvous problem (consensus on position)
- Formation accuracy evaluation (Procrustes error)
- Coverage optimization (Lloyd descent)

## L7: Applications
- UAV formation flight (virtual structure + V-formation)
- Obstacle avoidance (repulsive potential fields)
- Autonomous vehicle collision avoidance (adaptive repulsion)
- Sensor network deployment (Voronoi coverage)
- Robot swarm coordination (consensus rendezvous)

## L8: Advanced Topics
- Switching topologies (random edge failures)
- Union graph connectivity condition for consensus
- Time-delayed consensus (foundations for delayed networks)
- Navigation functions for goal-directed flocking
- Global rigidity analysis for formations
- Event-triggered communication (framework for efficient swarms)

## L9: Research Frontiers
- Multi-agent reinforcement learning for flocking (documented)
- Adversarial robustness in swarms (documented)
- Bio-inspired swarm intelligence (documented)
- Mean-field game theory for large swarms (documented)
- Safety-critical multi-agent systems (documented)
