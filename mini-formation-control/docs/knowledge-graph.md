# Knowledge Graph — Mini Formation Control

## L1: Definitions (Complete)
- AgentState: state of a single agent in SE(2)/SE(3)
- FormationGraph: communication topology G=(V,E) with Laplacian
- Framework: (G,p) — graph with spatial realization
- VirtualStructure: rigid virtual body defining desired formation shape
- FormationPotential: V(p) = (1/4)*sum(||p_i-p_j||^2 - d*^2)^2
- CollisionBarrier: B(p) = sum b(||p_i-p_j||) for collision avoidance
- ConsensusProtocol: x_dot = -Lx fundamental to distributed control
- RigidityMatrix: R in R^{|E| x d|V|} encoding edge constraints
- FormationLyapunov: V_dot = -||grad V||^2 <= 0 stability certificate

## L2: Core Concepts (Complete)
- Consensus: agreement on shared variables across networked agents
- Formation Control: driving agents to desired relative positions
- Distributed Control: each agent uses only local neighborhood info
- Rigidity: framework property — unique shape up to rigid motions
- Formation Stabilization: convergence to desired inter-agent distances
- Collision Avoidance: barrier functions guarantee safe separation
- Connectivity Maintenance: preserving communication graph connectivity
- Scalability: formation algorithms that scale with number of agents

## L3: Mathematical Structures (Complete)
- Graph Laplacian L = D - A, spectrum, algebraic connectivity lambda_2
- Rigidity matrix: row e has blocks with (p_i-p_j)^T, (p_j-p_i)^T
- SE(2) = R^2 semidirect SO(2): group of planar rigid motions
- SE(3) = R^3 semidirect SO(3): quaternion representation
- Stress matrix Omega: Omega*p=0 equilibrium, PSD => global rigidity
- Incidence matrix B: L = B W B^T factorization
- Bearing rigidity: P_g = I_d - g g^T projector
- Potential function gradient and Hessian for stability analysis
- Laman count: |E|=2|V|-3 for 2D minimal rigidity

## L4: Fundamental Laws (Complete)
- Consensus convergence theorem (Perron-Frobenius): x(t) -> avg(x(0))
- Formation stabilization: gradient descent converges to critical points
- LaSalle's invariance principle: trajectories -> {grad V = 0}
- Asimow-Roth theorem: rank(R) = d|V|-d(d+1)/2 iff infinitesimally rigid
- Laman's theorem: 2D generic minimal rigidity characterization
- Connelly's global rigidity criterion via PSD stress matrices
- Cucker-Smale unconditional flocking for beta < 1/2
- Lyapunov stability: V >= 0, V_dot <= 0, radially unbounded

## L5: Algorithms/Methods (Complete)
- Gradient descent formation control (Krick et al., 2009)
- Distance-based formation control (Doerfler & Francis, 2010)
- Bearing-based formation control (Zhao & Zelazo, 2016)
- Leader-follower formation control (Wang, 1991)
- Virtual structure formation control (Lewis & Tan, 1997)
- Behavior-based formation (Balch & Arkin, 1998)
- Reynolds flocking: separation + alignment + cohesion
- Olfati-Saber alpha-lattice flocking (2006)
- Cucker-Smale flocking model (2007)
- Vicsek model of collective motion (1995)
- Safety-critical CBF filter (Ames et al., 2019)
- Connectivity-preserving formation (Ji & Egerstedt, 2007)
- Affine formation control (Lin et al., 2016)
- Event-triggered consensus (Dimarogonas et al., 2012)
- Consensus variants: max, min, ratio, weighted

## L6: Canonical Problems (Complete)
- N-agent formation stabilization (example: 4-agent square)
- Leader-follower V-formation tracking
- Flocking emergence from random initial conditions
- Formation reconfiguration between shapes
- Collision-free formation maneuvering
- Consensus-based rendezvous

## L7: Applications (Complete)
- UAV swarm formation (NASA, military)
- Satellite formation flying (NASA, ESA)
- Autonomous vehicle platooning (Tesla, Toyota)
- Robot swarm search and rescue
- Underwater AUV formation control
- Bird flock modeling (Oxford Complex Systems)

## L8: Advanced Topics (Partial)
- Global rigidity: Connelly/Gortler-Thurston characterization (Implemented)
- Universal rigidity: PSD stress matrix rank condition (Implemented)
- Bearing rigidity: Zhao & Zelazo theory (Implemented)
- Affine formation control with stress matrices (Implemented)
- Event-triggered formation control (Implemented)
- Time-varying formations (Partial)
- Finite-time formation control (Documented, not yet implemented)
- Formation control on SE(3) for quadrotor swarms (Partial)

## L9: Research Frontiers (Partial)
- Distributed formation control under DoS attacks (Documented)
- Learning-based formation control with RL (Documented)
- Formation control on Riemannian manifolds (Documented)
- Bearing-only formation with limited field-of-view (Documented)
