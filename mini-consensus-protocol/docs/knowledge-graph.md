# Knowledge Graph — Mini-Consensus Protocol

## L1: Definitions (Complete)
- [x] `consensus_graph` — Communication graph (A, L, D matrices)
- [x] `consensus_agent` — Individual agent state descriptor
- [x] `consensus_protocol` — Protocol configuration (type, step, threshold)
- [x] `consensus_laplacian_eigen` — Spectral decomposition of Laplacian
- [x] `consensus_metrics` — Convergence metrics and diagnostics
- [x] `consensus_system` — Complete multi-agent system descriptor
- [x] `consensus_uav_params` — UAV agent parameters
- [x] `consensus_smartgrid_params` — Smart grid node parameters
- [x] `consensus_vehicular_params` — Vehicle platoon parameters
- [x] `consensus_sensor_params` — Sensor network node parameters

## L2: Core Concepts (Complete)
- [x] Graph Laplacian L = D - A
- [x] Algebraic connectivity λ₂ (Fiedler eigenvalue)
- [x] Graph connectivity and spanning trees
- [x] Degree distribution and max degree
- [x] Average consensus and invariance
- [x] Agreement/disagreement measures
- [x] Continuous-time vs discrete-time consensus

## L3: Mathematical Structures (Complete)
- [x] Jacobi eigenvalue algorithm for symmetric matrices
- [x] Rayleigh quotient xᵀLx = ½Σ a_{ij}(x_i - x_j)²
- [x] Matrix exponential e^{-Lt} via spectral decomposition
- [x] Perron matrix P = I - εL (row-stochastic)
- [x] Metropolis-Hastings weight matrix
- [x] Graph diameter and eccentricity (Floyd-Warshall)
- [x] Krylov subspace approximations
- [x] Laplacian nullspace: L·1 = 0

## L4: Fundamental Laws (Complete)
- [x] Convergence condition: λ₂(L) > 0 iff graph connected
- [x] Continuous consensus: lim_{t→∞} x(t) = x̄1
- [x] Discrete consensus: lim_{k→∞} P^k = (1/N)11ᵀ
- [x] Average invariance: d(x̄)/dt = 0
- [x] Lyapunov function: V(x) = xᵀLx, dV/dt = -2‖Lx‖² ≤ 0
- [x] Convergence rate bound: ‖x(t) - x̄‖ ≤ e^{-λ₂t}‖x(0) - x̄‖
- [x] SLEM: μ = max_{λ≠0} |1-ελ| for discrete case
- [x] ε-convergence time: T_ε = ln(1/ε)/λ₂, K_ε = ln(1/ε)/ln(1/μ)

## L5: Algorithms/Methods (Complete)
- [x] Forward Euler continuous consensus
- [x] RK4 continuous consensus
- [x] Dense discrete consensus (matrix-vector)
- [x] Sparse discrete consensus (edge-iterating)
- [x] Max-consensus (finite-time convergence)
- [x] Min-consensus (finite-time convergence)
- [x] Weighted consensus (W⁻¹L dynamics)
- [x] Ratio consensus for directed graphs
- [x] Push-sum protocol
- [x] Pairwise gossip (randomized, asynchronous)
- [x] Broadcast gossip
- [x] PI consensus (integral action)
- [x] PID consensus (full compensator)
- [x] Dynamic consensus (tracking time-varying average)
- [x] Second-order consensus (position + velocity)
- [x] Finite-time exact consensus (minimal polynomial)
- [x] Quantized consensus (finite-rate communication)
- [x] Resilient MSR consensus (Byzantine faults)
- [x] Privacy-preserving consensus (correlated noise)

## L6: Canonical Problems (Complete)
- [x] Distributed averaging (K on cycle graph, 10 agents)
- [x] Leader-follower consensus (star graph, pinned leader)
- [x] Distributed sensor fusion (random geometric graph, 15 sensors)

## L7: Applications (Complete)
- [x] UAV formation flight — quadrotor swarm coordination
- [x] Smart grid economic dispatch — distributed optimal power flow
- [x] Vehicle platooning (CACC) — connected autonomous vehicles
- [x] Sensor fusion (WSN) — distributed temperature monitoring
- [x] Clock synchronization — IEEE 1588 PTP via max-consensus
- [x] Leader election — distributed ID-based election
- [x] Rendezvous control — centroid convergence
- [x] Flocking control — Reynolds' rules (separation, alignment, cohesion)

## L8: Advanced Topics (Complete)
- [x] Quantized consensus — finite-rate communication constraints
- [x] Resilient consensus (MSR) — Byzantine fault tolerance
- [x] Privacy-preserving consensus — correlated noise cancellation
- [x] Krylov subspace methods — large-scale matrix exponential
- [x] Gossip protocols — randomized asynchronous consensus
- [x] Graph diameter and eccentricity — finite-time bounds

## L9: Research Frontiers (Partial)
- [x] Documented: Byzantine-robust consensus topologies
- [x] Documented: Finite-time exact consensus methods
- [x] Documented: Privacy-preserving distributed computation
- [ ] Not implemented: Quantum consensus protocols
- [ ] Not implemented: Adversarial multi-agent consensus