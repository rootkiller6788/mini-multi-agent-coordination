# mini-flocking-swarming

Multi-agent coordination: flocking, swarming, consensus, and formation control.

## Module Status: COMPLETE

- L1-L6: Complete
- L7: Complete (4 applications: UAV formation, obstacle avoidance, collision avoidance, sensor deployment)
- L8: Partial (2/5 advanced topics: switching topologies, global rigidity)
- L9: Partial (documented, not implemented)

## Core Knowledge

### L1: Definitions
- `agent_state_t`, `agent_neighborhood_t`, `swarm_state_t`, `swarm_config_t`
- `vec2d_t`, `vec3d_t` — 2D/3D vector types
- `reynolds_params_t`, `vicsek_params_t`, `cucker_smale_params_t`
- `collective_potential_t`, `formation_spec_t`, `graph_t`
- Dynamics: single integrator, double integrator, unicycle
- Sensing: metric, topological, kNN, Delaunay

### L4: Fundamental Laws (with formulas)
- **Reynolds Rules** (1987): F = w_sep * F_sep + w_align * F_align + w_coh * F_coh
- **Vicsek Phase Transition** (1995): theta_i(t+1) = <theta_j>_R + eta * Delta
- **Cucker-Smale Theorem** (2007): beta < 1/2 => unconditional flocking; beta >= 1/2 => conditional
- **Consensus Convergence** (Olfati-Saber 2004): dx/dt = -Lx => lim x(t) = avg(x(0))
- **Fiedler Theorem** (1973): lambda_2(L) > 0 iff G connected
- **Laman Theorem** (1970): 2D rigid iff |E| = 2|V|-3 and all subgraphs satisfy count condition
- **Tanner Flocking** (2007): cohesive potential + connected graph => flocking equilibrium

### L5: Algorithms
| Algorithm | File | Complexity |
|-----------|------|------------|
| Reynolds Boids | src/reynolds.c | O(N^2)/step |
| Vicsek Model | src/vicsek.c | O(N^2)/step |
| Cucker-Smale Flocking | src/cucker_smale.c | O(N^2)/step |
| Discrete Consensus | src/consensus.c | O(N^2)/iter |
| Continuous Consensus | src/consensus.c | O(N^2)/step |
| Potential-Based Flocking | src/potential.c | O(N^2)/step |
| Formation Control (3 types) | src/formation.c | O(N * deg) |
| Voronoi Coverage (Lloyd) | src/coverage.c | O(N * grid) |
| Proximity Graph | src/topology.c | O(N^2) |
| kNN Graph | src/topology.c | O(N^2 log k) |

### L6: Canonical Problems
1. **Reynolds Flocking** — N agents, 3 rules, emergent order (example_reynolds_flocking.c)
2. **Vicsek Phase Transition** — Order parameter vs noise sweep (example_vicsek_phase_transition.c)
3. **Rendezvous** — Consensus convergence to common point (example_consensus_rendezvous.c)
4. **UAV Formation Flight** — V-formation with virtual structure (example_uav_formation.c)

## Course Mapping (9 Schools)

| School | Course | Key Topics |
|--------|--------|------------|
| MIT | 6.832 Underactuated Robotics | Consensus, flocking, coverage |
| Stanford | AA278 Multi-Vehicle Control | Formation, virtual structure |
| Princeton | COS 522 Complexity | Distributed algorithms |
| Berkeley | CS278 Complexity | Algorithmic coordination |
| Caltech | CS 154 Limits | Distributed computation |
| Cambridge | Part III Complex Systems | Collective behavior, Vicsek |
| Oxford | Advanced Control | Rigidity, spectral methods |
| ETH | 263-4650 Swarm Intelligence | Boids, emergence |
| CMU | 15-855 Grad Complexity | Communication complexity |

## Build & Test

```bash
make          # Build library and all targets
make test     # Run all tests
make examples # Build examples
make bench    # Run benchmarks
make lean-check  # Check Lean formalization
make clean    # Clean build artifacts
```

## File Count
- include/: 6 headers
- src/: 9 C files + 1 Lean file
- tests/: 6 test files
- examples/: 4 examples
- docs/: 5 knowledge documents

## References
- Reynolds (1987) "Flocks, herds, and schools" SIGGRAPH 21:25-34
- Vicsek et al. (1995) "Novel type of phase transition..." PRL 75:1226-1229
- Olfati-Saber & Murray (2004) "Consensus problems in networks..." IEEE TAC 49:1520-1533
- Cucker & Smale (2007) "Emergent behavior in flocks" IEEE TAC 52:852-862
- Tanner, Jadbabaie, Pappas (2007) "Flocking in fixed and switching networks" IEEE TAC 52:863-868
- Cortes, Martinez, Karatas, Bullo (2004) "Coverage control..." IEEE TRA 20:243-255
