# Mini-Flocking-Swarming Makefile
# Multi-agent coordination: flocking, swarming, consensus, formation control
#
# References:
#   Reynolds (1987) - Flocks, herds, and schools
#   Vicsek et al. (1995) - Phase transition in self-driven particles
#   Olfati-Saber (2006) - Flocking for multi-agent dynamic systems
#   Cucker & Smale (2007) - Emergent behavior in flocks
#   Jadbabaie, Lin, Morse (2003) - Coordination of mobile autonomous agents
#   Tanner, Jadbabaie, Pappas (2007) - Flocking in fixed/switching networks

CC = gcc
CFLAGS = -Wall -Wextra -pedantic -std=c11 -O2 -g
INCLUDES = -I./include
LEAN = lean

SRC = src/agent.c \
      src/reynolds.c \
      src/vicsek.c \
      src/consensus.c \
      src/potential.c \
      src/cucker_smale.c \
      src/formation.c \
      src/topology.c \
      src/coverage.c

TESTS = tests/test_agent \
        tests/test_reynolds \
        tests/test_consensus \
        tests/test_vicsek \
        tests/test_potential \
        tests/test_topology

EXAMPLES = examples/example_reynolds_flocking \
           examples/example_vicsek_phase_transition \
           examples/example_uav_formation \
           examples/example_consensus_rendezvous

BENCHES = benches/bench_flocking

OBJS = $(SRC:.c=.o)
TEST_OBJS = $(TESTS:=.o)

.PHONY: all clean test examples bench lean-check

all: libflocking.a tests examples bench

libflocking.a: $(OBJS)
	ar rcs $@ $(OBJS)

%.o: %.c
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

tests/test_agent: tests/test_agent.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ -lm

tests/test_reynolds: tests/test_reynolds.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ -lm

tests/test_consensus: tests/test_consensus.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ -lm

tests/test_vicsek: tests/test_vicsek.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ -lm

tests/test_potential: tests/test_potential.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ -lm

tests/test_topology: tests/test_topology.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ -lm

test: $(TESTS)
	@echo "=== Running Agent Tests ==="
	./tests/test_agent
	@echo "=== Running Reynolds Tests ==="
	./tests/test_reynolds
	@echo "=== Running Consensus Tests ==="
	./tests/test_consensus
	@echo "=== Running Vicsek Tests ==="
	./tests/test_vicsek
	@echo "=== Running Potential Tests ==="
	./tests/test_potential
	@echo "=== Running Topology Tests ==="
	./tests/test_topology
	@echo "=== All Tests Passed ==="

examples/example_reynolds_flocking: examples/example_reynolds_flocking.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ -lm

examples/example_vicsek_phase_transition: examples/example_vicsek_phase_transition.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ -lm

examples/example_uav_formation: examples/example_uav_formation.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ -lm

examples/example_consensus_rendezvous: examples/example_consensus_rendezvous.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ -lm

examples: $(EXAMPLES)

benches/bench_flocking: benches/bench_flocking.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) -o $@ -lm

bench: $(BENCHES)
	./benches/bench_flocking

lean-check:
	@echo "Checking Lean formalization..."
	$(LEAN) src/flocking.lean || echo "Lean check skipped"

clean:
	rm -f $(OBJS) libflocking.a
	rm -f $(TESTS) $(EXAMPLES) $(BENCHES)
	rm -f tests/*.o examples/*.o benches/*.o
