CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm
LIB = build/libcoverage_control.a
SRCS = $(wildcard src/*.c)
OBJS = $(patsubst src/%.c,build/%.o,$(SRCS))
TEST_SRC = tests/test_coverage.c
TEST_BIN = build/test_coverage
EXAMPLE_SRCS = $(wildcard examples/*.c)
EXAMPLE_BINS = $(patsubst examples/%.c,build/%,$(EXAMPLE_SRCS))
DEMO_SRC = demos/demo_overview.c
DEMO_BIN = build/demo_overview
BENCH_SRC = benches/bench_core.c
BENCH_BIN = build/bench_core

.PHONY: all builddir clean test examples demo bench

all: builddir $(LIB)

builddir:
	@mkdir -p build

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

build/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: all
	$(CC) $(CFLAGS) -o $(TEST_BIN) $(TEST_SRC) -Lbuild -lcoverage_control $(LDFLAGS)
	./$(TEST_BIN)

examples: all $(EXAMPLE_BINS)
	@echo "All examples built."

build/example1_voronoi_visual: examples/example1_voronoi_visual.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -lcoverage_control $(LDFLAGS)

build/example2_density_weighted: examples/example2_density_weighted.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -lcoverage_control $(LDFLAGS)

build/example3_multi_agent_deployment: examples/example3_multi_agent_deployment.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -lcoverage_control $(LDFLAGS)

demo: all
	$(CC) $(CFLAGS) -o $(DEMO_BIN) $(DEMO_SRC) -Lbuild -lcoverage_control $(LDFLAGS)
	./$(DEMO_BIN)

bench: all
	$(CC) $(CFLAGS) -o $(BENCH_BIN) $(BENCH_SRC) -Lbuild -lcoverage_control $(LDFLAGS)
	./$(BENCH_BIN)

clean:
	rm -rf build
