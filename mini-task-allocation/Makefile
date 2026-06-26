CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm
LIB = build/libtask_allocation.a
SRCS = $(wildcard src/*.c)
OBJS = $(patsubst src/%.c,build/%.o,$(SRCS))
TEST_SRC = tests/test_task_allocation.c
TEST_BIN = build/test_task_allocation
EXAMPLE_SRCS = $(wildcard examples/*.c)
EXAMPLE_BINS = $(patsubst examples/%.c,build/%,$(EXAMPLE_SRCS))

.PHONY: all builddir clean test examples demo

all: builddir $(LIB)

builddir:
	@mkdir -p build

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

build/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: all
	$(CC) $(CFLAGS) -o $(TEST_BIN) $(TEST_SRC) -Lbuild -ltask_allocation $(LDFLAGS)
	./$(TEST_BIN)

examples: all $(EXAMPLE_BINS)
	@echo "All examples built."

build/%: examples/%.c $(LIB)
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -ltask_allocation $(LDFLAGS)

demo: examples
	@echo "=== Running demo_uav_swarm ==="
	./build/demo_uav_swarm
	@echo ""
	@echo "=== Running demo_warehouse_robots ==="
	./build/demo_warehouse_robots
	@echo ""
	@echo "=== Running demo_disaster_response ==="
	./build/demo_disaster_response

clean:
	rm -rf build
