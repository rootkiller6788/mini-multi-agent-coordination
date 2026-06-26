# Makefile for mini-formation-control
# Multi-agent formation control library
#
# Targets:
#   make           - build library and examples
#   make test      - build and run tests
#   make examples  - build example programs
#   make clean     - remove build artifacts
#   make all       - build everything

CC       = gcc
CFLAGS   = -std=c99 -Wall -Wextra -O2 -g
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

SRCDIR   = src
INCDIR   = include
TESTDIR  = tests
EXAMDIR  = examples
BUILDDIR = build

# Source files
SRCS = $(SRCDIR)/formation_types.c \
       $(SRCDIR)/consensus.c \
       $(SRCDIR)/formation_control.c \
       $(SRCDIR)/rigidity.c \
       $(SRCDIR)/flocking.c \
       $(SRCDIR)/formation_se3.c \
       $(SRCDIR)/linear_algebra.c

# Object files
OBJS = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)

# Headers
HDRS = $(INCDIR)/formation_types.h \
       $(INCDIR)/consensus.h \
       $(INCDIR)/formation_control.h \
       $(INCDIR)/rigidity.h \
       $(INCDIR)/flocking.h

# Library
LIB = $(BUILDDIR)/libformation.a

# Test
TEST_SRC = $(TESTDIR)/test_formation.c
TEST_BIN = $(BUILDDIR)/test_formation

# Examples
EXAMPLES = $(BUILDDIR)/example_formation_stabilize \
           $(BUILDDIR)/example_leader_follower \
           $(BUILDDIR)/example_flocking

.PHONY: all clean test examples

all: $(LIB) examples

# Create build directory
$(BUILDDIR):
	mkdir -p $(BUILDDIR)

# Compile source files
$(BUILDDIR)/%.o: $(SRCDIR)/%.c $(HDRS) | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

# Build static library
$(LIB): $(OBJS) | $(BUILDDIR)
	$(AR) $(ARFLAGS) $@ $(OBJS)

# Test binary
$(TEST_BIN): $(TEST_SRC) $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(BUILDDIR) -lformation $(LDFLAGS) -o $@

# Example: formation stabilization
$(BUILDDIR)/example_formation_stabilize: $(EXAMDIR)/example_formation_stabilize.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(BUILDDIR) -lformation $(LDFLAGS) -o $@

# Example: leader-follower
$(BUILDDIR)/example_leader_follower: $(EXAMDIR)/example_leader_follower.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(BUILDDIR) -lformation $(LDFLAGS) -o $@

# Example: flocking
$(BUILDDIR)/example_flocking: $(EXAMDIR)/example_flocking.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(BUILDDIR) -lformation $(LDFLAGS) -o $@

# Build examples
examples: $(EXAMPLES)

# Run tests
test: $(TEST_BIN)
	./$(TEST_BIN)

# Clean build artifacts
clean:
	rm -rf $(BUILDDIR)

# Help
help:
	@echo "mini-formation-control Makefile targets:"
	@echo "  make          - build library and examples"
	@echo "  make test     - build and run test suite"
	@echo "  make examples - build example programs"
	@echo "  make clean    - remove build artifacts"
	@echo "  make all      - build everything"
