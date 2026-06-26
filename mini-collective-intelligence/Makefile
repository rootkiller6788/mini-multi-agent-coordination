CC = gcc
CFLAGS = -Wall -Wextra -O2 -I./include
AR = ar
LIB = build/libci.a

SRC = $(wildcard src/*.c)
OBJ = $(patsubst src/%.c,build/%.o,$(SRC))
EX_SRC = $(wildcard examples/*.c)
EX_BIN = $(patsubst examples/%.c,build/example_%,$(EX_SRC))

.PHONY: all test clean examples

all: $(LIB) tests/run_tests.exe examples

$(LIB): $(OBJ)
	@mkdir -p build
	$(AR) rcs $@ $^

build/%.o: src/%.c
	@mkdir -p build
	$(CC) $(CFLAGS) -c $< -o $@

tests/run_tests.exe: tests/test_collective_intelligence.c $(LIB)
	$(CC) $(CFLAGS) -o tests/run_tests $< -Lbuild -lci -lm

test: tests/run_tests.exe
	./tests/run_tests.exe

examples: $(EX_BIN)

build/example_%: examples/%.c $(LIB)
	@mkdir -p build
	$(CC) $(CFLAGS) -o $@ $< -Lbuild -lci -lm

clean:
	rm -rf build/ tests/run_tests tests/run_tests.exe

distclean: clean
