# Needs libprimesieve (macOS: brew install primesieve; Debian/Ubuntu: apt install libprimesieve-dev).
BREW     ?= $(shell brew --prefix 2>/dev/null)
CXX      ?= c++
ARCH     := $(shell uname -m)
NATIVE   := $(if $(filter arm64 aarch64,$(ARCH)),-mcpu=native,-march=native)
CXXFLAGS ?= -O3 $(NATIVE) -std=c++17 -Wall -Wextra
INC      := $(if $(BREW),-I$(BREW)/include,)
LIB      := $(if $(BREW),-L$(BREW)/lib,) -lprimesieve -lpthread

gilbreath: gilbreath.cpp kernels.h
	$(CXX) $(CXXFLAGS) $(INC) gilbreath.cpp $(LIB) -o gilbreath

kernel_test: kernel_test.cpp kernels.h
	$(CXX) $(CXXFLAGS) kernel_test.cpp -o kernel_test

# Statistics of single rows of the triangle (README, "What cannot be skipped").
rowstat: rowstat.cpp
	$(CXX) $(CXXFLAGS) $(INC) rowstat.cpp $(LIB) -o rowstat

# Kernels vs. scalar definitions, then 300 random units vs. the brute-force reference.
test: gilbreath kernel_test
	./kernel_test
	./gilbreath selftest --iters 300

clean:
	rm -f gilbreath kernel_test rowstat

.PHONY: test clean
