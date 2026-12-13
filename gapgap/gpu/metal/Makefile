# Metal backend of the GPU path (Apple Silicon): the verifier with a sieve split between CPU
# threads (small primes) and the GPU (large primes).  See gilbreath_metal.mm.
# Like everything under gpu/: GNU General Public License, version 3 (../COPYING).
#
#     make -C gpu/metal            # ../../gilbreath-metal and pipe_test
#     make -C gpu/metal check      # device + CPU output against the CPU reference, byte for byte
BREW  ?= $(shell brew --prefix 2>/dev/null)
CXX   := clang++
FLAGS := -O3 -mcpu=native -std=c++17 -Wall -Wextra -I$(BREW)/include
LIBS  := -L$(BREW)/lib -lprimesieve -lpthread -framework Metal -framework Foundation

all: ../../gilbreath-metal pipe_test

gilbreath_metal.o: gilbreath_metal.mm ../gilbreath_gpu.h ../../kernels.h
	$(CXX) $(FLAGS) -fobjc-arc -c gilbreath_metal.mm -o $@

gilbreath_host.o: ../../gilbreath.cpp ../../kernels.h ../gilbreath_gpu.h
	$(CXX) $(FLAGS) -DGILBREATH_GPU -c ../../gilbreath.cpp -o $@

pipe_test.o: ../pipe_test.cpp ../gilbreath_gpu.h ../../kernels.h
	$(CXX) $(FLAGS) -c ../pipe_test.cpp -o $@

../../gilbreath-metal: gilbreath_host.o gilbreath_metal.o
	$(CXX) gilbreath_host.o gilbreath_metal.o $(LIBS) -o $@

pipe_test: pipe_test.o gilbreath_metal.o
	$(CXX) pipe_test.o gilbreath_metal.o $(LIBS) -o $@

check: pipe_test
	./pipe_test random 60 --metal

clean:
	rm -f *.o pipe_test ../../gilbreath-metal

.PHONY: all check clean
