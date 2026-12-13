# GPU path of the Gilbreath verifier (NVIDIA GPUs, CUDA 13).  Run on the GPU machine:
#
#     make -C gpu cudasieve  # build the patched CUDASieve library (once)
#     make -C gpu            # bitmap_test, pipe_test and ../gilbreath-gpu
#     make -C gpu check      # the tests
#
# Needs CUDASieve with gpu/cudasieve-bitmap.patch applied and built (see README.md, "GPU path")
# and primesieve.  Everything that links CUDASieve is GPL-3.0, and so are the files of this
# folder: GNU General Public License, version 3 (COPYING).
DEPS  ?= $(HOME)/gapgap/deps
CUDA  ?= /usr/local/cuda-13
CS    ?= $(DEPS)/CUDASieve
PS    ?= $(DEPS)/prefix
ARCHF ?= -arch=compute_121 -code=sm_121
CXX   ?= g++

NVCC    := $(CUDA)/bin/nvcc
NVFLAGS := -O3 -std=c++17 $(ARCHF) -static-global-template-stub=false -I$(CS)/include -I$(PS)/include
NATIVE  := $(if $(filter arm64 aarch64,$(shell uname -m)),-mcpu=native,-march=native)
CXXFLAGS:= -O3 $(NATIVE) -std=c++17 -Wall -Wextra -I$(PS)/include
LIBS    := -L$(CS) -lcudasieve -L$(PS)/lib -lprimesieve -lpthread

all: bitmap_test pipe_test ../gilbreath-gpu

# CUDASieve itself, after `git apply gpu/cudasieve-bitmap.patch` in $(CS).  Its makefile does not
# know about header dependencies, hence the rm.
cudasieve:
	cd $(CS) && rm -f obj/*.o libcudasieve.a && $(MAKE) CUDA_DIR=$(CUDA) \
	  NVCC_FLAGS="-ccbin g++ -std=c++14 $(ARCHF) --ptxas-options=-dlcm=cs -lineinfo -static-global-template-stub=false" \
	  libcudasieve.a

gilbreath_gpu.o: gilbreath_gpu.cu gilbreath_gpu.h $(CS)/libcudasieve.a
	$(NVCC) $(NVFLAGS) -c gilbreath_gpu.cu -o $@

bitmap_test: bitmap_test.cu $(CS)/libcudasieve.a
	$(NVCC) $(NVFLAGS) bitmap_test.cu $(LIBS) -o $@

pipe_test.o: pipe_test.cpp gilbreath_gpu.h ../kernels.h
	$(CXX) $(CXXFLAGS) -c pipe_test.cpp -o $@

pipe_test: pipe_test.o gilbreath_gpu.o
	$(NVCC) $(ARCHF) pipe_test.o gilbreath_gpu.o $(LIBS) -o $@

gilbreath_host.o: ../gilbreath.cpp ../kernels.h gilbreath_gpu.h
	$(CXX) $(CXXFLAGS) -DGILBREATH_GPU -c ../gilbreath.cpp -o $@

../gilbreath-gpu: gilbreath_host.o gilbreath_gpu.o
	$(NVCC) $(ARCHF) gilbreath_host.o gilbreath_gpu.o $(LIBS) -o $@

check: bitmap_test pipe_test
	./bitmap_test
	./bitmap_test buckets 12
	./pipe_test random 60

# Timing tools (not part of `all`): variants of the large-prime kernel, and CUDASieve's block
# sieve as a function of the number of primes it is given.
lg_bench: lg_bench.cu
	$(NVCC) $(NVFLAGS) lg_bench.cu -L$(PS)/lib -lprimesieve -lpthread -o $@

sm_bench: sm_bench.cu $(CS)/libcudasieve.a
	$(NVCC) $(NVFLAGS) sm_bench.cu $(LIBS) -o $@

clean:
	rm -f *.o bitmap_test pipe_test lg_bench sm_bench ../gilbreath-gpu

.PHONY: all cudasieve check clean
