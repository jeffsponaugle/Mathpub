NVCC   ?= /usr/local/cuda/bin/nvcc
ARCH   ?= sm_121
PS     ?= $(HOME)/local
NVFLAGS ?= -O3 -std=c++17 -arch=$(ARCH) -Xcompiler -Wall,-fopenmp
DEFS   ?=

gpu_a263541: gpu_a263541.cu
	$(NVCC) $(NVFLAGS) $(DEFS) -I$(PS)/include -o $@ $< -L$(PS)/lib -lprimecount -lprimesieve -lgomp

clean:
	rm -f gpu_a263541
.PHONY: clean
