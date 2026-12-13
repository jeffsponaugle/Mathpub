NVCC ?= /usr/local/cuda/bin/nvcc
ARCH ?= sm_121
gsieve: gsieve.cu
	$(NVCC) -O3 -std=c++17 -arch=$(ARCH) -o $@ $<
clean:
	rm -f gsieve
