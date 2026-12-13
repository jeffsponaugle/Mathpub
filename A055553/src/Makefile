# Carmichael tabulation engine
CC ?= cc
CFLAGS ?= -O3 -Wall -Wno-unused-function
NVCC ?= /usr/local/cuda/bin/nvcc
NVFLAGS ?= -O3
CUDALIB ?= /usr/local/cuda/lib64

carm: carm.c carm_common.h kernels.h kbatch.h
	$(CC) $(CFLAGS) -o $@ carm.c -lm -lpthread

# GPU build (Linux + CUDA).  On mathx use: make carm_gpu NVFLAGS="-O3 -arch=sm_86"
carm_gpu: carm.c gpu_backend.cu carm_common.h kernels.h kbatch.h
	$(CC) $(CFLAGS) -DUSE_GPU -c -o carm_gpu.o carm.c
	$(NVCC) $(NVFLAGS) -c -o gpu_backend.o gpu_backend.cu
	g++ -o $@ carm_gpu.o gpu_backend.o -L$(CUDALIB) -lcudart -lm -lpthread

clean:
	rm -f carm carm_gpu *.o
