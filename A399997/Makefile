# A399997 search tool.  `make` builds for the local CPU (-mcpu=native on aarch64 Linux,
# -march=native elsewhere); `make test` runs the selftest.
UNAME_M := $(shell uname -m)
UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S)-$(UNAME_M),Linux-aarch64)
  ARCH ?= -mcpu=native
else
  ARCH ?= -march=native
endif
CFLAGS  ?= -O3 $(ARCH) -std=gnu11 -Wall -Wextra -pthread
LDLIBS  ?= -lm

a399997: a399997.c
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

# n = 17..20 need 192-bit difference sets
a399997_w3: a399997.c
	$(CC) $(CFLAGS) -DWORDS=3 -o $@ $< $(LDLIBS)

# independent value-driven check (shares no search code with a399997.c)
a399997_vd: a399997_vd.c
	$(CC) $(CFLAGS) -o $@ $<

# the same check with 192-bit sets, for n = 17..20
a399997_vd_w3: a399997_vd.c
	$(CC) $(CFLAGS) -DWORDS=3 -o $@ $<

test: a399997
	./a399997 selftest

clean:
	rm -f a399997 a399997_w3 a399997_vd a399997_vd_w3 a399997_cuda a399997_emu

.PHONY: test clean cuda

# GPU version (DGX Spark / GB10: sm_121).  W = 32-bit words per bitset: 4 for n <= 16, 5 for n <= 18.
NVCC    ?= /usr/local/cuda/bin/nvcc
CUARCH  ?= sm_121
W       ?= 4
NVFLAGS ?= -O3 -std=c++17 -arch=$(CUARCH) -DW=$(W) -Xptxas -v

cuda: a399997_cuda

a399997_cuda: a399997_cuda.cu
	$(NVCC) $(NVFLAGS) -o $@ $<

# host emulation of the kernel (no CUDA needed), for testing the search state machine
a399997_emu: a399997_cuda.cu
	$(CXX) -O2 -std=c++17 -DW=$(W) -x c++ -o $@ $<
