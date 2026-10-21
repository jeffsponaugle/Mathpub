# Makefile for wief -- detects primesieve (required) and GMP (self-test only).
#
#   make          build ./wief
#   make test     self-test (FP path vs integer path vs GMP; all 69 known terms)
#                 and a run over p < 1e10 that must report exactly the 61 terms there
#   make gpu      build ./wief_gpu (CUDA; DGX Spark / GB10: ARCH=sm_121)
#   make config   show what was detected
#   make clean

CC      ?= cc
CFLAGS  ?= -O3 -mcpu=native -Wall -Wextra
# The FP arithmetic is exact only if the compiler fuses nothing on its own; the code
# asks for every FMA it wants explicitly.
override CFLAGS += -ffp-contract=off
LDLIBS   = -lpthread -lm

UNAME_S := $(shell uname -s)

# ---- primesieve: pkg-config, then ~/local (the Sparks), then Homebrew ----
ifeq ($(shell pkg-config --exists primesieve 2>/dev/null && echo yes),yes)
  PS_CFLAGS := $(shell pkg-config --cflags primesieve)
  PS_LIBS   := $(shell pkg-config --libs primesieve)
else ifneq ($(wildcard $(HOME)/local/include/primesieve.h),)
  PS_CFLAGS := -I$(HOME)/local/include
  PS_LIBS   := -L$(HOME)/local/lib -Wl,-rpath,$(HOME)/local/lib -lprimesieve
else ifneq ($(wildcard /opt/homebrew/include/primesieve.h),)
  PS_CFLAGS := -I/opt/homebrew/include
  PS_LIBS   := -L/opt/homebrew/lib -lprimesieve
else
  PS_CFLAGS :=
  PS_LIBS   := -lprimesieve
endif

# ---- GMP (optional; only the self-test uses it) ----
GMP_DIR := $(firstword $(wildcard /opt/homebrew/include/gmp.h /usr/include/gmp.h /usr/include/*/gmp.h $(HOME)/local/include/gmp.h))
ifneq ($(GMP_DIR),)
  GMP_CFLAGS := -DHAVE_GMP -I$(dir $(GMP_DIR))
  GMP_LIBS   := -L$(patsubst %/include/,%/lib,$(dir $(GMP_DIR))) -lgmp
endif

wief: wief.c Makefile
	$(CC) $(CFLAGS) $(PS_CFLAGS) $(GMP_CFLAGS) -o $@ wief.c $(PS_LIBS) $(GMP_LIBS) $(LDLIBS)

NVCC ?= /usr/local/cuda/bin/nvcc
ARCH ?= sm_121
gpu: wief_gpu
wief_gpu: wief_gpu.cu Makefile
	$(NVCC) -O3 -std=c++17 -arch=$(ARCH) $(PS_CFLAGS) -o $@ wief_gpu.cu $(PS_LIBS) -lpthread

test: wief
	./wief -T
	@rm -f /tmp/wief_test_$$$$.log; \
	./wief -u 1e9 -o /tmp/wief_test_$$$$.log 0 1e10 >/dev/null; \
	n=$$(grep -c '^H' /tmp/wief_test_$$$$.log); \
	np=$$(awk '/^U/{n+=$$5} END{print n}' /tmp/wief_test_$$$$.log); \
	echo "p < 1e10: $$n hits (expect 61), $$np primes (expect 455052511)"; \
	rm -f /tmp/wief_test_$$$$.log; test "$$n" = 61 -a "$$np" = 455052511

config:
	@echo "uname      : $(UNAME_S)"
	@echo "CC         : $(CC)"
	@echo "primesieve : $(PS_CFLAGS) $(PS_LIBS)"
	@echo "GMP        : $(if $(GMP_DIR),$(GMP_CFLAGS) $(GMP_LIBS),not found (self-test skips GMP))"

clean:
	rm -f wief wief_gpu

.PHONY: gpu test config clean
