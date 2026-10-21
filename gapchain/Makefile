# Build gapsieve and gapchain_ps -- see README.md.
#
#   make              build both programs
#   make gapsieve     build only the sieve (no dependencies; on a Mac it
#                     includes the Metal GPU search, --gpu)
#   make gapchain_ps  build only the enumeration tool (needs primesieve)
#   make clean        remove the binaries
#   make NATIVE=      build for a generic CPU instead of this one
#   make GPU=0        on a Mac, build gapsieve without the GPU search
#   make CUDA=1       on Linux with an NVIDIA GPU and the CUDA toolkit, build
#                     gapsieve with the CUDA GPU search (--gpu)
#
# Override on the command line, e.g.  make CC=gcc CFLAGS=-O2
#
# What gets built, and from what:
#
#   gapsieve     the search program.  Three variants, chosen at build time:
#                  CPU only     gapsieve.c                      (any system)
#                  Metal GPU    gapsieve_gpu.m includes gapsieve.c, plus the
#                               kernels in gapsieve.metal       (macOS)
#                  CUDA GPU     gapsieve_cuda_host.c includes gapsieve.c,
#                               plus the kernels in gapsieve_cuda.cu  (Linux)
#                The GPU variants still search on the CPU without --gpu.
#   gapchain_ps  the exact-enumeration tool, gapchain_ps.c, which walks the
#                primes with the primesieve library.
#
# Generated files: gapsieve_metal.h (Metal builds) and gapsieve_cuda_host.o
# (CUDA builds).  Both are removed by make clean and never edited by hand.
#
# Common failures:
#   - "primesieve.h not found" or a link error for gapchain_ps: install
#     primesieve (Homebrew: brew install primesieve; Debian/Ubuntu:
#     apt install libprimesieve-dev), or point PS_CFLAGS/PS_LIBS at it.
#   - "Illegal instruction" when running a binary on another machine: it was
#     built for the CPU that built it (NATIVE); rebuild there, or use NATIVE=.
#   - "xxd: command not found" in a Metal build: xxd ships with macOS (it
#     comes with vim); install it, or build with GPU=0.
#   - nvcc missing, or a CUDA older than 11.5 rejecting -arch=native: install
#     the CUDA toolkit or set CUDA_ARCH, e.g. CUDA_ARCH=-arch=sm_87.

# The C compiler, and the pkg-config used to find primesieve.  Both can be
# overridden on the command line.
CC         ?= cc
PKG_CONFIG ?= pkg-config

# Compile for the CPU doing the build.  On an x86 box this doubled the sieve's
# speed (55 -> 112 T/s), since compilers otherwise target a generic x86-64
# without AVX; on Apple Silicon it makes no difference.  The binary may not run
# on older CPUs, so build on the machine that runs the search.  Compilers name
# the flag differently, so use the first one this compiler accepts.
# (Each candidate flag is tried by compiling an empty file; if neither is
# accepted, NATIVE is empty and the build targets a generic CPU.  Setting
# NATIVE on the command line, even to nothing, skips the probe.)
ifeq ($(origin NATIVE),undefined)
NATIVE := $(shell for f in -march=native -mcpu=native; do \
            $(CC) $$f -x c -c /dev/null -o /dev/null 2>/dev/null && \
            echo $$f && break; done)
endif

# Optimization and warnings for every C compile.  -O3 matters: the sieve's
# inner loops are most of the run time.
CFLAGS     ?= -O3 -Wall -Wextra $(NATIVE)

# primesieve, for gapchain_ps only: pkg-config if it knows the library,
# otherwise Homebrew's prefix, otherwise the compiler's default paths.
# PS_CFLAGS holds the include flags and PS_LIBS the link flags; either can be
# set on the command line instead.
PS_CFLAGS := $(shell $(PKG_CONFIG) --cflags primesieve 2>/dev/null)
PS_LIBS   := $(shell $(PKG_CONFIG) --libs primesieve 2>/dev/null)
ifeq ($(strip $(PS_LIBS)),)
# (brew is often not on the PATH of a non-interactive ssh session)
BREW_PREFIX := $(shell brew --prefix 2>/dev/null || \
                 { test -d /opt/homebrew && echo /opt/homebrew; })
ifneq ($(BREW_PREFIX),)
PS_CFLAGS := -I$(BREW_PREFIX)/include
PS_LIBS   := -L$(BREW_PREFIX)/lib -lprimesieve
else
PS_LIBS   := -lprimesieve
endif
endif

# all -- the default target: both programs.
all: gapsieve gapchain_ps

# On a Mac, gapsieve also gets the Metal GPU search: gapsieve_gpu.m includes
# gapsieve.c, and xxd embeds the kernels so the binary stands alone.
# (GPU defaults to 1 on macOS only; GPU=0 builds the CPU-only variant there.
# On other systems GPU is unset, so the CPU-only rule below applies unless
# CUDA=1.)
ifeq ($(shell uname -s),Darwin)
GPU ?= 1
endif

# With CUDA=1, gapsieve gets the CUDA GPU search instead: gapsieve_cuda_host.c
# includes gapsieve.c, and gapsieve_cuda.cu holds the kernels.  -arch=native
# compiles for the GPU in the machine doing the build (CUDA 11.5 and later),
# such as sm_121 on a DGX Spark or sm_87 on a Jetson Orin.  To build for a
# different GPU, set CUDA_ARCH, e.g. make CUDA=1 CUDA_ARCH=-arch=sm_87.
NVCC      ?= nvcc
CUDA_ARCH ?= -arch=native

# gapsieve -- the search program, in one of three variants.
#
#   CUDA=1:  compile the host side (gapsieve_cuda_host.c, which includes
#            gapsieve.c) with $(CC) into gapsieve_cuda_host.o, then let nvcc
#            compile the kernels in gapsieve_cuda.cu and link both.
#            Inputs: the four files listed.  Output: gapsieve, plus the
#            intermediate gapsieve_cuda_host.o.  Fails if nvcc is missing or
#            does not know CUDA_ARCH.
#   GPU=1:   (the macOS default) xxd turns gapsieve.metal into a C array in
#            gapsieve_metal.h, which gapsieve_gpu.m includes; the Metal
#            framework compiles that source when gapsieve starts with --gpu,
#            so a kernel compile error shows up then, not here.  Output:
#            gapsieve and gapsieve_metal.h.  Fails without xxd or the Metal
#            and Foundation frameworks.
#   else:    the CPU-only build of gapsieve.c.  Output: gapsieve.
#
# gapsieve has no external library dependencies in any variant.
ifeq ($(CUDA),1)
gapsieve: gapsieve.c gapsieve_cuda_host.c gapsieve_cuda.cu gapsieve_cuda.h
	$(CC) $(CFLAGS) -pthread -c -o gapsieve_cuda_host.o gapsieve_cuda_host.c
	$(NVCC) -O3 $(CUDA_ARCH) -o $@ gapsieve_cuda.cu gapsieve_cuda_host.o -lpthread
else ifeq ($(GPU),1)
gapsieve: gapsieve.c gapsieve_gpu.m gapsieve.metal
	xxd -i gapsieve.metal > gapsieve_metal.h
	$(CC) $(CFLAGS) -fobjc-arc -pthread -o $@ gapsieve_gpu.m \
	    -framework Metal -framework Foundation
else
gapsieve: gapsieve.c
	$(CC) $(CFLAGS) -pthread -o $@ gapsieve.c
endif

# gapchain_ps -- the exact-enumeration tool.  Input: gapchain_ps.c.  Output:
# gapchain_ps, linked against primesieve.  Fails at compile or link time if
# primesieve isn't found (see PS_CFLAGS and PS_LIBS above).
# -lm for sqrtl, which glibc keeps in libm
gapchain_ps: gapchain_ps.c
	$(CC) $(CFLAGS) -pthread $(PS_CFLAGS) -o $@ gapchain_ps.c $(PS_LIBS) -lm

# clean -- remove both binaries and the generated files.  Checkpoints, logs
# and results are never touched.
clean:
	rm -f gapsieve gapchain_ps gapsieve_metal.h gapsieve_cuda_host.o

.PHONY: all clean
