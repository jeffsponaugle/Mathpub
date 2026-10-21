# Build the strobogrammatic-square search programs (OEIS A018848).  See README.md.
#
#   make            build all three programs
#   make clean      remove the binaries and the generated kernel header
#
# Programs:
#   strobsq    first version, exact GMP arithmetic (needs Homebrew gmp)
#   strobsq2   fast CPU version (no dependencies), splittable across processes
#   strobgpu   Metal GPU version (macOS).  It embeds strob.metal at build time
#              (strob_metal.h), so rebuild after editing strob.metal.
all: strobsq strobsq2 strobgpu

# GMP from Homebrew (/opt/homebrew on Apple silicon).
strobsq: strobsq.c
	cc -O2 -o $@ $< -I/opt/homebrew/include -L/opt/homebrew/lib -lgmp

# -mcpu=native tunes for the build machine; drop it when building for another Mac.
strobsq2: strobsq2.c
	cc -O3 -mcpu=native -o $@ $< -lm

# The kernel source as a C byte array (strob_metal, strob_metal_len).
strob_metal.h: strob.metal
	xxd -i $< > $@

strobgpu: strobgpu.m strob_metal.h
	clang -O2 -fobjc-arc -framework Metal -framework Foundation -o $@ strobgpu.m

clean:
	rm -f strobsq strobsq2 strobgpu strob_metal.h
.PHONY: all clean
