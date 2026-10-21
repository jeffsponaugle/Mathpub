# Build file for the A004029 project (space-group counts).
#
#   make            build the project's tools: enantio (C, on top of CARAT's
#                   library), zverify and extend1 (C++, independent of CARAT)
#   make carat      build CARAT itself (library + programs) from the clone in
#                   carat/, generating carat/Makefile.local first if needed
#                   (CARAT's own build needs autotools; this one does not)
#   make static     copies of enantio, zverify, extend1 and CARAT's
#                   Normalizer and Z_equiv with GMP linked statically, in
#                   dist/static/ -- for machines without GMP
#   make clean      remove the project's binaries
#
# Requirements: clang/clang++ and GMP (Homebrew, /opt/homebrew).
CARAT   = carat
CC      = clang
CFLAGS  = -O2 -std=gnu11 -w -I$(CARAT)/include -I/opt/homebrew/include
LDLIBS  = -L/opt/homebrew/lib -lgmp -lm

all: enantio zverify extend1

carat:
	[ -f $(CARAT)/Makefile.local ] || python3 scripts/make_carat_makefile.py $(CARAT)
	$(MAKE) -C $(CARAT) -f Makefile.local -j14 all

enantio: src/enantio.c $(CARAT)/libfunctions.a
	$(CC) $(CFLAGS) $< $(CARAT)/libfunctions.a $(LDLIBS) -o $@

clean:
	rm -f enantio zverify extend1

.PHONY: all carat clean static

zverify: src/zverify.cpp src/carat_io.hpp
	clang++ -O2 -std=c++17 -Wall -I/opt/homebrew/include $< -L/opt/homebrew/lib -lgmpxx -lgmp -o $@

extend1: src/extend1.cpp src/carat_io.hpp
	clang++ -O2 -std=c++17 -Wall -I/opt/homebrew/include $< -L/opt/homebrew/lib -lgmpxx -lgmp -o $@

# Static GMP builds (only system libraries remain dynamic) for other machines.
GMPA = /opt/homebrew/lib/libgmp.a
static: $(CARAT)/libfunctions.a
	mkdir -p dist/static
	$(CC) $(CFLAGS) src/enantio.c $(CARAT)/libfunctions.a $(GMPA) -lm -o dist/static/enantio
	clang++ -O2 -std=c++17 -w -I/opt/homebrew/include src/zverify.cpp /opt/homebrew/lib/libgmpxx.a $(GMPA) -o dist/static/zverify
	clang++ -O2 -std=c++17 -w -I/opt/homebrew/include src/extend1.cpp /opt/homebrew/lib/libgmpxx.a $(GMPA) -o dist/static/extend1
	$(CC) -O2 -std=gnu89 -w -I$(CARAT)/include -I/opt/homebrew/include $(CARAT)/src/normalizer.c $(CARAT)/libfunctions.a $(GMPA) -lm -o dist/static/Normalizer
	$(CC) -O2 -std=gnu89 -w -I$(CARAT)/include -I/opt/homebrew/include $(CARAT)/src/z_equiv.c $(CARAT)/libfunctions.a $(GMPA) -lm -o dist/static/Z_equiv
