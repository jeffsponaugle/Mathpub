# A330308 tool (also A174106, A174862, A330309). Needs primesieve >= 11
# (brew install primesieve / apt install libprimesieve-dev).
#
# PREFIX is where primesieve lives when it is not in the compiler's default paths:
# the Homebrew prefix on macOS, /usr/local elsewhere.  Override with `make PREFIX=/opt/foo`.
# The AVX-512 IFMA kernel is compiled with a target attribute and chosen at run time,
# so no -march flag is needed.
PREFIX  ?= $(shell brew --prefix 2>/dev/null || echo /usr/local)
CFLAGS  ?= -O2 -std=gnu11 -Wall -Wextra -pthread -I$(PREFIX)/include
LDFLAGS ?= -L$(PREFIX)/lib -Wl,-rpath,$(PREFIX)/lib
LDLIBS  ?= -lprimesieve -lm

a330308: a330308.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS) $(LDLIBS)

test: a330308
	./a330308 selftest

clean:
	rm -f a330308

.PHONY: test clean
