# a248757 - pentanacci prime search (OEIS A248757)
# macOS (Homebrew):  make
# Linux:             make PREFIX=/usr
UNAME := $(shell uname -s)
ifeq ($(UNAME),Darwin)
PREFIX ?= /opt/homebrew
ARCHFLAGS ?= -mcpu=native
else
PREFIX ?= /usr
ARCHFLAGS ?= -march=native
endif
CC ?= cc
CFLAGS ?= -O3 $(ARCHFLAGS) -Wall -Wextra -std=gnu11
LDLIBS = -L$(PREFIX)/lib -lprimesieve -lgmp -lpthread -lm

all: a248757

a248757: a248757.c
	$(CC) $(CFLAGS) -I$(PREFIX)/include -o $@ $< $(LDLIBS)

# gwnum PRP tester (x86-64 Linux): GWDIR = Prime95 source's gwnum dir,
# after `make -f make64` there.
GWDIR ?= $(HOME)/src/p95dl/src/gwnum
gwprp: gwprp.c
	$(CC) -O2 -DX86_64 -Wall -I$(GWDIR) -I$(GWDIR)/.. -o $@ $< \
	    $(GWDIR)/gwnum.a $(GWDIR)/polymult.a -L$(PREFIX)/lib -lgmp \
	    -lstdc++ -lpthread -lm

# FFT length gwprp will use for P(n) on this CPU (planning tool, same libs)
fftlen: fftlen.c
	$(CC) -O2 -DX86_64 -Wall -I$(GWDIR) -I$(GWDIR)/.. -o $@ $< \
	    $(GWDIR)/gwnum.a $(GWDIR)/polymult.a -L$(PREFIX)/lib -lgmp \
	    -lstdc++ -lpthread -lm

clean:
	rm -f a248757 gwprp fftlen
.PHONY: all clean
