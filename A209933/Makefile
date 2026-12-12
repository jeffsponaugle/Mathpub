# a209933 -- OEIS A209933 (numbers divisible by all digits of their divisors)
# Needs GMP (Homebrew on macOS: /opt/homebrew; Debian: libgmp-dev).
CC      ?= cc
CFLAGS  ?= -O2 -Wall -Wextra
PREFIX  := $(shell [ -d /opt/homebrew/include ] && echo /opt/homebrew)
ifneq ($(PREFIX),)
CFLAGS  += -I$(PREFIX)/include
LDFLAGS += -L$(PREFIX)/lib
endif
LDLIBS  := -lgmp -lpthread

all: a209933

a209933: a209933.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS) $(LDLIBS)

test: a209933
	./a209933 selftest

clean:
	rm -f a209933

.PHONY: all test clean
