# A355798..A355801 tools: plain C11 + pthreads, no other libraries.
CFLAGS ?= -O2 -std=gnu11 -Wall -Wextra -pthread

all: a355798 a355801

a355798: a355798.c
	$(CC) $(CFLAGS) -o $@ $<

a355801: a355801.c
	$(CC) $(CFLAGS) -o $@ $<

test: all
	./a355798 selftest
	./a355801 selftest

clean:
	rm -f a355798 a355801

.PHONY: all test clean
