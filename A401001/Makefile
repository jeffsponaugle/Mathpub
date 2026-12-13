CC      ?= cc
CFLAGS  ?= -O3 -mcpu=native -Wall -Wextra -std=gnu11
LDLIBS  = -lpthread -lm

all: a401001 ref

a401001: a401001.c
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

ref: ref.c
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

clean:
	rm -f a401001 ref

.PHONY: all clean
