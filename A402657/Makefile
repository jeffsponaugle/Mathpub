CC      ?= cc
CFLAGS  ?= -O3 -Wall -Wextra

a402657: a402657.c
	$(CC) $(CFLAGS) -o $@ a402657.c -lpthread -lm

test: a402657
	./a402657 -s

clean:
	rm -f a402657

.PHONY: test clean
