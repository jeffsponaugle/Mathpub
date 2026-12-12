CC ?= cc
CFLAGS ?= -O3 -march=native -Wall -Wextra

a137468: a137468.c
	$(CC) $(CFLAGS) -pthread -o $@ $< -lm

selftest: a137468
	./a137468 --selftest

clean:
	rm -f a137468

.PHONY: selftest clean
