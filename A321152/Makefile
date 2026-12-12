CC ?= cc
CFLAGS ?= -O2 -Wall -Wextra

a321152: a321152.c
	$(CC) $(CFLAGS) -o $@ $< -lm

test: a321152
	./a321152 -T

clean:
	rm -f a321152
