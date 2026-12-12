CC      ?= cc
CFLAGS  ?= -O3 -Wall -Wextra

a401435: a401435.c
	$(CC) $(CFLAGS) -o $@ a401435.c -lpthread

test: a401435
	./a401435 -s

clean:
	rm -f a401435

.PHONY: test clean
