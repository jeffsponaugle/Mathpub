CC ?= cc
CFLAGS ?= -O2 -Wall

a003034: a003034.c
	$(CC) $(CFLAGS) -o $@ $< -lpthread

# quick self test (seconds): sweep normal form vs A006245, minima vs A003034(3..13),
# pruned search vs exhaustive enumeration for n <= 8
test: a003034
	./a003034 -selftest

# longer self test (a few minutes): also n = 14 and exhaustive n = 9
test2: a003034
	./a003034 -selftest2

clean:
	rm -f a003034
