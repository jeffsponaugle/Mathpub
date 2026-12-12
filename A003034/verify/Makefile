CC ?= cc
CFLAGS ?= -O2 -Wall -Wextra

a003034_verify: a003034_verify.c
	$(CC) $(CFLAGS) -o $@ $< -lpthread

# about half a minute: A006245, canonical form, complete enumerations n <= 8 against every
# combination of frame rules / extra bounds, minima n = 3..12
test: a003034_verify
	./a003034_verify -selftest -t 4

# independent Python brute force (ordinary wiring diagrams, no pruning) against the complete
# enumeration of the C program, n = 3..8 (n = 8 takes about a minute)
brute: a003034_verify
	for n in 3 4 5 6 7 8; do \
	  ./a003034_verify $$n $$((n*(n-1)/2)) -key 0,0,0 -q > /tmp/a003034_full_$$n.out && \
	  python3 brute.py $$n /tmp/a003034_full_$$n.out || exit 1; done

# every target of the cross-check that fits a laptop (see check_targets.py)
targets: a003034_verify
	python3 check_targets.py -mode fast -t 4
	python3 check_targets.py -mode pure -t 4

clean:
	rm -f a003034_verify
