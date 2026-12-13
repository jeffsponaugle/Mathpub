CC ?= cc
CFLAGS ?= -O3
PY ?= python3

BINS = bt5 bt7_greedy bt7_lines bt7_cross e2 e3 s1

all: $(BINS)

# Generated headers
.SECONDARY: plan5.h plan7_greedy.h plan7_lines.h plan7_cross.h nprime7.h

nprime7.h: lattice.py explore.py
	$(PY) lattice.py 7

plan5.h: gen.py explore.py
	$(PY) gen.py 5 greedy plan5.h 1

plan7_%.h: gen.py explore.py
	$(PY) gen.py 7 $* $@ 1

# Brute-force counter / tree-size estimator (one binary per search plan)
bt5: bt.c plan5.h
	$(CC) $(CFLAGS) -DPLAN='"plan5.h"' -o $@ bt.c -lm

bt7_%: bt.c plan7_%.h
	$(CC) $(CFLAGS) -DPLAN='"plan7_$*.h"' -o $@ bt.c -lm

# Mod-7 lifting: two independent lift counters and the stage-1 probe
e2: e2.c nprime7.h
	$(CC) $(CFLAGS) -o $@ e2.c -lm

e3: e3.c nprime7.h
	$(CC) $(CFLAGS) -o $@ e3.c

s1: s1.c nprime7.h
	$(CC) $(CFLAGS) -o $@ s1.c -lm

# Quick self-checks (about 10 seconds)
check: bt5 e2 e3
	@echo "order 5, exhaustive (expect 1.152000e+03 solutions with 1 at the origin):"
	@./bt5 1 1 | tail -1
	@echo "order 7, two lift counters on the same two patterns (must be identical):"
	@./e2 2 1 | grep '^Y#' > .check_e2.txt
	@./e3 2 1 | grep '^Y#' > .check_e3.txt
	@cat .check_e3.txt
	@cmp .check_e2.txt .check_e3.txt && echo "OK: e2 and e3 agree"
	@rm -f .check_e2.txt .check_e3.txt

estimate:
	$(PY) aggregate.py results/sampling_runs.txt

clean:
	rm -f $(BINS) plan5.h plan7_*.h nprime5.h nprime7.h .check_e2.txt .check_e3.txt
	rm -rf __pycache__

.PHONY: all check estimate clean
