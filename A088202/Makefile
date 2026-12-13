CC      ?= cc
CFLAGS  ?= -O3 -march=native -Wall -Wextra

all: qclass qklein

qclass: qclass.c
	$(CC) $(CFLAGS) -o $@ $<

qklein: qklein.c
	$(CC) $(CFLAGS) -o $@ $<

# Re-check every stored colouring with the independent checker.
verify:
	python3 verify.py results/*.txt known/*.txt

# Quick self-test: known positives, exhaustive negatives, and the n = 12 census.
test: qclass qklein
	@mkdir -p .test
	./qclass -n 12 -L vvvvvv -seed 1 -o .test/q12.txt && python3 verify.py .test/q12.txt
	./qclass -n 21 -L qqqqq  -seed 1 -o .test/q21.txt && python3 verify.py .test/q21.txt
	./qklein -n 28 -seed 1 -o .test/q28.txt && python3 verify.py .test/q28.txt
	./qclass -n 8 -L fffffff  ; test $$? -eq 1
	./qclass -n 9 -L ffffffff ; test $$? -eq 1
	./qclass -n 12 -L kkk -count 2>&1 | grep -q "258 solutions"
	./qclass -n 12 -L vvvvvv -pins 0,1,2,3,4,5 -count 2>&1 | grep -q "356 solutions"
	@rm -rf .test
	@echo "all tests passed"

clean:
	rm -rf qclass qklein .test

.PHONY: all verify test clean
