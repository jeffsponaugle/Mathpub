CC ?= cc
CFLAGS ?= -O3 -march=native -Wall -Wextra
GMPINC ?= $(shell [ -d /opt/homebrew/include ] && echo -I/opt/homebrew/include)
GMPLIB ?= $(shell [ -d /opt/homebrew/lib ] && echo -L/opt/homebrew/lib)

all: a005184 heuristic
a005184: a005184.c
	$(CC) $(CFLAGS) -o $@ $< -lpthread -lm
heuristic: heuristic.c
	$(CC) -O2 $(GMPINC) -o $@ $< $(GMPLIB) -lgmp -lm
test: a005184
	./a005184 -T
clean:
	rm -f a005184 heuristic
