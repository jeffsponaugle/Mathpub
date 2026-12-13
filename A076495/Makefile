# A076495 search tools.  Plain C11 + pthreads; builds with clang (macOS) or gcc (Linux).
CC ?= cc
ARCHFLAG ?= $(shell uname -m | grep -qE "arm64|aarch64" && echo -mcpu=native || echo -march=native)
CFLAGS ?= -O3 -std=gnu11 -Wall -Wextra -Wno-unused-function $(ARCHFLAG)
LDLIBS = -lpthread -lm

BIN = bin
PROGS = $(BIN)/bfsieve $(BIN)/lpf $(BIN)/lpfw $(BIN)/a5

all: $(PROGS)

$(BIN):
	mkdir -p $(BIN)

$(BIN)/%: src/%.c src/common.h | $(BIN)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

clean:
	rm -rf $(BIN)

.PHONY: all clean
