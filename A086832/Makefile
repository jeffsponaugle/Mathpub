OMP     ?= /opt/homebrew/opt/libomp
CFLAGS  ?= -O3 -mcpu=native -Wall -Wextra
OMPFLAGS = -Xpreprocessor -fopenmp -I$(OMP)/include -L$(OMP)/lib -lomp
BIN     ?= .

all: $(BIN)/a086832_16 $(BIN)/a086832_32

$(BIN)/a086832_16: a086832.c
	clang $(CFLAGS) -DW=16 $(OMPFLAGS) -o $@ $<

$(BIN)/a086832_32: a086832.c
	clang $(CFLAGS) -DW=32 $(OMPFLAGS) -o $@ $<

# small tiles, so that the tiled code path is exercised for small n
$(BIN)/a086832_16_g4: a086832.c
	clang $(CFLAGS) -DW=16 -DGMAX=4 $(OMPFLAGS) -o $@ $<

$(BIN)/a086832_32_g4: a086832.c
	clang $(CFLAGS) -DW=32 -DGMAX=4 $(OMPFLAGS) -o $@ $<

test: $(BIN)/a086832_16_g4 $(BIN)/a086832_32_g4

.PHONY: all test
