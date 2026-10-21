# Build sigsearch.  PREFIX: where PARI/GP and GMP headers+libs live.
PREFIX ?= /opt/homebrew
PARI_PREFIX ?= $(PREFIX)
CXX ?= clang++
CXXFLAGS ?= -O3 -mcpu=native -std=c++17 -Wall -Wno-unused-function
INC = -I$(PARI_PREFIX)/include -I$(PREFIX)/include
LIB = -L$(PARI_PREFIX)/lib -L$(PREFIX)/lib -Wl,-rpath,$(PARI_PREFIX)/lib -lpari -lgmp

sigsearch: sigsearch.cpp
	$(CXX) $(CXXFLAGS) $(INC) -o $@ $< $(LIB)

clean:
	rm -f sigsearch
