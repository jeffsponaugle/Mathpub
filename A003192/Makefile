CXX      ?= clang++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra

all: uk uk14 brute

uk: uk.cpp
	$(CXX) $(CXXFLAGS) -o $@ $< -lpthread

# the same program with 128-bit state keys, for boards 14 columns wide
uk14: uk.cpp
	$(CXX) $(CXXFLAGS) -DWIDE -o $@ $< -lpthread

brute: brute.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

# about a minute: brute force, OEIS tables, Kisman's long boards, internal consistency
check: all
	python3 validate.py std

clean:
	rm -f uk uk14 brute

.PHONY: all check clean
