CC      ?= cc
CFLAGS  ?= -O3 -march=native -Wall -Wextra -Wno-unused-function
LDFLAGS ?= -lm
# 10^9-digit pi text file ("3.1415...") used by 'make test'; it lives outside
# the repo - override with: make test PI1B=/path/to/pi-1b.txt
PI1B    ?= ../pidata/pi-1b.txt

all: a287994

a287994: a287994.c pi_common.h
	$(CC) $(CFLAGS) -pthread -o $@ a287994.c $(LDFLAGS)

# correctness check: a(1)..a(8) of both sequences (positions and values) - every
# known term that lies inside the first 10^9 digits; each line checks one n
test: a287994
	@test -f "$(PI1B)" || { echo "make test needs the 1B-digit text file: make test PI1B=/path/to/pi-1b.txt"; exit 1; }
	./a287994 -p $(PI1B) -l 1-8 -n 200M 2>/dev/null > /tmp/_a287994_test.txt
	grep -q 'A287994(1) = 24  A290977(1) = 3 '                /tmp/_a287994_test.txt && echo "a(1) OK"
	grep -q 'A287994(2) = 413  A290977(2) = 59 '              /tmp/_a287994_test.txt && echo "a(2) OK"
	grep -q 'A287994(3) = 326  A290977(3) = 209 '             /tmp/_a287994_test.txt && echo "a(3) OK"
	grep -q 'A287994(4) = 8239  A290977(4) = 9314 '           /tmp/_a287994_test.txt && echo "a(4) OK"
	grep -q 'A287994(5) = 107472  A290977(5) = 64015 '        /tmp/_a287994_test.txt && echo "a(5) OK"
	grep -q 'A287994(6) = 1632152  A290977(6) = 886287 '      /tmp/_a287994_test.txt && echo "a(6) OK"
	grep -q 'A287994(7) = 9719518  A290977(7) = 7348278 '     /tmp/_a287994_test.txt && echo "a(7) OK"
	grep -q 'A287994(8) = 106235025  A290977(8) = 85105027 '  /tmp/_a287994_test.txt && echo "a(8) OK"

clean:
	rm -f a287994
.PHONY: all test clean
