CC      ?= cc
CFLAGS  ?= -O3 -march=native -Wall -Wextra -Wno-unused-function -pthread
LDFLAGS ?= -lm
# digit file used by 'make test' (1B digits of pi as text, "3.1415..."); keep it
# outside the repo and point here, e.g. make test PI1B=/data/pi-1b.txt
PI1B    ?= pi-1b.txt

all: pibloom pibloomt pisearch pifind piself pitable pimatchscan pimatchsort pimatchverify ycdtool ycd_test

pibloom: pibloom.c pi_common.h
	$(CC) $(CFLAGS) -o $@ pibloom.c $(LDFLAGS)

pisearch: pisearch.c pi_common.h
	$(CC) $(CFLAGS) -o $@ pisearch.c $(LDFLAGS)

pibloomt: pibloomt.c pi_common.h
	$(CC) $(CFLAGS) -pthread -o $@ pibloomt.c $(LDFLAGS)

pifind: pifind.c pi_common.h
	$(CC) $(CFLAGS) -o $@ pifind.c $(LDFLAGS)

pimatchscan: pimatchscan.c pimatch.h pi_common.h
	$(CC) $(CFLAGS) -o $@ pimatchscan.c $(LDFLAGS)

pimatchsort: pimatchsort.c pimatch.h pi_common.h
	$(CC) $(CFLAGS) -o $@ pimatchsort.c $(LDFLAGS)

pimatchverify: pimatchverify.c pimatch.h pi_common.h
	$(CC) $(CFLAGS) -o $@ pimatchverify.c $(LDFLAGS)

# standalone .ycd library (ycd.h + ycd.c, no dependency on the pi tools) and its front end / self-test
ycdtool: ycdtool.c ycd.c ycd.h
	$(CC) -O2 -std=c99 -Wall -Wextra -o $@ ycdtool.c ycd.c

ycd_test: ycd_test.c ycd.c ycd.h
	$(CC) -O2 -std=c99 -Wall -Wextra -o $@ ycd_test.c ycd.c

piself: piself.c pi_common.h
	$(CC) $(CFLAGS) -o $@ piself.c $(LDFLAGS)

pitable: pitable.c pi_common.h
	$(CC) $(CFLAGS) -o $@ pitable.c $(LDFLAGS)

# quick correctness check against known OEIS terms (needs $(PI1B))
test: all
	@test -f "$(PI1B)" || { echo "make test needs the 1B-digit text file: make test PI1B=/path/to/pi-1b.txt"; exit 1; }
	./pibloom  -p $(PI1B) -l 7 -n 10K -b 1M -o /tmp/_t7.txt > /dev/null
	./pisearch -p $(PI1B) -l 7 -n 10K -c /tmp/_t7.txt -o /tmp/_r7.txt | grep -q '8530614  at positions 4,167 and 4,601' && echo "a(7) OK"
	./pibloomt -p $(PI1B) -l 7 -n 10K -b 1M -o /tmp/_t7t.txt > /dev/null
	./pisearch -p $(PI1B) -l 7 -n 10K -c /tmp/_t7t.txt -o /tmp/_r7t.txt | grep -q '8530614  at positions 4,167 and 4,601' && echo "a(7) OK (threaded)"
	./pifind -p $(PI1B) -n 10K 8530614 | grep -q 'position 4,167' && echo "pifind OK"
	./piself $(PI1B) -n 100K | grep -q '16470 begins at position 16,470' && echo "piself OK"
	./piself $(PI1B) -n 20M -t 4 -c 64K -d -1,0,1,2,3,4,5 -r 0,1 -x 2,3 -m 100,1000 --pithy -o /tmp/_ps_fast.o > /dev/null
	./piself $(PI1B) -n 20M -t 2 --slow -d -1,0,1,2,3,4,5 -r 0,1 -x 2,3 -m 100,1000 --pithy -o /tmp/_ps_slow.o > /dev/null
	cmp -s /tmp/_ps_fast.o /tmp/_ps_slow.o && echo "piself threads + prefilter == --slow OK"
	rm -f /tmp/_ps_fast.o /tmp/_ps_slow.o
	./piself $(PI1B) -n 1M --records -t 3 -c 4K | grep -qx '    1, 25, 154, 1590, 17535, 763, 710101' && echo "piself records OK"
	./pitable -p $(PI1B) --last-prime 7 -t 4 -c 1M | grep -q 'TERM (A076130): a(7) = 135,224,164' && echo "pitable last-prime OK"
	./pitable -p $(PI1B) --last-string 6 -t 3 -c 64K | grep -q 'TERM (A036903): a(6) = 14,118,312' && echo "pitable last-string OK"
	./pitable -p $(PI1B) --nth 3 --levels 1000 -b /tmp/_nth3.b > /dev/null && grep -qx '1000 934' /tmp/_nth3.b && echo "pitable nth OK"
	./pitable -p $(PI1B) -n 50M --nth 7 -t 3 -c 64K --batch 1M -b /tmp/_nth7a.b > /dev/null
	./pitable -p $(PI1B) -n 50M --nth 7 --simple -b /tmp/_nth7b.b > /dev/null
	cmp -s /tmp/_nth7a.b /tmp/_nth7b.b && echo "pitable batches == --simple OK"
	rm -f /tmp/_nth3.b /tmp/_nth7a.b /tmp/_nth7b.b
	rm -rf /tmp/_pimatch && mkdir -p /tmp/_pimatch
	./pimatchscan -p $(PI1B) -n 100M -d /tmp/_pimatch -L 10 -k 9 -P 4 -t 2 -C 0 > /dev/null
	./pimatchsort -d /tmp/_pimatch -t 2 > /dev/null
	./pimatchverify -d /tmp/_pimatch -E 40 | grep -q 'n=10  4392366484  at 182,105 and 240,479' && echo "pimatch OK"
	rm -rf /tmp/_pimatch /tmp/_pimatch2 && mkdir -p /tmp/_pimatch /tmp/_pimatch2
	./pimatchscan -p $(PI1B) -n 100M -d /tmp/_pimatch,/tmp/_pimatch2 -L 10 -k 9 -P 4 -t 2 -C 0 -H 1/2 > /dev/null
	./pimatchsort -d /tmp/_pimatch -t 2 -D > /dev/null
	./pimatchverify -d /tmp/_pimatch -E 40 | grep -q 'n=10  4392366484  at 182,105 and 240,479' && echo "pimatch two-dir hash-pass OK"
	rm -rf /tmp/_pimatch /tmp/_pimatch2
	rm -rf /tmp/_follow && mkdir -p /tmp/_follow/all /tmp/_follow/src /tmp/_follow/out
	./ycdtool encode $(PI1B) /tmp/_follow/all -b 50M -n 300M -N "T" > /dev/null
	cp "/tmp/_follow/all/T - 0.ycd" "/tmp/_follow/all/T - 1.ycd" /tmp/_follow/src/
	( ./pimatchscan -p /tmp/_follow/src -d /tmp/_follow/out -L 10 -k 9 -P 4 -t 2 -C 0 -F -W 1 -I 1 > /tmp/_follow/log 2>&1 & echo $$! > /tmp/_follow/pid ); sleep 4; \
	  cp "/tmp/_follow/all/T - 2.ycd" "/tmp/_follow/all/T - 3.ycd" /tmp/_follow/src/; sleep 6; kill -USR1 `cat /tmp/_follow/pid`; sleep 3
	grep -q 'source grew from 100,000,000 to 200,000,000' /tmp/_follow/log && ./pimatchsort -d /tmp/_follow/out -t 2 > /dev/null && ./pimatchverify -d /tmp/_follow/out -E 40 | grep -q 'n=10  4392366484  at 182,105 and 240,479' && echo "pimatchscan follow mode OK"
	rm -rf /tmp/_follow
	./ycd_test /tmp | grep -q 'all passed' && echo "ycd library OK"
	rm -rf /tmp/_ycd && mkdir -p /tmp/_ycd
	./ycdtool encode $(PI1B) /tmp/_ycd -b 3000007 -n 10M -N "Pi - Dec - Test" > /dev/null
	./pifind -p /tmp/_ycd 4392366484 | grep -q 'position 182,105' && ./ycdtool dump /tmp/_ycd 182105 10 | grep -q '4392366484' && echo "ycdtool <-> pifind OK"
	rm -rf /tmp/_ycd

clean:
	rm -f pibloom pibloomt pisearch pifind piself pitable pimatchscan pimatchsort pimatchverify ycdtool ycd_test
.PHONY: all test clean
