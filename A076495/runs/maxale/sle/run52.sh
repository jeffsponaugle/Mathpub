#!/bin/bash
# a(5) to 10^52 with the current sle (sle-mac6 = maxale/c/sle.c as of 2026-12-02 18:12):
# odd x of sigma(x) = 3x + 5 in exact mode (-X, fastest there), then every other slice in default mode.
cd ~/sle
echo "start $(date)"
/usr/bin/time -p ./sle-mac6 -t 18 -X k3odd_1e52.jobs > k3odd_1e52.out 2> k3odd_1e52.err
echo "odd done $(date)"
/usr/bin/time -p ./sle-mac6 -t 18 rest_1e52.jobs > rest_1e52.out 2> rest_1e52.err
echo "rest done $(date)"
echo done > run52.done
