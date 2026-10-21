#!/bin/sh
# 1. Independent check of A330309 a(13) = 27296327887957: rescan from 0 with the scalar
#    p^p kernel, a chunk size and thread count different from the main run on jeff-model2.
# 2. Sums of p, p^2, p^3 only, seeded by Lucy-Hedgehog at 10^14, upward (resumable).
cd "$(dirname "$0")"
./a330308 scan 27296327887957 -K scalar -c 98765432 -t 44 -r 12 > verify_a330309_13_scalar.txt 2> verify_a330309_13_scalar.log
echo "verify exit $? $(date)" >> run.log
./a330308 scan 1e14 1e16 -P 0 -L -S s123.state -i 300 -r 13 > scan_s123_1e14.txt 2> scan_s123_1e14.log
echo "s123 exit $? $(date)" >> run.log
