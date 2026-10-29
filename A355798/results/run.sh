#!/bin/bash
# A355798 verification + table run on orin1 (started 2026-10-28)
cd ~/src/math/A355798
echo "start $(date)"
./a355798 -c 41 300 > check_41_300.txt 2> check_41_300.log; echo "check 41..300 rc=$? $(date)"
./a355798 1 1000 > table_1_1000.txt 2> table_1_1000.log; echo "table 1..1000 rc=$? $(date)"
for n in 360 420 480 504 512 600 720 840; do
  ./a355798 -c $n >> check_spot.txt 2>> check_spot.log; echo "spot $n rc=$? $(date)"
done
echo "all done $(date)"
