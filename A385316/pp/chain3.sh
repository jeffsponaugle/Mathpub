#!/bin/bash
# pp2 (MSD sort, windows of 2^24 totals) on the mathx CPU (60 of 64 threads, nice 5): A374270(11) = smallest sum of 11 distinct 11th powers of
# primes in exactly 2 ways.  Pieces of ~4 h to ~1 day in increasing order from 0; stops after the first piece
# that contains a value with exactly 2 representations (its smallest such value is then a(11)).  Resumable
# per piece: a piece is done when runs/<name>.sum exists (an interrupted piece restarts from its beginning).
# Above ~3e31 the 6-prime A list no longer fits comfortably in memory (pp2 would need restructuring).
cd ~/pp
B="0 1e29 3e29 1e30 2e30 3e30 4e30 5e30 6e30 7e30 8e30 9e30 1e31 1.2e31 1.4e31 1.6e31 1.8e31 2e31 2.2e31 2.4e31 2.6e31 2.8e31 3e31"
set -- $B
while [ $# -ge 2 ]; do
  lo=$1; hi=$2; shift
  name=s11_${lo}_${hi}
  if [ ! -f runs/$name.sum ]; then
    nice -n 5 ./pp2 11 11 $lo $hi -t 60 -c 1920 -a 6 -l 2 -w 24 -m 1 -o runs/$name 2>> runs/$name.log || exit 1
  fi
  awk '!/^#/ && $1 == 2 { f = 1 } END { exit !f }' runs/$name.sum && { echo "2-way value in $name" > runs/s11_FOUND; exit 0; }
done
echo "no 2-way value below 3e31" > runs/s11_DONE
