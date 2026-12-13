#!/bin/bash
# A374270(11): continues chain3.sh with pp3 (results identical to pp2; pruned A list, scans stop at the
# largest valid A sum).  Waits for chain3's running pp2 piece, then does the remaining pieces of 0..3e31
# (skips pieces with a .sum, checks every piece for a 2-way value).  Stop: pkill -f chain4.sh; pkill -f "pp3 11 11"
cd ~/pp
while pgrep -f '^./pp2 11 11' > /dev/null; do sleep 60; done
B="0 1e29 3e29 1e30 2e30 3e30 4e30 5e30 6e30 7e30 8e30 9e30 1e31 1.2e31 1.4e31 1.6e31 1.8e31 2e31 2.2e31 2.4e31 2.6e31 2.8e31 3e31"
set -- $B
while [ $# -ge 2 ]; do
  lo=$1; hi=$2; shift
  name=s11_${lo}_${hi}
  if [ ! -f runs/$name.sum ]; then
    nice -n 5 ./pp3 11 11 $lo $hi -t 60 -c 1920 -a 6 -l 2 -w 24 -m 1 -o runs/$name 2>> runs/$name.log || exit 1
  fi
  awk '!/^#/ && $1 == 2 { f = 1 } END { exit !f }' runs/$name.sum && { echo "2-way value in $name" > runs/s11_FOUND; exit 0; }
done
echo "no 2-way value below 3e31" > runs/s11_DONE
