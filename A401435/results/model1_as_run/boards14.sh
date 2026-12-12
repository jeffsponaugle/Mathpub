#!/bin/bash
# full-width classes of the n = 14 matrix against boards of 14 columns and 1..7 rows, both orientations
cd ~/src/math/A401435/dev || exit 1
export MALLOC_MMAP_THRESHOLD_=65536 MALLOC_MMAP_MAX_=4000000
for k in 1 2 3 4 5 6 7; do
  ./a401435 -t 96 -m 60 14 $k | head -1
  ./a401435 -t 96 -m 60 $k 14 | head -1
done
for k in 1 2 3; do
  ./a401435 -t 96 -b 14 $k | head -1
  ./a401435 -t 96 -b $k 14 | head -1
done
echo "# done $(date -u +%Y-%m-%dT%H:%M:%SZ)"
