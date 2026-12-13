#!/bin/sh
cd /Users/jbs/src/math/A051759
for n in 12 13 14 15; do ./run.sh $n 2 $((2*n-1)) 140; ./run.sh $n 2 $((2*n-2)) 140; done
