#!/bin/sh
cd /Users/jbs/src/math/A051759
until [ $(grep -l orbits out11/*.txt 2>/dev/null | wc -l) -ge 560 ]; do sleep 60; done
cat out11/*.txt | awk '{for(i=1;i<=NF;i++){split($i,a,"=");if(a[1]=="orbits")o+=a[2]}; c++} END{printf "k=3 n=11 N=24 parts=%d/560 orbits=%d (q3s)\n",c,o}' >> results.txt
./run.sh 13 3 30 280
./run.sh 14 3 32 560
./run.sh 16 2 30 280
./run.sh 16 2 31 140
