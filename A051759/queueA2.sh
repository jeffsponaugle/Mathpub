#!/bin/sh
cd /Users/jbs/src/math/A051759
./run.sh 16 2 31 140
./run.sh 16 2 30 280
NOSYM=1 ./q3g_new 14 2 26 >> crosscheck.txt
./run.sh 17 2 33 140
./run.sh 17 2 32 560
