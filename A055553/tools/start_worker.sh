#!/bin/sh
# Start (or restart) a worker in the background.  It keeps running until every block is
# done or a file named STOP appears in the run directory.
#   tools/start_worker.sh RUNDIR COORD_URL E THREADS [engine extra args...]
#
# An additional worker on the same machine (it shares the GPUs and fills the gaps that one
# engine process leaves: start-up, CPU-bound stretches, the sequential tail of a block):
#   TAG=2 tools/start_worker.sh RUNDIR COORD_URL E THREADS
# It uses work$TAG/, worker$TAG.log and stops on STOP (whole machine) or STOP$TAG (only itself).
set -e
RUN=$1; COORD=$2; E=$3; T=$4; shift 4
ROOT=$(cd "$(dirname "$0")/.." && pwd)
TAG=${TAG:-}
mkdir -p "$RUN"; cd "$RUN"
if [ -z "$TAG" ]; then rm -f STOP; STOPS=STOP; MORE=""; else rm -f "STOP$TAG"; STOPS="STOP,STOP$TAG"; MORE="--no-release"; fi
EXTRA="-primecache $ROOT/primes.cache $*"
setsid nohup sh -c "while [ ! -f STOP ] && [ ! -f STOP$TAG ]; do python3 $ROOT/tools/worker.py --coord $COORD --exe $ROOT/src/carm_gpu --units units.bin -e $E -t $T --gpu --extra '$EXTRA' --work work$TAG --stopfile $STOPS $MORE && break; sleep 20; done" > "worker$TAG.log" 2>&1 < /dev/null &
echo "worker started in $RUN (log: $RUN/worker$TAG.log; stop with: touch $RUN/STOP${TAG:+ or $RUN/STOP$TAG})"
