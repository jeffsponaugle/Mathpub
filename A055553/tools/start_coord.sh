#!/bin/sh
# Start (or restart) the coordinator in the background.
#   tools/start_coord.sh RUNDIR NBLOCKS [PORT]
set -e
RUN=$1; NB=$2; PORT=${3:-8025}
ROOT=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$RUN"; cd "$RUN"
setsid nohup python3 -u "$ROOT/tools/coord.py" --units units.bin --dir state --port "$PORT" --nblocks "$NB" --ttl 86400 > coord.log 2>&1 < /dev/null &
echo "coordinator started in $RUN on port $PORT (status: curl -s http://localhost:$PORT/status)"
