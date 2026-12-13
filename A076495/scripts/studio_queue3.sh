#!/bin/bash
# Studio queue 3 (after queue 2): a(5) further.
set -u
cd "$(dirname "$0")/.."
R=runs/studio
T=24
log() { echo "$(date '+%F %T') $*" >> $R/queue3.log; }
while pgrep -f "[s]tudio_queue[12].sh" > /dev/null; do sleep 30; done
run() {
  local name=$1; shift
  if [ -s "$R/$name.txt" ] && grep -q '^# ' "$R/$name.txt"; then log "skip $name (done)"; return; fi
  log "start $name: $*"
  "$@" > "$R/$name.txt.part" 2> "$R/$name.err" && mv "$R/$name.txt.part" "$R/$name.txt"
  log "end   $name: exit $? $(tail -1 $R/$name.err)"
}
# squares to 1e32 (the odd case below goes to 1e31)
run sq5_1e32   ./bin/a5 sqdfs --N 1e32 --cmin 5 --cmax 5 --threads $T
# odd case to 1e31, split into 24 parts over the Studio and both Sparks (scripts/k3work.sh;
# this machine's parts are listed in runs/k3/todo.studio)
log "start k3work studio 1e31"
./scripts/k3work.sh studio 1e31 24 $T
log "end   k3work studio: $(tail -1 runs/k3/work.studio.log)"
# then the odd case to 1e32 (48 parts; this machine's in runs/k3/todo.studio_32)
log "start k3work studio_32 1e32"
./scripts/k3work.sh studio_32 1e32 48 $T
log "end   k3work studio_32: $(tail -1 runs/k3/work.studio_32.log)"
# squares, second engine to 1e24: brute force over every m <= 1e12 vs the DFS, residues <= 1000
run sqdfs_1e24_c1000   ./bin/a5 sqdfs   --N 1e24 --cmax 1000 --threads $T
run sqsieve_1e24_c1000 ./bin/a5 sqsieve --N 1e24 --cmax 1000 --threads $T
log "queue3 finished"
