#!/bin/bash
# Studio queue 1: a(5) second engine + extension runs.  Run from ~/A076495 with nohup.
set -u
cd "$(dirname "$0")/.."
mkdir -p runs/studio
R=runs/studio
T=24
log() { echo "$(date '+%F %T') $*" >> $R/queue1.log; }
run() {  # name, command...
  local name=$1; shift
  if [ -s "$R/$name.txt" ] && grep -q '^# ' "$R/$name.txt"; then log "skip $name (done)"; return; fi
  log "start $name: $*"
  "$@" > "$R/$name.txt.part" 2> "$R/$name.err" && mv "$R/$name.txt.part" "$R/$name.txt"
  log "end   $name: exit $? $(tail -1 $R/$name.err)"
}
# 1. squares: brute force over m <= 1e10 vs DFS, residues 1..1000, x <= 1e20
run sqsieve_1e20_c1000 ./bin/a5 sqsieve --N 1e20 --cmax 1000 --threads $T
run sqdfs_1e20_c1000   ./bin/a5 sqdfs   --N 1e20 --cmax 1000 --threads $T
# 2. odd-case engine at scale: kdfs K=3 (all x) vs brute force with floor(sigma/x)=3, x <= 1e12
run bf_k3_1e12   ./bin/bfsieve --hi 1e12 --nmax 1000 --filter-k 3 --threads $T
run kdfs_k3_1e12 ./bin/a5 kdfs --N 1e12 --K 3 --cmax 1000 --stats --threads $T
# 3. a(5) to 1e28
run sq5_1e28   ./bin/a5 sqdfs --N 1e28 --cmin 5 --cmax 5 --threads $T
run k3odd_1e28 ./bin/a5 kdfs --N 1e28 --K 3 --odd --cmin 5 --cmax 5 --threads $T
# 4. extension: every x <= 2^60, n <= 10000
run lpf_2p60_n1e4 ./bin/lpf --N 1152921504606846976 --nmax 10000 --threads $T
log "queue1 finished"
