#!/bin/bash
# Studio queue 2 (after queue 1): band-pruned searches for the extension, plus cross-checks.
set -u
cd "$(dirname "$0")/.."
R=runs/studio
T=24
log() { echo "$(date '+%F %T') $*" >> $R/queue2.log; }
while pgrep -f "[s]tudio_queue1.sh" > /dev/null; do sleep 30; done
run() {
  local name=$1; shift
  if [ -s "$R/$name.txt" ] && grep -q '^# ' "$R/$name.txt"; then log "skip $name (done)"; return; fi
  log "start $name: $*"
  "$@" > "$R/$name.txt.part" 2> "$R/$name.err" && mv "$R/$name.txt.part" "$R/$name.txt"
  log "end   $name: exit $? $(tail -1 $R/$name.err)"
}
# cross-check at 2^60 against the unpruned lpf run of queue 1:
#   lpf (all K) = lpfw --band (K >= 2) + bfsieve --filter-k 1 (K = 1, all x <= (n-1)^2 <= 1e8)
run bf_k1_1e8          ./bin/bfsieve --hi 1e8 --nmax 10000 --filter-k 1 --threads $T
run lpfw_band_2p60_n1e4 ./bin/lpfw --N 1152921504606846976 --nmax 10000 --band --threads $T
# extension: every x <= 2e20 with floor(sigma(x)/x) >= 2, n <= 10000 (covers a(1510) <= 1.476e20)
run lpfw_band_2e20_n1e4 ./bin/lpfw --N 2e20 --nmax 10000 --band --threads $T
log "queue2 finished"
