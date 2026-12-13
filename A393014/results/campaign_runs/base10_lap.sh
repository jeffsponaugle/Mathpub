#!/bin/bash
# laptop overnight chain (short parts only): after the running (10,13) L=45 parts, (10,13) L=46 parts, then (10,11) L=52 parts
cd "$(dirname "$0")/.."
until grep -qE "QUEUE DONE|ABANDONED" results/b13L45lap.progress 2>/dev/null; do sleep 30; done
[ -e results/b13L45lap.stop ] || [ -e results/base10_lap.stop ] || tools/runq.sh 10,13 46 64 b13L46lap ./dbpal --mem 24
[ -e results/b13L46lap.stop ] || [ -e results/base10_lap.stop ] || tools/runq.sh 10,11 52 64 b11L52Xlap ./dbpal4 --mem 24
