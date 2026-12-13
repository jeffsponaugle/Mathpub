#!/bin/bash
# The 14 x 14 paths once more with mirror symmetry switched off (-nosym: each pattern is stored
# as it is, not together with its mirror image), on mathi; queued on 2026-11-14 behind the
# 13 x 13 run without pruning (tmux full13c, run_full_mathi.sh).  a(14) is the one new term not
# yet computed without the symmetry code.  The question "14 x 14: 136 moves or more?" must be
# answered no, as in the a(14) run.  The layers go to /fast (-cache, -lowmem): about 1.5 TB of
# files and 1.1 TB of memory, twice the run with symmetry; about 2.5 days on this machine.
# It starts only if the 13 x 13 run gave 106 and there is room.  Memory samples go to
# logs/mem_nosym14.log, the layer headers to logs/layerhdr_w14_nosym.txt.
#   bash run_nosym14_mathi.sh
cd ~/src/math/A003192
while tmux has-session -t =full13c 2>/dev/null; do sleep 60; done
echo "13 x 13 run over $(date -u): $(cat results/13x13_closed_full.txt 2>&1)"
grep -q "max = 106 " results/13x13_closed_full.txt || { echo "not 106: not starting"; exit 1; }
AVAIL=$(awk '/^MemAvailable/ {printf "%d", $2 / 1048576}' /proc/meminfo)
FREE=$(df -BG --output=avail /fast | tail -n 1 | tr -dc 0-9)
echo "available: $AVAIL GiB of memory, $FREE GiB on /fast"
[ "$AVAIL" -ge 1500 ] && [ "$FREE" -ge 2000 ] || { echo "too little room: not starting"; exit 1; }
D=/fast/a003192/w14_nosym
mkdir -p $D
( while sleep 60; do echo "$(date -u +%H:%M:%S) $(ps -o rss= -C uk14 | awk '{s += $1} END {printf "%.1f GiB", s / 1048576}')"; done ) > logs/mem_nosym14.log &
ML=$!
echo "start $(date -u)"
numactl --interleave=all ./uk14 14 14 open -nosym -T 136 -cache $D -lowmem > results/14x14_open_T136_nosym.txt 2> logs/14x14_open_T136_nosym.log
echo "exit code $?: $(cat results/14x14_open_T136_nosym.txt)"
kill $ML
python3 layerhdr.py $D > logs/layerhdr_w14_nosym.txt
cat logs/layerhdr_w14_nosym.txt
echo "largest memory sample of the solver: $(sort -k2 -n logs/mem_nosym14.log | tail -1)"
echo "end $(date -u)"
