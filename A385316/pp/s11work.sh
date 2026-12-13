#!/bin/bash
# A374270(11) piece worker.  The pieces (s11_pieces.txt: "lo hi" per line, increasing) are claimed on mathx
# (mkdir ~/pp/claims/<piece> is atomic) and run here; results go to runs/ here and to mathx:~/pp/runs/ (which
# make_submission.py --fetch reads).  A piece with a 2-way value is reported in mathx:~/pp/runs/s11_FOUND
# ("piece value" lines); after that no worker starts a piece above the smallest reported value (the pieces
# below it still run, so the smallest 2-way value is certain once they are done).  A failed piece is retried
# (ppcu resumes from its checkpoint); after 3 failures its claim is released and the worker stops.
# usage (in the directory holding BIN, runs/ and s11_pieces.txt):
#   s11work.sh TAG WAITPAT BIN OPTS...   WAITPAT: first wait until no process matches it ("-": no wait)
#   stop after the current piece: touch STOP (in that directory)
# The atoms cannot ssh to mathx: they run with S11_LOCAL=1 and their own piece lists (claimed on mathx from
# the laptop beforehand, so the mathx workers skip them); make_submission.py --fetch pulls their ~/pp/runs.
COORD=jbs@10.1.30.41
tag=$1; waitpat=$2; bin=$3; shift 3
log=work_$tag.log
if [ "$waitpat" != "-" ]; then while pgrep -f "$waitpat" > /dev/null; do sleep 60; done; fi
lc=0; hostname -I 2>/dev/null | tr ' ' '\n' | grep -qx 10.1.30.41 && lc=1
[ -n "$S11_LOCAL" ] && lc=1          # S11_LOCAL=1: claims, results and s11_FOUND in ~/pp on this machine
oc() { if [ $lc = 1 ]; then bash -c "$1"; else ssh -n -o ConnectTimeout=30 -o BatchMode=yes $COORD "$1"; fi; }
mkdir -p runs
echo "$(date -u) $tag: worker start ($bin $*)" >> $log
while read lo hi; do
  [ -z "$lo" ] && continue
  name=s11_${lo}_${hi}
  if [ -e STOP ]; then echo "$(date -u) $tag: STOP file, exiting" >> $log; exit 0; fi
  minv=$(oc "awk '{print \$2}' ~/pp/runs/s11_FOUND 2>/dev/null | sort -g | head -n 1")
  if [ -n "$minv" ] && awk -v a="$lo" -v b="$minv" 'BEGIN { exit !(a + 0 > b + 0) }'; then
    echo "$(date -u) $tag: 2-way value $minv is below $lo: done" >> $log; exit 0
  fi
  if oc "test -f ~/pp/runs/$name.sum"; then       # done (by another worker or before): only report a 2-way value
    v=$(oc "awk '!/^#/ && \$1 == 2 { print \$3 }' ~/pp/runs/$name.sum")
    if [ -n "$v" ] && ! oc "grep -q '^$name ' ~/pp/runs/s11_FOUND 2> /dev/null"; then
      oc "echo '$name $v' >> ~/pp/runs/s11_FOUND"
      echo "$(date -u) $tag: 2-WAY VALUE $v in $name (finished earlier)" >> $log
    fi
    continue
  fi
  oc "mkdir -p ~/pp/claims ~/pp/runs && mkdir ~/pp/claims/$name 2> /dev/null && echo $tag > ~/pp/claims/$name/by" || continue
  echo "$(date -u) $tag: start $name" >> $log
  ok=0
  for try in 1 2 3; do
    if "$bin" 11 11 $lo $hi "$@" -l 2 -o runs/$name 2>> runs/$name.log < /dev/null; then ok=1; break; fi
    echo "$(date -u) $tag: $name attempt $try failed" >> $log; sleep 60
  done
  if [ $ok = 0 ]; then
    oc "rm -rf ~/pp/claims/$name"; echo "$(date -u) $tag: FAILED $name (claim released), stopping" >> $log; exit 1
  fi
  if [ $lc = 1 ]; then
    [ "$(cd runs && pwd)" = "$HOME/pp/runs" ] || cp runs/$name.sum runs/$name.list runs/$name.log ~/pp/runs/
  else
    scp -q runs/$name.sum runs/$name.list runs/$name.log $COORD:~/pp/runs/ || { echo "$(date -u) $tag: copy of $name failed" >> $log; exit 1; }
  fi
  if awk '!/^#/ && $1 == 2 { f = 1 } END { exit !f }' runs/$name.sum; then
    v=$(awk '!/^#/ && $1 == 2 { print $3 }' runs/$name.sum)
    oc "echo '$name $v' >> ~/pp/runs/s11_FOUND"
    echo "$(date -u) $tag: 2-WAY VALUE $v in $name" >> $log
  fi
  echo "$(date -u) $tag: done $name" >> $log
done < s11_pieces.txt
echo "$(date -u) $tag: end of the piece list" >> $log
