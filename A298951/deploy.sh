#!/bin/bash
# deploy.sh HOST... -- copy wief.c + Makefile to ~/A298951 on each host and build there.
#   TEST=1 also runs `make test`;  BENCH=1 also measures all-core throughput near 5e14.
cd "$(dirname "$0")"
SSHO=(-o BatchMode=yes -o ConnectTimeout=10)
for h in "$@"; do
  (
    ssh "${SSHO[@]}" "$h" 'mkdir -p ~/A298951/runs' &&
    scp -q "${SSHO[@]}" wief.c Makefile "$h":A298951/ &&
    ssh "${SSHO[@]}" "$h" "cd ~/A298951 && export PATH=/opt/homebrew/bin:\$PATH && make -s 2>&1 | grep -v '^cc\|^gcc' | tail -3
      if [ '$TEST' = 1 ]; then make test 2>&1 | tail -3; fi
      if [ '$BENCH' = 1 ]; then N=\$(getconf _NPROCESSORS_ONLN); rm -f /tmp/wief_thr.log
        ./wief -t \$N -u 5e8 -o /tmp/wief_thr.log 500000000000000 500040000000000 >/dev/null && tail -1 /tmp/wief_thr.log
        ./wief -B 500000000000000; fi" 2>&1 | sed "s/^/[$h] /"
  ) &
done
wait
