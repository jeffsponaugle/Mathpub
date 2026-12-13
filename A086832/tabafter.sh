#!/bin/bash
# usage: tabafter.sh PART KMIN KMAX D -- wait for the running width 35-36 driver, then run another part
cd "$(dirname "$0")"
while pgrep -f "[t]able.py run 74 --kmin 35 --kmax 36" > /dev/null; do sleep 30; done
exec ./tabrun.sh "$@"
