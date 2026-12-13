#!/bin/zsh
# usage: bench.sh LO NWIN "label:ENV=..." ...   (pauses the laptop CPU job while running)
LO=$1; NW=$2; shift 2
HI=$(python3 -c "print($LO + $NW * 2**42)")
L2PID=$(pgrep -f "p3s3 300000000000000000")
[ -n "$L2PID" ] && kill -STOP $L2PID
P3G_UNIT=512 ./p3g $LO $(python3 -c "print($LO + 8 * 2**42)") -w 42 -v 26 -r 4 -o /tmp/p3g_warm -s 1 > /dev/null 2>&1; rm -f /tmp/p3g_warm.*
for cfg in "$@"; do
  label=${cfg%%:*}; envs=${cfg#*:}
  for rep in 1 2; do
    rm -f bt.win bt.rec
    echo -n "$label #$rep: "; env ${=envs} ./p3g $LO $HI -w 42 -v 26 -r 4 -o bt -s 1 -p 2>&1 | grep -E "profile|error"
  done
done
[ -n "$L2PID" ] && kill -CONT $L2PID
