#!/bin/sh
# Laptop side: lend all cores to the M5 coordinator whenever this machine is awake.
# Reconnects automatically after sleep / network loss.  Stop with: pkill -f run_worker.sh; pkill -f "a398436 -worker"
cd "$(dirname "$0")"
while true; do
  nice -n 10 ./a398436 -worker -via "ssh -o BatchMode=yes -o ServerAliveInterval=15 -o ServerAliveCountMax=3 jbs@10.1.1.212 nc 127.0.0.1 5599"
  sleep 20
done
