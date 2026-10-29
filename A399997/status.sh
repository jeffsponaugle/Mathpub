#!/bin/sh
# Progress of the A399997 runs on the two Sparks (last status line of each process),
# and, with "merge PREFIX", a combined summary of the logs PREFIX*.log from both hosts.
#   ./status.sh                 status lines of every *.err in ~/A399997 on atom1/atom2
#   ./status.sh merge n17_K19   copy n17_K19*.log from both Sparks here and run summary
HOSTS="jbs@10.1.30.36 jbs@10.1.30.37"
if [ "$1" = merge ]; then
    for h in $HOSTS; do scp -q "$h:A399997/$2*.log" . ; done
    ./a399997 summary "$2"*.log | tail -n 12
    exit 0
fi
for h in $HOSTS; do
    ssh -o BatchMode=yes -o ConnectTimeout=5 "$h" '
        echo "== $(hostname)  $(date +%H:%M)"
        cd ~/A399997 || exit
        for f in $(ls -t *.err 2>/dev/null | head -6); do echo "$f: $(tail -n 1 "$f")"; done
        ps -eo etime,args | grep "[a]399997" | sed "s/^/  running /"'
done
