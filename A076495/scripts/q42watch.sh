#!/bin/bash
# Status of the a(5) to 10^42 run (shared queue a5_1e42 on atom2).  Exit 0 when it needs attention:
# all jobs done, a job failed, or no worker left running while jobs remain.  "-v" prints details.
V=${1:-}
O="-n -o BatchMode=yes -o ConnectTimeout=20"
st=$(ssh $O jbs@10.1.30.37 'Q=~/maxale/q/a5_1e42; echo $(ls $Q/jobs | wc -l) $(ls $Q/done | wc -l) $(cat $Q/failed 2> /dev/null | wc -l) $(cat $Q/done/*.out 2> /dev/null | grep -c "^SOL")') || exit 1
set -- $st; total=$1; done_=$2; failed=$3; sols=$4
alive=0
for h in jbs@10.1.30.37 jbs@10.1.30.36 jeffsponauglejbs@10.1.10.6; do
  n=$(ssh $O $h 'ps -Ao args= | grep -c "^/bin/bash .*maxale/[q]worker.sh a5_1e42\|^/bin/bash .*maxale/[a]fter.sh .*qworker.sh a5_1e42"') && alive=$(( alive + n ))
done
if [ "$V" = -v ] || [ "$done_" -ge "$total" ] || [ "$failed" -gt 0 ] || [ "$sols" -gt 0 ] || [ "$alive" -eq 0 ]; then
  echo "$(date '+%F %T') a5_1e42: $done_/$total jobs done, $failed failed, $sols solutions, $alive workers running"
  ssh $O jbs@10.1.30.37 '~/maxale/qstat.sh a5_1e42; cat ~/maxale/q/a5_1e42/failed 2> /dev/null; grep -h "^SOL" ~/maxale/q/a5_1e42/done/*.out 2> /dev/null | head'
  for h in jbs@10.1.30.37 jbs@10.1.30.36 jeffsponauglejbs@10.1.10.6; do ssh $O $h 'tail -2 ~/maxale/qrun/a5_1e42/worker.log 2> /dev/null'; done
  [ "$V" = -v ] && exit 1 || exit 0
fi
exit 1
