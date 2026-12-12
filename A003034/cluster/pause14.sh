#!/bin/sh
# pause14.sh -- run on a VM, in verify/: keep the level-14 jobs of this machine stopped
# (SIGSTOP) while the second run of level 13 is working here, and let them continue
# (SIGCONT) when it has ended: when no "./a003034_verify2 21 13 ... -lexmax" process has
# been seen for three minutes, or after 40 hours at the latest.
#
# Why this is needed: all jobs started from one ssh session form one systemd scope, and
# the kernel divides the CPU evenly between scopes.  Nice values only order the jobs
# inside a scope, so a level-14 job at nice 19 still takes as much CPU as a job of
# another session at nice 0.  A stopped job loses nothing: it continues where it was, and
# its runner waits for it and starts nothing new.  (The time in the first line of its
# report then includes the pause.)
#
#   start:         (nohup ./pause14.sh > pause14.log 2>&1 < /dev/null &)
#   undo by hand:  pkill -f pause14.sh; pkill -CONT -f "^\./a003034_verify2 21 14 "
cd "$(dirname "$0")" || exit 1
end=$(( $(date +%s) + 40 * 3600 ))
idle=0
echo "$(date -u) keeping the level-14 jobs stopped while the second run of level 13 works"
while [ $idle -lt 3 ] && [ "$(date +%s)" -lt "$end" ]; do
    pkill -STOP -f "^\./a003034_verify2 21 14 "      # also catches a job started since the last look
    sleep 60
    if pgrep -f "^\./a003034_verify2 21 13 .*-lexmax" > /dev/null; then idle=0; else idle=$((idle + 1)); fi
done
pkill -CONT -f "^\./a003034_verify2 21 14 "
echo "$(date -u) level-14 jobs continue"
