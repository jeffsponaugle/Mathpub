#!/bin/sh
# status.sh -- one screen of status for the three VMs (run on the Mac): finished jobs /
# queue length, the running jobs with their newest progress line, and failed jobs.
for h in 1 2 3; do
    echo "== jeff-model$h"
    ssh -o BatchMode=yes -o ConnectTimeout=20 "Jeff.Sponaugle@jeff-model${h}" '
        cd ~/src/math/A003034/verify 2>/dev/null || exit
        echo "$(date -u)   load $(cut -d" " -f1-3 /proc/loadavg)   runners: $(pgrep -x runq2.sh | wc -l)"
        echo "finished jobs: $(ls results/*.done 2>/dev/null | wc -l) of $(cat queue.txt queue13x.txt queue14.txt 2>/dev/null | grep -vc "^#") queued"
        [ -f queue13x.txt ] && echo "level 13, second run: $(ls results | grep -c "^n21_T13_lexmax.*\.done\$") of $(grep -vc "^#" queue13x.txt) parts of this machine finished"
        [ -f queue14.txt ] && echo "level 14: $(ls results | grep -c "^n21_T14_.*\.done\$") of $(grep -vc "^#" queue14.txt) parts of this machine finished"
        pgrep -f "^/bin/sh \./pause14\.sh" > /dev/null && echo "level-14 jobs are stopped here until the second run of level 13 ends (pause14.sh)"
        for e in results/*.err; do
            [ -f "${e%.err}.done" ] && continue
            case "$e" in *.failed.err) continue ;; esac
            echo "running ${e#results/}: $(tail -1 "$e" | cut -c1-90)"
        done
        for e in results/*.err; do
            case "$e" in *.failed.err) echo "FAILED: $e: $(grep "^exit\|FATAL" "$e" | tr "\n" " ")"; continue ;; esac
            [ -f "${e%.err}.done" ] || continue
            grep -q "^exit 0" "$e" || echo "FAILED: $e"
        done
    ' 2>/dev/null | grep -v -i -E "numpy|warning|increase_performance|gcloud topic|tcp_upload|^$"
done
