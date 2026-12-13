#!/bin/bash
# Resume the paused settle_9822 Sage job on atom1 (pgid 410450, stopped with SIGSTOP on
# 2026-12-02 07:10) once atom1's a(5) queue worker (qworker.sh a5_1e42, pid 461365) exits.
while kill -0 461365 2> /dev/null; do sleep 60; done
kill -CONT -- -410450
echo "$(date '+%F %T') atom1 qworker a5_1e42 exited; settle_9822 sage job (pgid 410450) resumed with SIGCONT" >> ~/maxale/slices.log
