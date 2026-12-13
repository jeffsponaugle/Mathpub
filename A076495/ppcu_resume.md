# Resuming the A374270(11) `ppcu` pieces stopped for A076495

On 2026-11-30, as you asked, I stopped the `s11work.sh` worker and the `ppcu` job on each
DGX Spark to free the GPUs for the A076495 brute force.

| host | piece | progress | checkpoint | work lost |
|---|---|---|---|---|
| atom1 (10.1.30.36) | s11_3e31_3.2e31 | 74.5% | `~/ppcu/runs/s11_3e31_3.2e31.ckpt`, written 20:03:40 PST | none (stopped 7 s after the checkpoint) |
| atom2 (10.1.30.37) | s11_3.2e31_3.4e31 | 76.8% | `~/ppcu/runs/s11_3.2e31_3.4e31.ckpt`, written 19:59:27 PST | ~1.5 min (stopped 20:00:44) |

Both workers ran with `S11_LOCAL=1`. Their claim directories are still in
`~/pp/claims/`, so a restarted worker would skip these pieces. To resume, remove the
claim and start the worker again (`ppcu` resumes from the checkpoint because the
arguments are the same):

atom1:

    cd ~/ppcu && rm -rf ~/pp/claims/s11_3e31_3.2e31 && S11_LOCAL=1 nohup ./s11work.sh atom1 - ./ppcu -a 6 -d 0 > /dev/null 2>&1 < /dev/null &

atom2:

    cd ~/ppcu && rm -rf ~/pp/claims/s11_3.2e31_3.4e31 && S11_LOCAL=1 nohup ./s11work.sh atom2 - ./ppcu -a 6 -d 0 > /dev/null 2>&1 < /dev/null &

(The original workers were started with WAITPAT `^/bin/bash ./restart_c1x.sh`; `-`
means "don't wait".) Start them only after the A076495 workers have finished. Check
with `ps -eo args | grep [b]fworker`, or create `~/A076495/runs/bf/STOP` to make them
stop after their current chunk.
