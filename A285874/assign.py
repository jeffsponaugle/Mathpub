#!/usr/bin/env python3
"""Splits the remaining tasks of one distributed run among machines.

Usage: assign.py N done.ckpt[,more.ckpt] block name=weight [name=weight ...]

Tasks already present in the given checkpoints are skipped. The rest are cut into blocks
of consecutive tasks (neighbours share many positions, so a block keeps one machine's hash
table useful) and dealt out greedily in proportion to the weights, which interleaves the
blocks so each machine gets a similar mix of cheap and expensive positions. Writes
tasks_<name>.txt files ("first last+1" per line) for perft --tasks.

Inputs:  N, the run's task count (the "unique positions" in perft's "split ply" line);
         checkpoint files whose tasks are already done (header lines starting with "#"
         are skipped, and the first field of every other line is a task index); the block
         size; one name=weight pair per machine, weight proportional to its speed.
Output:  tasks_<name>.txt for every machine (overwritten), and a summary on stdout.
Failure modes: a weight of 0 divides by zero, and a malformed weight raises ValueError. A
         checkpoint is not checked against the run (its header is ignored), so one from a
         different run marks the wrong tasks as done; the final --merge then reports the
         tasks that were never computed. An empty line in a checkpoint raises IndexError.
         Each machine works through its blocks in list order, and tasks late in the list
         cost about 3x more than early ones, so a machine's early task rate overstates its
         average. Weights taken from early rates were therefore off, and rebalance.py
         corrected the lists later (see README.md).
"""
import sys

n, ckpts, block = int(sys.argv[1]), sys.argv[2], int(sys.argv[3])
weights = {k: float(v) for k, v in (a.split("=") for a in sys.argv[4:])}
done = set()
for f in filter(None, ckpts.split(",")):
    with open(f) as fh:
        done.update(int(line.split()[0]) for line in fh if not line.startswith("#"))
load = dict.fromkeys(weights, 0)
ranges = {m: [] for m in weights}
for start in range(0, n, block):
    todo = [i for i in range(start, min(n, start + block)) if i not in done]
    if not todo:
        continue
    # Give the block to the machine that would then have the smallest load per unit weight.
    m = min(weights, key=lambda m: (load[m] + len(todo)) / weights[m])
    load[m] += len(todo)
    # Turn the block's remaining tasks into runs of consecutive indices, (first, last + 1);
    # the trailing None closes the final run.
    run_start = prev = todo[0]
    for i in todo[1:] + [None]:
        if i != prev + 1 if i is not None else True:
            ranges[m].append((run_start, prev + 1))
            run_start = i
        prev = i if i is not None else prev
for m, rs in ranges.items():
    with open(f"tasks_{m}.txt", "w") as fh:
        fh.writelines(f"{a} {b}\n" for a, b in rs)
    print(f"{m}: {load[m]} tasks in {len(rs)} ranges")
print(f"already done: {len(done)}, total: {n}")
