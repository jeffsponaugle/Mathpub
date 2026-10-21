#!/usr/bin/env python3
"""Moves part of one machine's unfinished task list to others' phase-2 lists.

Usage: rebalance.py tasks_SRC.txt SRC.ckpt KEEP block name=weight ...

Reads SRC's task list (ranges, in processing order) and its checkpoint, keeps the first
KEEP unfinished tasks for SRC (rewriting tasks_SRC.txt), and deals the rest out in blocks,
weighted, to tasks_<name>2.txt files.

Inputs:  SRC's task list and checkpoint; KEEP, how many unfinished tasks SRC keeps; the
         block size; name=weight pairs for the machines that take over the rest.
Output:  tasks_SRC.txt is overwritten with SRC's reduced list (in its original order);
         tasks_<name>2.txt is written for each receiving machine, in ascending task order.
         Counts are printed.
Use:     stop SRC's perft first, so no task finishes between reading the checkpoint and
         restarting SRC on the new list. Keep a copy of the old lists (they were kept in
         runs/).
Failure modes: running it twice on the same files compounds the split, because the source
         list is rewritten in place. A truncated final checkpoint line still yields its
         index if the cut falls after it; a cut inside the index marks the wrong task as
         done, and the final --merge reports the never-computed task. Weights as in
         assign.py.
"""
import sys

src, ckpt, keep, block = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
weights = {k: float(v) for k, v in (a.split("=") for a in sys.argv[5:])}
done = {int(l.split()[0]) for l in open(ckpt) if not l.startswith("#")}
order = [i for line in open(src) for i in range(*map(int, line.split()))]
rest = [i for i in order if i not in done]


def ranges(ids):
    """Compresses a list of task indices into runs of consecutive indices.

    Input:  ids, task indices in any order (consecutive only where they ascend by 1).
    Returns: a list of (first, last + 1) pairs covering ids in their given order; an empty
            list for empty input.
    """
    out, start = [], None
    for k, i in enumerate(ids):
        if start is None:
            start = i
        if k + 1 == len(ids) or ids[k + 1] != i + 1:
            out.append((start, i + 1))
            start = None
    return out


def write(name, ids):
    """Writes ids as a perft --tasks file ("first last+1" per line) and prints its size.

    Overwrites the file. Raises OSError if it cannot be written.
    """
    with open(name, "w") as fh:
        fh.writelines(f"{a} {b}\n" for a, b in ranges(ids))
    print(f"{name}: {len(ids)} tasks")


write(src, rest[:keep])
load = dict.fromkeys(weights, 0)
share = {m: [] for m in weights}
for s in range(keep, len(rest), block):
    chunk = rest[s:s + block]
    m = min(weights, key=lambda m: (load[m] + len(chunk)) / weights[m])
    load[m] += len(chunk)
    share[m] += chunk
for m in weights:
    write(f"tasks_{m}2.txt", sorted(share[m]))
print(f"done before: {len(done & set(order))}, remaining: {len(rest)}")
