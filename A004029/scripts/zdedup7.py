#!/usr/bin/env python3
"""Certify that the Z-classes of each Q-class are pairwise non-conjugate.

Step 3 of the dimension-7 computation.  Input: a Z-fingerprint table
(`extend1 -z` output: path, |G|, fingerprint, ...), whose paths have the form
OUTDIR/<qid>/<zfile>.

Z-classes of one Q-class with different fingerprints are certainly distinct,
because the fingerprint is invariant under conjugation in GL_n(Z).  Inside
each group of equal fingerprints, every member is compared with CARAT's
Z_equiv against the representatives accepted so far.  It is accepted as a
new class only if Z_equiv answers "not conjugated" for all of them;
otherwise -- conjugate, error message, or time-out -- it is listed as a Z-class
to drop from the counts.  So the counts never rely on an unclear answer.

usage:  zdedup7.py ZFPTABLE DUPFILE [-j JOBS] [--limit SECONDS]
output: DUPFILE, one line "zfile  reason" per Z-class to drop; a summary
        line with the number of Z_equiv calls on stdout.
Z_equiv is taken from the project root (static build for other machines)
or from carat/bin.
"""
import argparse
import multiprocessing as mp
import os
import subprocess
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ZEQ = next(p for p in (os.path.join(ROOT, 'Z_equiv'), os.path.join(ROOT, 'carat', 'bin', 'Z_equiv'))
           if os.path.exists(p))


def zequiv(a, b, limit):
    """Run CARAT's Z_equiv on two group files.

    Returns 'distinct' ("not conjugated"), 'conjugate' (a conjugating matrix was
    printed), 'timeout', or 'unclear:<message>' for anything else (CARAT errors
    such as "matrix is singular").
    """
    try:
        r = subprocess.run([ZEQ, a, b], capture_output=True, text=True, timeout=limit)
    except subprocess.TimeoutExpired:
        return 'timeout'
    out = r.stdout
    if 'not conjugated' in out:
        return 'distinct'
    if 'conjugates the group' in out:
        return 'conjugate'
    return 'unclear:' + (out + r.stderr).strip().replace('\n', ' ')[:120]


def work(args):
    """Split one fingerprint group into certified classes (worker process).

    args = (members, limit): the group's files, sorted, and the time limit per
    Z_equiv call.  The first member is a representative; each further member is
    tested against all representatives so far.  Returns (drops, calls): the
    members to drop with their reasons, and the number of Z_equiv calls.
    """
    members, limit = args
    reps, drops, calls = [members[0]], [], 0
    for m in members[1:]:
        verdict = 'distinct'
        for r in reps:
            calls += 1
            v = zequiv(r, m, limit)
            if v != 'distinct':
                verdict = f'{v} with {os.path.basename(r)}'
                break
        if verdict == 'distinct':
            reps.append(m)
        else:
            drops.append((m, verdict))
    return drops, calls


def main():
    """Group the table by (Q-class, fingerprint), check every group with more than
    one member in parallel, and write the drop list.
    """
    ap = argparse.ArgumentParser()
    ap.add_argument('table')
    ap.add_argument('dupfile')
    ap.add_argument('-j', type=int, default=os.cpu_count())
    ap.add_argument('--limit', type=float, default=600)
    a = ap.parse_args()
    groups = defaultdict(list)
    for l in open(a.table):
        f = l.rstrip('\n').split('\t')
        if len(f) < 3:
            continue
        q = os.path.basename(os.path.dirname(f[0]))
        groups[(q, f[2])].append(f[0])
    todo = [(sorted(v), a.limit) for v in groups.values() if len(v) > 1]
    print(f'{sum(len(v) for v in groups.values())} Z-classes, {len(groups)} fingerprint groups, '
          f'{len(todo)} groups to check', flush=True)
    ndrop = ncalls = 0
    with mp.Pool(a.j) as pool, open(a.dupfile, 'w') as out:
        for drops, calls in pool.imap_unordered(work, todo, chunksize=16):
            ncalls += calls
            for m, why in drops:
                out.write(f'{os.path.basename(m)}\t{why}\n')
                ndrop += 1
    print(f'Z_equiv calls: {ncalls}; Z-classes to drop: {ndrop}', flush=True)


if __name__ == '__main__':
    main()
