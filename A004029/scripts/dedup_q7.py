#!/usr/bin/env python3
"""Keep one construction per Q-class fingerprint (step 1 of dimension 7).

usage:  dedup_q7.py EXT_TSV OUT_TSV
EXT_TSV is the output of `extend1 -o` (path, |G|, fingerprint, has1d,
#classes).  Equal Q-classes always have equal fingerprints, so the kept
groups are pairwise distinct Q-classes.  The lexicographically first
construction of each fingerprint is kept.
OUT_TSV: representative, fingerprint, |G|, number of constructions sharing
the fingerprint.  Exits with an error on a malformed line (which would
indicate interleaved output from parallel writers).
"""
import sys
from collections import defaultdict

cons, order = defaultdict(list), {}
for l in open(sys.argv[1]):
    f = l.rstrip('\n').split('\t')
    if len(f) != 5:
        sys.exit(f'malformed line: {l!r}')
    cons[f[2]].append(f[0])
    order[f[2]] = f[1]
with open(sys.argv[2], 'w') as out:
    for h in sorted(cons):
        out.write(f'{sorted(cons[h])[0]}\t{h}\t{order[h]}\t{len(cons[h])}\n')
print(f'{sum(len(v) for v in cons.values())} constructions, {len(cons)} distinct Q-class fingerprints')
