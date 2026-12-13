# Compare per-slice solutions and node counts: Sage (fastcheck.sage jobs) vs C (sle) outputs.
import sys, glob
def U(s): return 10**int(s[3:]) if s.startswith('10^') else int(s)
def parse_sage(files):
    R = {}
    for f in files:
        sols = []
        for l in open(f):
            w = l.split()
            if not w: continue
            if w[0] == 'SOL': sols.append(int(w[2]))
            elif w[0] == 'JOB':
                key = (int(w[1]), int(w[2]), U(w[3]), int(w[4]), int(w[5]))
                R[key] = (sorted(sols), int(w[w.index('nodes') + 1])); sols = []
    return R
def parse_c(f):
    R = {}; sols = []; key = None
    for l in open(f):
        w = l.split()
        if not w: continue
        if w[0] == 'SOL': sols.append(int(w[2]))
        elif w[0] == 'JOB': key = (int(w[1]), int(w[2]), int(w[3]), int(w[4]), int(w[5]))
        elif w[0] == 'STAT': R[key] = (sorted(sols), int(w[2])); sols = []
        elif w[0] == 'DIED': sols = []
    return R
S = parse_sage(sys.argv[1].split(','))
for cf in sys.argv[2:]:
    C = parse_c(cf)
    same = diffsol = diffnodes = 0; nsol = 0
    skipped = 0
    for key, (cs, cn) in C.items():
        if key not in S: skipped += 1; continue
        ss, sn = S[key]
        if cs != ss: diffsol += 1; print('SOLUTIONS DIFFER', key, 'sage', ss, 'C', cs)
        elif sn and cn != sn: diffnodes += 1; print('NODES DIFFER', key, 'sage', sn, 'C', cn)
        else: same += 1
        nsol += len(ss)
    print(f'{cf}: {len(C) - skipped} slices compared with Sage: {same} identical, {diffsol} with different solutions, {diffnodes} with different node counts; {nsol} solutions; {skipped} not run in Sage, {len(S) - len(C) + skipped} not run in C')
