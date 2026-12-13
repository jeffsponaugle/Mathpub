#!/usr/bin/env python3
"""Check the parts of a split `a5 kdfs` run (scripts/k3work.sh) and add them up.

usage: k3_collect.py N NPART [--units U] [--out OUT] FILE...
  FILE names look like k3odd_N_pIofK.txt; the .err file next to each one must end with
  "a5 kdfs: done in ...".
  1. Every part 0..NPART-1 is present exactly once, each with a5 kdfs header N, K=3, odd,
     part=i/NPART, and the same cmin/cmax.  Every part's rows c = cmin..cmax are present.
  2. The per-part unit counts (the "units=" line of each .err file) must fit one global
     unit list: a5 deals the units out in blocks of PCH = 64, block b to part b mod NPART.
     With --units U (the global count from an unsplit counting pass) the total must be U.
  3. Prints the totals of the counters, writes the merged rows (counts and hashes added,
     least x) to OUT if given, and exits 1 if any solution was found or a check failed.
"""
import argparse
import os
import re
import sys

PCH = 64


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('N')
    ap.add_argument('NPART', type=int)
    ap.add_argument('--units', type=int)
    ap.add_argument('--out')
    ap.add_argument('files', nargs='+')
    a = ap.parse_args()
    if 'e' in a.N.lower():  # 1e31 etc., exactly
        m, e = a.N.lower().split('e')
        N = int(m) * 10 ** int(e)
    else:
        N = int(a.N)
    K = a.NPART
    parts, units, rows, cminmax = {}, {}, {}, set()
    tot = {}
    for f in a.files:
        mm = re.search(r'_p(\d+)of(\d+)\.txt$', os.path.basename(f))
        if not mm or int(mm.group(2)) != K:
            sys.exit(f"{f}: not a part file of a {K}-part run")
        i = int(mm.group(1))
        if i in parts:
            sys.exit(f"part {i} given twice ({parts[i]}, {f})")
        parts[i] = f
        lines = open(f).read().splitlines()
        h = lines[0]
        kv = dict(re.findall(r'(\w+)=(\S+)', h))
        if not (h.startswith('# a5 kdfs ') and int(kv['N']) == N and kv['K'] == '3' and ' odd ' in h
                and kv['part'] == f'{i}/{K}'):
            sys.exit(f"{f}: header does not match N={N} K=3 odd part={i}/{K}: {h}")
        cminmax.add((int(kv['cmin']), int(kv['cmax'])))
        for k in ('nodes', 'direct', 'cand', 'ptests', 'found', 'fastq'):
            tot[k] = tot.get(k, 0) + int(kv[k])
        tot['seconds'] = tot.get('seconds', 0.0) + float(kv['seconds'])
        got = set()
        for line in lines[1:]:
            if line.startswith('#'):
                continue
            c, cnt, mn, hh, fl = line.split()
            c, cnt, mn, hh = int(c), int(cnt), int(mn), int(hh, 16)
            r = rows.setdefault(c, [0, 0, 0, '-'])
            r[0] += cnt
            if cnt and (r[1] == 0 or mn < r[1]):
                r[1] = mn
            r[2] = (r[2] + hh) % (1 << 64)
            if fl == 'F':
                r[3] = 'F'
            got.add(c)
        cmin, cmax = int(kv['cmin']), int(kv['cmax'])
        if got != set(range(cmin, cmax + 1)):
            sys.exit(f"{f}: rows are not exactly c = {cmin}..{cmax}")
        err = open(f[:-4] + '.err').read()
        if not err.rstrip().splitlines()[-1].startswith('a5 kdfs: done in'):
            sys.exit(f"{f[:-4]}.err: run did not finish")
        units[i] = int(re.search(r'units=(\d+)', err).group(1))
    if sorted(parts) != list(range(K)):
        sys.exit(f"missing parts: {sorted(set(range(K)) - set(parts))}")
    if len(cminmax) != 1:
        sys.exit(f"parts disagree on cmin/cmax: {cminmax}")
    U = sum(units.values())
    full, rem = divmod(U, PCH)
    for i in range(K):
        expect = PCH * (full // K + (1 if i < full % K else 0)) + (rem if rem and full % K == i else 0)
        if units[i] != expect:
            sys.exit(f"part {i}: {units[i]} units, but a global list of {U} units gives it {expect}")
    if a.units is not None and U != a.units:
        sys.exit(f"parts add up to {U} units, expected {a.units}")
    print(f"{K} parts, N={N}, c in [{min(cminmax)[0]}, {min(cminmax)[1]}]: units {U} "
          f"(per-part counts fit one global list{'; = --units' if a.units is not None else ''})")
    print("totals: " + " ".join(f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}" for k, v in tot.items()) +
          f"  ({tot['seconds'] / 3600:.2f} machine-hours)")
    if a.out:
        with open(a.out, 'w') as fo:
            fo.write(f"# k3_collect N={N} parts={K} units={U} nodes={tot['nodes']} found={tot['found']}\n")
            fo.write("# c count min_x hash flag\n")
            for c in sorted(rows):
                cnt, mn, hh, fl = rows[c]
                fo.write(f"{c} {cnt} {mn} {hh:016x} {fl}\n")
    for c in sorted(rows):
        if rows[c][0]:
            print(f"c={c}: {rows[c][0]} solutions, least x {rows[c][1]}")
    print("found:", tot['found'])
    sys.exit(1 if tot['found'] else 0)


if __name__ == '__main__':
    main()
