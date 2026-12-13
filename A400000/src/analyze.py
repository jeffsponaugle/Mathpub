#!/usr/bin/env python3
"""analyze.py RUN_DIR [OUT_DIR] [--oeis DIR]

Builds the A400000-derived sequences from a city2/city3 run:
  A399763  index of the first building of height h (contiguous prefix, b-file format)
  A399949 / A399950  record heights and where they occur
  A397493 / A400121  distinct heights in order of first appearance, and their indices
  A399965  inverse of A397493 (contiguous prefix)
plus a summary (partial sums A397740 / n at each logged n, and any first appearances beyond
the contiguous prefix).  With --oeis DIR it checks everything against the published b-files
b399763.txt, b397493.txt, b400121.txt (and the data lines of A399949/A399950 if given as
a399949.txt / a399950.txt, one term per line).

Data come from RUN_DIR/events.log ("first h n" / "record h n"; duplicates after a resume are
harmless) and RUN_DIR/progress.log.
"""
import os
import re
import sys


def read_events(run):
    first, records = {}, {}
    with open(os.path.join(run, "events.log")) as f:
        for line in f:
            p = line.split()
            if len(p) != 3:
                continue
            kind, h, n = p[0], int(p[1]), int(p[2])
            d = first if kind == "first" else records if kind == "record" else None
            if d is not None and (h not in d or n < d[h]):
                d[h] = n
    return first, records


def read_progress(run):
    rows = []
    pat = re.compile(r"n=(\d+) .*?hash=([0-9a-f]+) sum=(\d+) max=(\d+) mex=(\d+)")
    with open(os.path.join(run, "progress.log")) as f:
        for line in f:
            m = pat.search(line)
            if m:
                rows.append(tuple(int(x) if i != 1 else x for i, x in enumerate(m.groups())))
    return rows


def read_bfile(path):
    out = {}
    with open(path) as f:
        for line in f:
            p = line.split()
            if len(p) >= 2 and not line.startswith("#"):
                out[int(p[0])] = int(p[1])
    return out


def write_bfile(path, header, pairs):
    with open(path, "w") as f:
        for h in header:
            f.write("# " + h + "\n")
        for k, v in pairs:
            f.write(f"{k} {v}\n")


def main():
    args = sys.argv[1:]
    oeis = None
    if "--oeis" in args:
        i = args.index("--oeis")
        oeis = args[i + 1]
        del args[i:i + 2]
    run = args[0]
    out = args[1] if len(args) > 1 else os.path.join(run, "derived")
    os.makedirs(out, exist_ok=True)
    first, records = read_events(run)
    prog = read_progress(run)
    N = prog[-1][0] if prog else max(first.values())
    mex = 0
    while mex in first:
        mex += 1

    write_bfile(os.path.join(out, "b399763.txt"),
                [f"A399763: index of first building of height n in A400000, n = 0..{mex - 1}",
                 f"computed from the first {N} terms; {mex} is the smallest height not yet seen"],
                [(h, first[h]) for h in range(mex)])
    order = sorted(first.items(), key=lambda kv: kv[1])
    write_bfile(os.path.join(out, "b397493.txt"),
                [f"A397493: distinct values of A400000 in order of appearance (first {N} terms)"],
                [(k, h) for k, (h, n) in enumerate(order)])
    write_bfile(os.path.join(out, "b400121.txt"),
                [f"A400121: indices of new terms in A400000 (first {N} terms)"],
                [(k, n) for k, (h, n) in enumerate(order)])
    rank = {h: k for k, (h, n) in enumerate(order)}
    write_bfile(os.path.join(out, "b399965.txt"),
                [f"A399965: inverse of A397493, n = 0..{mex - 1} (first {N} terms)"],
                [(h, rank[h]) for h in range(mex)])
    rec = sorted(records.items(), key=lambda kv: kv[1])
    write_bfile(os.path.join(out, "records.txt"),
                [f"A399949 (record heights) and A399950 (their indices) in the first {N} terms",
                 "k  height  index"],
                [(k + 1, f"{h} {n}") for k, (h, n) in enumerate(rec)])

    with open(os.path.join(out, "summary.txt"), "w") as f:
        f.write(f"terms: {N}\nsmallest unseen height (mex): {mex}\n")
        f.write(f"distinct heights seen: {len(first)}; max height: {max(first)}\n")
        beyond = sorted((h, n) for h, n in first.items() if h > mex)
        f.write(f"first appearances beyond the contiguous prefix: {len(beyond)} values\n")
        f.write("A399763 terms beyond the previously published a(55):\n")
        for h in range(56, mex):
            f.write(f"  a({h}) = {first[h]}\n")
        f.write("records (height @ index): " + ", ".join(f"{h}@{n}" for h, n in rec) + "\n")
        f.write("A397740(n)/n (partial sum / n) at logged n:\n")
        for n, hsh, s, mx, mx2 in prog[:: max(1, len(prog) // 20)] + prog[-1:]:
            f.write(f"  n={n}  sum/n={s / n:.9f}\n")

    if oeis:
        bad = 0
        for name, ours in (("b399763.txt", {h: first[h] for h in range(mex)}),
                           ("b397493.txt", {k: h for k, (h, n) in enumerate(order)}),
                           ("b400121.txt", {k: n for k, (h, n) in enumerate(order)})):
            path = os.path.join(oeis, name)
            if not os.path.exists(path):
                continue
            pub = read_bfile(path)
            diff = [k for k in pub if k not in ours or ours[k] != pub[k]]
            print(f"{name}: {len(pub)} published terms, {len(pub) - len(diff)} agree, {len(diff)} differ"
                  + (f" (first at {diff[:5]})" if diff else ""))
            bad += len(diff)
        for name, ours in (("a399949.txt", [h for h, n in rec]), ("a399950.txt", [n for h, n in rec])):
            path = os.path.join(oeis, name)
            if os.path.exists(path):
                pub = [int(x) for x in open(path).read().split()]
                ok = ours[:len(pub)] == pub
                print(f"{name}: {len(pub)} published terms, {'all agree' if ok else 'MISMATCH'}")
                bad += 0 if ok else 1
        print("OEIS cross-check:", "PASS" if bad == 0 else "FAIL")
    print(open(os.path.join(out, "summary.txt")).read())


if __name__ == "__main__":
    main()
