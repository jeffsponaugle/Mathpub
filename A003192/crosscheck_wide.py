#!/usr/bin/env python3
"""Runs at DP widths 10 to 14.

1. Cross-checks: boards whose optimum is already known from other people's
   computations made with the board the other way round (Derek Kisman's M x N
   results for M <= 9 open / M <= 10 closed; Knuth's 10 x 10 closed value in
   OEIS A157416).  Here the *long* side is the DP width, so these runs exercise
   exactly the code paths (key packing, table sizes, bound tables) that produce
   the new terms.  They must agree.
2. New boards (both sides >= 10): the value is reported next to the best length
   known so far (Alex Chernov's tables).

All heights of one width share the expensive part of the computation.  Every
optimum comes with a path, which verify_path.py checks.

At width 13 the heights are run in stages, cheapest first, so that the known
values are reproduced before the expensive layers are computed; set UK_CACHE to
a directory to keep the layers between stages (and between runs).  A mismatch
with a known value stops the run at once.

usage: crosscheck_wide.py [widths, e.g. 10,11,12] [open|closed|both] [heights, e.g. 13,14]
       environment: UK_CACHE=dir (layer cache), UK=binary, UK_OPTS="extra options",
                    UK_LOW=1 (search only from the known / best-known value upwards)
"""
import os, shutil, subprocess, sys, re, time

widths = [int(x) for x in (sys.argv[1] if len(sys.argv) > 1 else "10,11,12").split(",")]
kinds = {"open": ["open"], "closed": ["closed"], "both": ["open", "closed"]}[sys.argv[2] if len(sys.argv) > 2 else "both"]
only = [int(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else None     # optional: just these heights
UK = os.environ.get("UK", "./uk14" if max(widths) > 13 else "./uk")
EXTRA = os.environ.get("UK_OPTS", "").split()
USE_LOW = os.environ.get("UK_LOW", "") == "1"      # pass the known / best-known values as lower bounds (-low)

# proven values: (cols, kind) -> {rows: moves}
KNOWN = {
    (10, "open"): {5: 25, 6: 32, 7: 39, 8: 47, 9: 55},
    (11, "open"): {5: 28, 6: 35, 7: 44, 8: 53, 9: 61},
    (12, "open"): {5: 31, 6: 39, 7: 49, 8: 59, 9: 67},
    (10, "closed"): {5: 22, 6: 28, 7: 36, 8: 42, 9: 50, 10: 54, 11: 64, 12: 70, 13: 78, 14: 84},
    (11, "closed"): {5: 24, 6: 32, 7: 42, 8: 46, 9: 56, 10: 64},
    (12, "closed"): {5: 28, 6: 36, 7: 44, 8: 52, 9: 60, 10: 70},
    (13, "open"): {5: 34, 6: 43, 7: 54, 8: 63, 9: 74},
    (13, "closed"): {3: 10, 5: 30, 6: 38, 7: 48, 8: 58, 9: 68, 10: 78},
    (14, "open"): {5: 37, 6: 47, 8: 69, 9: 81},
    (14, "closed"): {3: 14, 5: 34, 6: 42, 7: 54, 8: 64, 9: 74, 10: 84},
}
# best lengths known so far for boards not yet proven: (cols, kind) -> {rows: moves}
BEST = {
    (10, "open"): {10: 61, 11: 69, 12: 76, 13: 83, 14: 92},
    (11, "open"): {10: 69, 11: 76, 12: 87, 13: 94, 14: 101},
    (12, "open"): {10: 76, 11: 87, 12: 94, 13: 103, 14: 113},
    (13, "open"): {3: 14, 4: 23, 10: 83, 11: 94, 12: 103, 13: 113, 14: 125},
    (14, "open"): {3: 15, 4: 25, 7: 59, 10: 92, 11: 101, 12: 113, 13: 125, 14: 135},
    (11, "closed"): {11: 70, 12: 80, 13: 86, 14: 94},
    (12, "closed"): {11: 80, 12: 86, 13: 96, 14: 106},
    (13, "closed"): {4: 22, 11: 86, 12: 96, 13: 106, 14: 116},
    (14, "closed"): {4: 24, 11: 94, 12: 106, 13: 116, 14: 126},
}
# heights that are run together (they share one top half); default: all at once
STAGES = {13: [[3, 4, 5, 6, 7], [8, 9], [10, 11], [12, 13, 14]],
          14: [[3, 4, 5, 6], [7, 8], [9, 10], [11, 12], [13, 14]]}
CACHE = os.environ.get("UK_CACHE", "")
PREFIX = ["numactl", "--interleave=all"] if shutil.which("numactl") else []

bad = 0
t00 = time.time()
for w in widths:
    for kind in kinds:
        rows = sorted(set(KNOWN.get((w, kind), {})) | set(BEST.get((w, kind), {})))
        if only:
            rows = [r for r in rows if r in only]
        if not rows:
            continue
        raw = "results/w%d_%s.txt" % (w, kind)
        log = "logs/w%d_%s.log" % (w, kind)
        if not only:                       # a full run starts the files afresh; a partial one appends
            open(raw, "w").close()
            open(log, "w").close()
        stages = STAGES.get(w, [rows])
        if os.environ.get("UK_STAGES"):            # e.g. "5,6;9;12;13,14"
            stages = [[int(x) for x in part.split(",")] for part in os.environ["UK_STAGES"].split(";")]
        for stage in stages:
            stage = [r for r in stage if r in rows]
            if not stage:
                continue
            t0 = time.time()
            cmd = PREFIX + [UK, str(w), ",".join(map(str, stage)), kind, "-w"] + (["-cache", CACHE] if CACHE else []) + EXTRA
            if USE_LOW:
                ref = dict(BEST.get((w, kind), {})); ref.update(KNOWN.get((w, kind), {}))
                cmd += ["-low", ",".join(str(max(1, ref[r])) for r in stage)]
            p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=open(log, "a"), text=True)
            out = p.stdout
            open(raw, "a").write(out)
            got = {int(m.group(1)): int(m.group(2)) for m in re.finditer(r"^\d+ x (\d+) \w+: max = (-?\d+)", out, re.M)}
            # one file per board as well: results/<cols>x<rows>_<kind>.txt
            for b in re.split(r"(?m)^(?=\d+ x \d+ \w+: max = )", out):
                m = re.match(r"(\d+) x (\d+) (\w+): max = ", b)
                if m:
                    open("results/%sx%s_%s.txt" % (m.group(1), m.group(2), m.group(3)), "w").write(b)
            wit = {}
            for line in out.splitlines():
                if line.startswith("WITNESS"):
                    f = line.split()
                    ok = subprocess.run([sys.executable, "verify_path.py"], input=line + "\n", capture_output=True, text=True).returncode == 0
                    wit[int(f[2])] = (ok, int(f[4]), line)
            print("width %d, %s, rows %s  (%.0fs, exit code %d)" % (w, kind, ",".join(map(str, stage)), time.time() - t0, p.returncode), flush=True)
            stop = p.returncode != 0
            bad += p.returncode != 0
            for r in stage:
                g = got.get(r)
                wok = r in wit and wit[r][0] and wit[r][1] == g
                if r in KNOWN.get((w, kind), {}):
                    want = KNOWN[(w, kind)][r]
                    ok = (g == want) and wok
                    bad += not ok
                    stop = stop or not ok
                    print("  %s %2d x %2d: %s   known value %d   path %s" % ("ok  " if ok else "FAIL", w, r, g, want, "verified" if wok else "MISSING/BAD"))
                else:
                    b = BEST[(w, kind)][r]
                    bad += not wok
                    note = "= best known" if g == b else ("BEATS best known %d" % b if g is not None and g > b else "BELOW best known %d ?!" % b)
                    bad += (g is None or g < b)
                    stop = stop or g is None or g < b or not wok
                    print("  new  %2d x %2d: %s   %s   path %s" % (w, r, g, note, "verified" if wok else "MISSING/BAD"))
                    if wok:
                        print("       " + wit[r][2])
            sys.stdout.flush()
            if stop and (w in STAGES or os.environ.get("UK_STAGES")):
                print("STOPPING: something is wrong, see above  (%.0fs)" % (time.time() - t00))
                sys.exit(1)
print("%s  (%.0fs)" % ("ALL WIDE RUNS CONSISTENT" if not bad else "%d PROBLEMS" % bad, time.time() - t00))
sys.exit(1 if bad else 0)
