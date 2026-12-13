#!/usr/bin/env python3
"""summary_data.py RUN_DIR OUT.json -- collect chart data for the A400000 run report.

From RUN_DIR/events.log, RUN_DIR/progress.log and the newest checkpoint in RUN_DIR/ckpt:
  mex      : [(n, mex)] each time the smallest unseen height increases
  distinct : [(n, number of distinct heights seen)] sampled
  records  : [(n, height)]
  sumn     : [(n, sum/n)] from the progress log (sampled)
  speed    : [(n, ns/term)] from the progress log (sampled)
  dist     : [(h, count)] for h with count > 0 (from the checkpoint), plus total
"""
import glob
import json
import os
import re
import struct
import sys


def main():
    run, out = sys.argv[1], sys.argv[2]
    first, records = {}, {}
    for line in open(os.path.join(run, "events.log")):
        p = line.split()
        if len(p) != 3:
            continue
        d = first if p[0] == "first" else records if p[0] == "record" else None
        if d is None:
            continue
        h, n = int(p[1]), int(p[2])
        if h not in d or n < d[h]:
            d[h] = n
    order = sorted((n, h) for h, n in first.items())
    seen, mex, mexhist, disthist = set(), 0, [], []
    step = max(1, len(order) // 400)
    for k, (n, h) in enumerate(order):
        seen.add(h)
        if h == mex:
            while mex in seen:
                mex += 1
            mexhist.append((n, mex))
        if k % step == 0 or k == len(order) - 1:
            disthist.append((n, len(seen)))
    prog = []
    pat = re.compile(r"n=(\d+) ([0-9.]+) ns/term .*?sum=(\d+)")
    for line in open(os.path.join(run, "progress.log")):
        m = pat.search(line)
        if m:
            prog.append((int(m.group(1)), float(m.group(2)), int(m.group(3))))
    ps = max(1, len(prog) // 600)
    sumn = [(n, s / n) for n, t, s in prog[::ps]]
    speed = [(n, t) for n, t, s in prog[::ps]]
    # height distribution from the newest checkpoint: header (7 x 8 bytes), then cnt[HMAX+1]
    dist, total = [], 0
    cks = sorted(glob.glob(os.path.join(run, "ckpt", "ck_*.bin")))
    if cks:
        with open(cks[-1], "rb") as f:
            magic, hmax, nextn = struct.unpack("<QqQ", f.read(24))
            f.read(32)
            cnt = struct.unpack(f"<{hmax + 1}q", f.read(8 * (hmax + 1)))
        dist = [(h, c) for h, c in enumerate(cnt) if c]
        total = nextn - 1
    json.dump({"mex": mexhist, "distinct": disthist, "records": sorted((n, h) for h, n in records.items()),
               "sumn": sumn, "speed": speed, "dist": dist, "dist_total": total,
               "terms": prog[-1][0] if prog else 0}, open(out, "w"))
    print(f"terms {prog[-1][0] if prog else 0}, mex {mex}, distinct {len(seen)}, records {len(records)}, dist over {total} terms")


if __name__ == "__main__":
    main()
