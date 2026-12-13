#!/usr/bin/env python3
"""Merge per-queue run results into results/: the log records (<tag>.jsonl) and hits (<tag>.tsv) that
tools/runq.sh and tools/runlens.sh write on each machine.

    merge_runs.py FETCH_DIR [RESULTS_DIR]

FETCH_DIR holds one subdirectory per machine (its name becomes the records' "host"), each with copies of
that machine's <tag>.jsonl / <tag>.tsv files, e.g. fetched with
    rsync -a --include='*.jsonl' --include='*.tsv' --exclude='*' host:dbpal-dev/results/ FETCH_DIR/host/

Backs up results/search_log.jsonl and every b<B1>_<B2>.tsv it changes (.bak-<stamp>), appends the
'part' and 'done' records not yet in the log, merges the hits (sorted, one line per number) and prints,
for every length it touched, whether the length is now complete (all parts under one plan, or done).
"""
import collections
import glob
import json
import os
import shutil
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))


def key(r):
    return json.dumps({k: v for k, v in r.items() if k != "host"}, sort_keys=True)


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 1
    fetch = sys.argv[1]
    res = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(HERE), "results")
    stamp = time.strftime("%Y%m%d-%H%M")
    log = os.path.join(res, "search_log.jsonl")
    have = set()
    for l in open(log):
        try:
            have.add(key(json.loads(l)))
        except ValueError:
            pass
    new, hits = [], collections.defaultdict(set)
    for hdir in sorted(glob.glob(os.path.join(fetch, "*"))):
        host = os.path.basename(hdir)
        for f in sorted(glob.glob(os.path.join(hdir, "*.jsonl"))):
            for l in open(f):
                r = json.loads(l)
                if r.get("status") not in ("part", "done"):
                    continue
                r["host"] = host
                if key(r) not in have:
                    have.add(key(r))
                    new.append(r)
        for f in sorted(glob.glob(os.path.join(hdir, "*.tsv"))):
            for l in open(f):
                p = l.rstrip("\n").split("\t")
                if len(p) >= 6 and p[0].isdigit():
                    b1, b2 = sorted((int(p[2]), int(p[3])))
                    hits[(b1, b2)].add(l.rstrip("\n"))
    shutil.copy(log, log + ".bak-" + stamp)
    with open(log, "a") as out:
        for r in new:
            out.write(json.dumps(r) + "\n")
    print(f"search_log: +{len(new)} records (backup {os.path.basename(log)}.bak-{stamp})")
    for (b1, b2), lines in sorted(hits.items()):
        t = os.path.join(res, f"b{b1}_{b2}.tsv")
        old = [l.rstrip("\n") for l in open(t)] if os.path.exists(t) else []
        seen = {l.split("\t")[0] for l in old}
        add = [l for l in lines if l.split("\t")[0] not in seen]
        if not add:
            continue
        if os.path.exists(t):
            shutil.copy(t, t + ".bak-" + stamp)
        allv = sorted(old + add, key=lambda l: int(l.split("\t")[0]))
        open(t, "w").write("\n".join(allv) + "\n")
        print(f"b{b1}_{b2}.tsv: +{len(add)} hits ({sum(l.split(chr(9))[1] == '1' for l in add)} prime), now {len(allv)} lines")
    # completeness of every length touched: parts group by (split n, plan), as in campaign.complete_lengths
    touched = {(tuple(r["bases"]), r["L"]) for r in new}
    agg = collections.defaultdict(lambda: {"groups": collections.defaultdict(set), "done": False, "hits": 0, "secs": 0.0})
    for l in open(log):
        try:
            r = json.loads(l)
        except ValueError:
            continue
        k = (tuple(r.get("bases") or ()), r.get("L"))
        if k not in touched or r.get("status") not in ("part", "done"):
            continue
        a = agg[k]
        if r["status"] == "done":
            a["done"] = True
        else:
            i, n = map(int, r["part"].split("/"))
            a["groups"][(n, r.get("plan"))].add(i)
        a["hits"] += r.get("hits", 0)
        a["secs"] += r.get("seconds", 0)
    for (b, L), a in sorted(agg.items()):
        if a["done"]:
            st = "DONE (whole)"
        else:
            (n, plan), got = max(a["groups"].items(), key=lambda kv: len(kv[1]) / kv[0][0])
            st = f"parts {len(got)}/{n}" + (" COMPLETE" if len(got) == n else "")
        print(f"  {b} L={L}: {st}, hits {a['hits']}, {a['secs'] / 3600:.1f} GPU-h")
    return 0


if __name__ == "__main__":
    sys.exit(main())
