#!/usr/bin/env python3
"""Throughput of one machine from its engine log(s), in units that do not depend on the block size.

Every finished block is converted into "nominal GPU-seconds" (its kernel units divided by fixed
nominal rates) and spread uniformly over the wall time of the block; the table shows how many
nominal GPU-seconds were done per wall second in each window.  Use it to compare configurations
(threads, number of workers per machine) on the same machine.

  throughput.py [--window MIN] [--since HH:MM] work/engine.log [work2/engine.log ...]
"""
import argparse, re, sys, time

NOMINAL = {"narrow": 38.0e9, "wide32": 8.0e9, "wide64": 4.5e9, "fermat": 2.5e9}   # units per GPU-second


def parse(path):
    blocks, cur = [], None
    for line in open(path, errors="replace"):
        if line.startswith("=== block"):
            m = re.match(r"=== block (\d+) \((\d+) units\) (.*)", line)
            cur = {"block": int(m.group(1)), "start": time.mktime(time.strptime(m.group(3).strip())), "units": {}, "log": path}
            blocks.append(cur)
        elif cur is None:
            continue
        elif line.startswith("using"):
            cur["ng"] = int(line.split()[1])
        elif line.startswith("B=1e"):
            m = re.search(r"total=(\d+).*time=([\d.]+)s", line)
            cur["total"], cur["time"] = int(m.group(1)), float(m.group(2))
        elif line.startswith("gpu: launches"):
            cur["busy"] = float(re.search(r"busy ([\d.]+)s", line).group(1))
        elif line.startswith("gpu:   ") and " units in " in line or line.startswith("gpu:   ") and " candidates in " in line:
            p = line.split()
            cur["units"][p[1]] = int(p[2])
        elif line.startswith("q-units:"):
            cur["generic"] = int(line.split()[8])
    return [b for b in blocks if "time" in b and "busy" in b]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("logs", nargs="+")
    ap.add_argument("--window", type=float, default=60, help="minutes per row")
    ap.add_argument("--since", default=None, help="only rows starting at or after this local time (HH:MM, today)")
    a = ap.parse_args()
    blocks = [b for p in a.logs for b in parse(p)]
    if not blocks:
        sys.exit("no finished blocks")
    for b in blocks:
        b["work"] = sum(u / NOMINAL[k] for k, u in b["units"].items() if k in NOMINAL)
        b["end"] = b["start"] + b["time"]
    ng = max(b.get("ng", 1) for b in blocks)
    t0 = min(b["start"] for b in blocks)
    t1 = max(b["end"] for b in blocks)
    w = a.window * 60
    if a.since:
        lt = time.localtime()
        hh, mm = map(int, a.since.split(":"))
        t0 = time.mktime((lt.tm_year, lt.tm_mon, lt.tm_mday, hh, mm, 0, 0, 0, -1))
    print(f"{len(blocks)} finished blocks, {ng} GPU(s); nominal GPU-seconds per wall second (ideal = {ng})")
    print("window start      blocks   nominal/s  per GPU   gpu-busy/GPU   generic units")
    t = t0
    while t < t1:
        e = min(t + w, t1)
        nb = work = busy = gen = 0.0
        for b in blocks:
            ov = max(0.0, min(e, b["end"]) - max(t, b["start"]))
            if ov > 0:
                f = ov / b["time"]
                nb += f; work += f * b["work"]; busy += f * b["busy"]; gen += f * b.get("generic", 0)
        d = e - t
        if d >= 60:
            print(f"{time.strftime('%m-%d %H:%M', time.localtime(t))}   {nb:7.2f}   {work / d:8.3f}   {work / d / ng:6.3f}   {busy / d / ng:8.3f}      {gen:.2e}" + ("   (partial)" if d < w else ""))
        t = e
    T = t1 - t0
    sel = [(max(0.0, min(t1, b["end"]) - max(t0, b["start"])) / b["time"], b) for b in blocks]
    print(f"overall: {sum(f for f, _ in sel):.1f} blocks in {T / 3600:.2f} h = {sum(f for f, _ in sel) / T * 3600:.2f} blocks/h, "
          f"{sum(f * b['work'] for f, b in sel) / T / ng:.3f} nominal per GPU, gpu-busy {sum(f * b['busy'] for f, b in sel) / T / ng:.3f}")


if __name__ == "__main__":
    main()
