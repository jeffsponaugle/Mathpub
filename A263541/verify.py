#!/usr/bin/env python3
"""A263541 verifier: recompute every GPU chunk of the main run on CPUs and compare.

Reads master.log (the main run). For each chunk whose first SUM came from a GPU host, in
position order, it sends (a, b] and the prefix S0 to a CPU host's verify dir (driver.py there
runs ./chunk with S0 already known, so nothing waits), then compares the CPU SUM line with
the GPU's and the CPU hits with the GPU's. State: verify.log. Status: vstatus.txt.
Usage: verify.py
"""
import fcntl, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

POOL = ThreadPoolExecutor(8)
CH1 = 2 * 10**11
SSHO = ["-o", "BatchMode=yes", "-o", "ConnectTimeout=10", "-o", "ControlMaster=auto",
        "-o", "ControlPath=/tmp/a263541-%r@%h", "-o", "ControlPersist=30m"]
# name, ssh target, verify dir, jobs to keep queued
VH = [
    ("spark1v", "jbs@10.1.30.36", "A263541/verify", 22),
    ("spark2v", "jbs@10.1.30.37", "A263541/verify", 22),
    ("studiov", "jeffsponauglejbs@10.1.10.6", "A263541/verify", 20),
    ("m5v", "jbs@10.1.1.212", "A263541/verify", 12),
    ("localv", None, "/Users/jbs/src/math/A263541/verify", 7),
]

def sh(host, cmd, inp=None):
    args = ["bash", "-c", "cd %s && %s" % (host[2], cmd)] if host[1] is None else ["ssh"] + SSHO + [host[1], "cd %s && %s" % (host[2], cmd)]
    r = subprocess.run(args, input=inp, capture_output=True, text=True, timeout=120)
    if r.returncode != 0: raise RuntimeError("%s: %s" % (host[0], r.stderr.strip()))
    return r.stdout

vlog = open("verify.log", "a+", buffering=1)
try: fcntl.flock(vlog, fcntl.LOCK_EX | fcntl.LOCK_NB)
except OSError: sys.exit("another verifier is running")
vassign = {}    # vid -> (a, b, host, t)
vsum = {}       # vid -> tuple of SUM fields from a on
vhits = {}      # vid -> set of (k, q)
vdone = set(); off = {h[0]: 0 for h in VH}
vlog.seek(0)
for ln in vlog:
    f = ln.split()
    if f[0] == "VASSIGN": vassign[int(f[1])] = (int(f[2]), int(f[3]), f[4], float(f[5]))
    elif f[0] == "VOFF": off[f[1]] = int(f[2])
    elif f[0] == "VRES":
        g = f[2:]
        vid = int(g[1])
        if g[0] == "SUM": vsum[vid] = tuple(int(x) for x in g[2:])
        elif g[0] == "HIT": vhits.setdefault(vid, set()).add((int(g[2]), int(g[3])))
        elif g[0] == "DONE": vdone.add(vid)
nextvid = max(vassign) + 1 if vassign else 0
mpos = 0          # bytes of master.log read

# main-run state from master.log
first = {}        # start a -> (host, id, fields)
mhits = {}        # id -> set of (k, q)
def read_master():
    global mpos
    with open("master.log") as m:
        m.seek(mpos); data = m.read()
    cut = data.rfind("\n") + 1; mpos += len(data[:cut].encode())
    for ln in data[:cut].split("\n")[:-1]:
        f = ln.split()
        if len(f) < 4: continue
        if f[1] == "SUM":
            v = tuple(int(x) for x in f[3:])
            if v[0] not in first: first[v[0]] = (f[0], int(f[2]), v)
        elif f[1] == "HIT": mhits.setdefault(int(f[2]), set()).add((int(f[3]), int(f[4])))

S0 = {}; spos = 0; S = 0
def advance_prefix():
    global spos, S
    while spos in first:
        h, cid, v = first[spos]
        S0[spos] = S
        S += (v[6] << 64) + v[7]; spos = v[1]

jobs_by_start = {v[0]: vid for vid, v in vassign.items()}
mismatch = []
cursor = 0        # next start position to consider for a job
t0 = time.time()
while True:
    tl = time.time()
    read_master(); advance_prefix()
    # pull verify results
    def pull(h):
        try: return sh(h, "tail -c +%d results.log 2>/dev/null || true" % (off[h[0]] + 1))
        except Exception as e: return e
    for h, data in zip(VH, POOL.map(pull, VH)):
        if isinstance(data, Exception): print(time.strftime("%H:%M:%S"), "pull", data, flush=True); continue
        cut = data.rfind("\n") + 1
        for ln in data[:cut].split("\n")[:-1]:
            vlog.write("VRES %s %s\n" % (h[0], ln))
            g = ln.split()
            if not g: continue
            vid = int(g[1])
            if g[0] == "SUM": vsum[vid] = tuple(int(x) for x in g[2:])
            elif g[0] == "HIT": vhits.setdefault(vid, set()).add((int(g[2]), int(g[3])))
            elif g[0] == "DONE": vdone.add(vid)
        if cut:
            off[h[0]] += len(data[:cut].encode()); vlog.write("VOFF %s %d\n" % (h[0], off[h[0]]))
    # assign new jobs: GPU chunks in position order whose S0 is known
    outstanding = {h[0]: 0 for h in VH}
    for vid, v in vassign.items():
        if vid not in vdone and v[2] in outstanding: outstanding[v[2]] += 1
    queued = []
    for h in VH:
        new = []
        while outstanding[h[0]] < h[3]:
            while cursor in first and (not first[cursor][0].endswith("g") or cursor in jobs_by_start):
                cursor = first[cursor][2][1]
            if cursor not in first or cursor not in S0: break
            hn, cid, v = first[cursor]
            vid = nextvid; nextvid += 1
            vassign[vid] = (v[0], v[1], h[0], time.time()); jobs_by_start[v[0]] = vid
            vlog.write("VASSIGN %d %d %d %s %.0f\n" % (vid, v[0], v[1], h[0], time.time()))
            s = S0[cursor]
            new.append(("%d %d %d\n" % (vid, v[0], v[1]), "%d %d %d\n" % (vid, s >> 64, s & (2**64 - 1))))
            outstanding[h[0]] += 1
            cursor = v[1]
        if new: queued.append((h, new))
    def push(hq):
        h, new = hq
        try:
            sh(h, "cat >> s0.log", "".join(x[1] for x in new))
            sh(h, "cat >> queue.log", "".join(x[0] for x in new))
        except Exception as e: print(time.strftime("%H:%M:%S"), "push", e, flush=True)
    list(POOL.map(push, queued))
    # compare
    ok = 0; vprefix = None
    order = sorted((v[0], vid) for vid, v in vassign.items())
    mism = []
    for a, vid in order:
        if vid not in vdone: continue
        hn, cid, v = first[a]
        if vsum.get(vid) != v: mism.append("SUM differs at (%d, %d]: gpu %s id %d" % (v[0], v[1], hn, cid))
        if vhits.get(vid, set()) != mhits.get(cid, set()): mism.append("HITs differ at (%d, %d]: gpu %s cpu %s" % (v[0], v[1], sorted(mhits.get(cid, set())), sorted(vhits.get(vid, set()))))
        ok += 1
    # contiguous verified region: GPU chunks verified, CPU chunks count as verified
    p = min(a for a, _ in order) if order else 0
    while p in first:
        hn, cid, v = first[p]
        if hn.endswith("g"):
            vid = jobs_by_start.get(p)
            if vid is None or vid not in vdone: break
        p = v[1]
    with open("vstatus.txt.tmp", "w") as st:
        st.write("%s  verified jobs %d of %d assigned; every chunk is CPU-checked from %.6g through %.6g\n" % (
            time.strftime("%Y-%m-%d %H:%M:%S"), ok, len(vassign), min(a for a, _ in order) if order else 0, p))
        st.write("mismatches: %d\n" % len(mism))
        for m_ in mism[:20]: st.write("  " + m_ + "\n")
    os.replace("vstatus.txt.tmp", "vstatus.txt")
    time.sleep(max(1, 10 - (time.time() - tl)))
