#!/usr/bin/env python3
"""A263541 coordinator. Runs on this Mac and only makes outbound ssh connections.

Chunk i covers the primes in (i*CH, (i+1)*CH]. It hands chunks out to the hosts'
queue.log files, pulls their results.log, computes the prefix sums S0 in chunk order
(checking the sieve counts against the primecount values), and pushes S0 back.
State lives in master.log (every result line, tagged by host), so it can be restarted.
"""
import os, subprocess, sys, time

CH = 2 * 10**11
LAST = int(float(sys.argv[1])) // CH if len(sys.argv) > 1 else 25000   # last chunk id + 1
SSHO = ["-o", "BatchMode=yes", "-o", "ConnectTimeout=10", "-o", "ControlMaster=auto",
        "-o", "ControlPath=/tmp/a263541-%r@%h", "-o", "ControlPersist=30m"]
# name, ssh target (None = local), work dir, chunk queue depth to keep ahead
HOSTS = [
    ("spark1", "jbs@10.1.30.36", "A263541", 24),
    ("spark2", "jbs@10.1.30.37", "A263541", 24),
    ("studio", "jeffsponauglejbs@10.1.10.6", "A263541", 26),
    ("m5", "jbs@10.1.1.212", "A263541", 18),
    ("local", None, "/Users/jbs/src/math/A263541/run", 14),
]

if os.environ.get("ONLY"): HOSTS = [h for h in HOSTS if h[0] in os.environ["ONLY"].split(",")]

def sh(host, cmd, inp=None):
    if host[1] is None:
        args = ["bash", "-c", "cd %s && %s" % (host[2], cmd)]
    else:
        args = ["ssh"] + SSHO + [host[1], "cd %s && %s" % (host[2], cmd)]
    r = subprocess.run(args, input=inp, capture_output=True, text=True, timeout=120)
    if r.returncode != 0: raise RuntimeError("%s: %s" % (host[0], r.stderr.strip()))
    return r.stdout

sums = {}       # id -> fields (a b idx0 K0 c m Lhi Llo first last)
sumhost = {}    # id -> set of hosts that hold its buffer
done = set(); hits = {}; assigned = {}; sent = set(); errs = []
S0 = {0: 0}; nextp = 0; alert = None
off = {h[0]: 0 for h in HOSTS}
master = open("master.log", "a+", buffering=1)

def ingest(hname, ln):
    f = ln.split()
    if not f: return
    cid = int(f[1])
    if f[0] == "SUM":
        v = tuple(int(x) for x in f[2:])
        if cid in sums and sums[cid] != v: errs.append("SUM mismatch %d" % cid)
        sums[cid] = v; sumhost.setdefault(cid, set()).add(hname)
    elif f[0] == "HIT": hits[int(f[2])] = (int(f[3]), cid)
    elif f[0] == "DONE": done.add(cid)
    elif f[0] == "ERR": errs.append(hname + " " + ln)
    elif f[0] == "ASSIGN": assigned[cid] = (hname, float(f[2]))
    elif f[0] == "SENT": sent.add((hname, cid))
    elif f[0] == "OFF": off[hname] = cid

master.seek(0)
for ln in master:
    h, rest = ln.split(" ", 1)
    ingest(h, rest)
nexta = max(assigned) + 1 if assigned else 0

def log(hname, s):
    master.write(hname + " " + s + "\n"); ingest(hname, s)

while True:
    t0 = time.time()
    for h in HOSTS:
        try:
            data = sh(h, "tail -c +%d results.log 2>/dev/null || true" % (off[h[0]] + 1))
        except Exception as e:
            print(time.strftime("%H:%M:%S"), "pull", e, flush=True); continue
        cut = data.rfind("\n") + 1
        for ln in data[:cut].split("\n")[:-1]:
            log(h[0], ln)
        if cut:
            log(h[0], "OFF %d" % (off[h[0]] + len(data[:cut].encode())))
    # prefix sums in chunk order, with consistency checks
    while alert is None and nextp in sums:
        a, b, idx0, K0, c, m, Lhi, Llo, first, last = sums[nextp]
        if nextp > 0:
            pa = sums[nextp - 1]
            if idx0 != pa[2] + pa[4] or K0 != pa[3] + pa[5]:
                alert = "count mismatch at chunk %d" % nextp; break
        S0[nextp + 1] = S0[nextp] + (Lhi << 64) + Llo
        nextp += 1
    # push S0 to the hosts holding buffers, and top up queues
    by = {}
    for cid in range(max(0, nextp - 2000), nextp):
        for hn in sumhost.get(cid, ()):
            if (hn, cid) not in sent and cid not in done:
                s = S0[cid]
                by.setdefault(hn, []).append((cid, "%d %d %d" % (cid, s >> 64, s & (2**64 - 1))))
    for h in HOSTS:
        try:
            if h[0] in by:
                sh(h, "cat >> s0.log", "".join(x[1] + "\n" for x in by[h[0]]))
                for cid, _ in by[h[0]]: log(h[0], "SENT %d" % cid)
            ahead = sum(1 for cid, (hn, _) in assigned.items() if hn == h[0] and cid not in sums)
            new = []
            while ahead < h[3] and nexta < LAST:
                new.append(nexta); nexta += 1; ahead += 1
            if new:
                sh(h, "cat >> queue.log", "".join("%d %d %d\n" % (i, i * CH, (i + 1) * CH) for i in new))
                for i in new: log(h[0], "ASSIGN %d %.0f" % (i, time.time()))
        except Exception as e:
            print(time.strftime("%H:%M:%S"), "push", e, flush=True)
    # status
    alldone = 0
    while alldone in done: alldone += 1
    with open("status.txt", "w") as st:
        st.write("%s  chunks assigned %d  summed-prefix %d  all-done-prefix %d  (%.4g)\n" % (
            time.strftime("%Y-%m-%d %H:%M:%S"), nexta, nextp, alldone, alldone * CH))
        if alldone in sums or alldone - 1 in sums:
            pa = sums[alldone - 1] if alldone else None
            if pa: st.write("verified through p <= %d, k <= %d\n" % (pa[1], pa[3] + pa[5]))
        if alert: st.write("ALERT " + alert + "\n")
        for e in errs[-10:]: st.write("ERR " + e + "\n")
        per = {}
        for cid in done: per[assigned.get(cid, ("?",))[0]] = per.get(assigned.get(cid, ("?",))[0], 0) + 1
        st.write("done per host: %s\n" % per)
        st.write("hits (k, q, chunk) for k <= verified bound are final:\n")
        for k in sorted(hits): st.write("  %d %d %d\n" % (k, hits[k][0], hits[k][1]))
    if alldone >= LAST: print("finished", flush=True); break
    time.sleep(max(1, 20 - (time.time() - t0)))
