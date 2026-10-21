#!/usr/bin/env python3
"""A263541 coordinator v2. Runs on this Mac and only makes outbound ssh connections.

Chunks are intervals (a, b] of primes, keyed by their start, of any size. GPU hosts take
chunks at the frontier F (the end of the contiguously assigned region). CPU chunks take
much longer, so they are reserved `lead` ahead of F; by the time the GPUs get there they
are summed, and nobody holds buffers waiting for them. Prefix sums S0 are computed in
position order, with the primecount counts checked at every chunk boundary.
A chunk that produces no SUM in time is re-issued, same interval, to another host.

State: master.log (shared with coord.py v1, whose ASSIGN lines mean (id*CH1, (id+1)*CH1]).
Usage: coord2.py BOUND      (assigns nothing past BOUND)
"""
import bisect, fcntl, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
POOL = ThreadPoolExecutor(16)

CH1 = 2 * 10**11
BOUND = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**16
POLL = 3
SSHO = ["-o", "BatchMode=yes", "-o", "ConnectTimeout=10", "-o", "ControlMaster=auto",
        "-o", "ControlPath=/tmp/a263541-%r@%h", "-o", "ControlPersist=30m"]
# name, ssh target (None = local), work dir, kind, chunks to keep assigned, chunk size, expected rate
HOSTS = [
    ("spark1", "jbs@10.1.30.36", "A263541", "cpu", 0, 2 * 10**11, 4e10),
    ("spark2", "jbs@10.1.30.37", "A263541", "cpu", 0, 2 * 10**11, 4e10),
    ("studio", "jeffsponauglejbs@10.1.10.6", "A263541", "cpu", 0, 2 * 10**11, 5e10),
    ("m5", "jbs@10.1.1.212", "A263541", "cpu", 0, 2 * 10**11, 4e10),
    ("local", None, "/Users/jbs/src/math/A263541/run", "cpu", 0, 2 * 10**11, 3e10),
    ("spark1g", "jbs@10.1.30.36", "A263541/grun", "gpu", 4, 3 * 10**11, 1.1e11),
    ("spark2g", "jbs@10.1.30.37", "A263541/grun", "gpu", 4, 3 * 10**11, 1.1e11),
    ("localg", None, "/Users/jbs/src/math/A263541/grun", "gpu", 3, 3 * 10**11, 1.1e11),
    ("studiog", "jeffsponauglejbs@10.1.10.6", "A263541/grun", "gpu", 3, 2 * 10**11, 6e10),
    ("m5g", "jbs@10.1.1.212", "A263541/grun", "gpu", 3, 3 * 10**11, 8e10),
]
if os.environ.get("CHSCALE"): HOSTS = [h[:5] + (int(h[5] * float(os.environ["CHSCALE"])),) + h[6:] for h in HOSTS]
if os.environ.get("ONLY"): HOSTS = [h for h in HOSTS if h[0] in os.environ["ONLY"].split(",")]
HN = {h[0]: h for h in HOSTS}
def kind(hn): return HN[hn][3] if hn in HN else "?"

def sh(host, cmd, inp=None):
    if host[1] is None:
        args = ["bash", "-c", "cd %s && %s" % (host[2], cmd)]
    else:
        args = ["ssh"] + SSHO + [host[1], "cd %s && %s" % (host[2], cmd)]
    r = subprocess.run(args, input=inp, capture_output=True, text=True, timeout=120)
    if r.returncode != 0: raise RuntimeError("%s: %s" % (host[0], r.stderr.strip()))
    return r.stdout

ivl = {}        # id -> [a, b, host, t_assign]
sums = {}       # id -> (a b idx0 K0 c m Lhi Llo first last)
sumt = {}       # id -> time of its SUM (0 when replayed from the log)
sumhost = {}    # id -> hosts holding its buffer
bystart = {}    # a -> id of the first SUM for that start
ids_at = {}     # a -> ids with a SUM for that start
done = set(); hits = {}; sent = set(); errs = []
off = {}
master = open("master.log", "a+", buffering=1)
try: fcntl.flock(master, fcntl.LOCK_EX | fcntl.LOCK_NB)
except OSError: sys.exit("another coordinator holds master.log")

def ingest(hname, ln, t):
    f = ln.split()
    if not f: return
    if f[0] == "OFF": off[hname] = int(f[1]); return
    cid = int(f[1])
    if f[0] == "SUM":
        v = tuple(int(x) for x in f[2:])
        if cid in sums and sums[cid] != v: errs.append("SUM mismatch id %d" % cid)
        sums[cid] = v; sumhost.setdefault(cid, set()).add(hname); sumt.setdefault(cid, t)
        a = v[0]
        ids_at.setdefault(a, set()).add(cid)
        if a not in bystart: bystart[a] = cid
        elif sums[bystart[a]] != v: errs.append("SUM mismatch at start %d: ids %d, %d" % (a, bystart[a], cid))
    elif f[0] == "HIT": hits[int(f[2])] = (int(f[3]), cid)
    elif f[0] == "DONE": done.add(cid)
    elif f[0] == "ERR": errs.append(hname + " " + ln)
    elif f[0] == "ASSIGN": ivl[cid] = [cid * CH1, (cid + 1) * CH1, hname, float(f[2])]
    elif f[0] == "ASSIGN2": ivl[cid] = [int(f[2]), int(f[3]), hname, float(f[4])]
    elif f[0] == "SENT": sent.add((hname, cid))

master.seek(0)
for ln in master:
    h, rest = ln.split(" ", 1)
    ingest(h, rest, 0)
for h in HOSTS: off.setdefault(h[0], 0)
nextid = max(ivl) + 1 if ivl else 0

def log(hname, s, t=None):
    master.write(hname + " " + s + "\n"); ingest(hname, s, t if t is not None else time.time())

# frontier: F = end of the contiguously assigned region; `ahead` = sorted intervals beyond it
uniq = sorted(set((v[0], v[1]) for v in ivl.values()))
F = 0; ahead = []
for a, b in uniq:
    if a <= F: F = max(F, b)
    else: ahead.append((a, b))
def absorb():
    global F
    while ahead and ahead[0][0] <= F:
        F = max(F, ahead.pop(0)[1])
absorb()
def add_interval(a, b):
    global F
    if a <= F: F = max(F, b); absorb()
    else: bisect.insort(ahead, (a, b))

S = 0; pos = 0; idxp = 0; Kp = 0; S0 = {}; alert = None
cpu_T = float(os.environ.get("CPU_T0", "120"))
from collections import deque
turn = {}       # cpu host -> recent turnarounds (assignment to SUM), seconds
def host_T(hn):
    d = turn.get(hn)
    return max(d) if d and len(d) >= 5 else cpu_T * 1.5
t_start = time.time(); last_gpu_sum = time.time()
reissue = []    # intervals to hand out again
dprefix = 0; Kd = 0

while True:
    t0 = time.time()
    def pull(h):
        try: return sh(h, "tail -c +%d results.log 2>/dev/null || true" % (off[h[0]] + 1))
        except Exception as e: return e
    pulled = list(POOL.map(pull, HOSTS))
    for h, data in zip(HOSTS, pulled):
        if isinstance(data, Exception):
            print(time.strftime("%H:%M:%S"), "pull", data, flush=True); continue
        cut = data.rfind("\n") + 1
        for ln in data[:cut].split("\n")[:-1]:
            log(h[0], ln)
            f = ln.split()
            if f and f[0] == "SUM" and int(f[1]) in ivl:
                a, b, hn, ta = ivl[int(f[1])]
                if kind(hn) == "cpu" and ta > 0:
                    cpu_T = 0.95 * cpu_T + 0.05 * (time.time() - ta)
                    turn.setdefault(hn, deque(maxlen=40)).append(time.time() - ta)
                elif kind(hn) == "gpu": last_gpu_sum = time.time()
        if cut: log(h[0], "OFF %d" % (off[h[0]] + len(data[:cut].encode())))
    # prefix in position order, checking the primecount counts at every boundary
    while alert is None and pos in bystart:
        cid = bystart[pos]
        a, b, idx0, K0, c, m, Lhi, Llo, first, last = sums[cid]
        if idx0 != idxp or K0 != Kp:
            alert = "count mismatch at id %d (a=%d): idx0 %d vs %d, K0 %d vs %d" % (cid, a, idx0, idxp, K0, Kp); break
        S0[a] = S
        S += (Lhi << 64) + Llo; idxp = idx0 + c; Kp = K0 + m; pos = b
    # S0 to every host holding a buffer for a chunk below pos
    by = {}
    for cid, v in sums.items():
        if cid in done or v[0] not in S0: continue
        for hn in sumhost.get(cid, ()):
            if (hn, cid) not in sent and hn in HN:
                s = S0[v[0]]
                by.setdefault(hn, []).append((cid, "%d %d %d" % (cid, s >> 64, s & (2**64 - 1))))
    # lead for the CPU reservations: GPU throughput times the CPU chunk turnaround
    now_ = time.time()
    win = min(600.0, max(60.0, now_ - t_start))
    grate = sum(ivl[c][1] - ivl[c][0] for c, t in sumt.items() if t > now_ - win and c in ivl and kind(ivl[c][2]) == "gpu") / win
    gpu_alive = any(h[3] == "gpu" for h in HOSTS) and now_ - last_gpu_sum < 600
    if gpu_alive and now_ - t_start < 600:
        grate = max(grate, 0.5 * sum(h[6] for h in HOSTS if h[3] == "gpu"))
    lead = int(grate * cpu_T * 1.3) if gpu_alive else 0
    # re-issue chunks whose host never produced a SUM
    for cid, v in ivl.items():
        a, b, hn, ta = v
        if ta <= 0 or a in bystart: continue
        limit = max(1800.0, 4 * cpu_T) if kind(hn) == "cpu" else 900.0
        if now_ - ta > limit:
            errs.append("%s re-issue id %d (%d, %d] from %s" % (time.strftime("%H:%M"), cid, a, b, hn))
            v[3] = -1.0                       # no longer counts as outstanding
            reissue.append((a, b))
    def push_s0(h):
        try: sh(h, "cat >> s0.log", "".join(x[1] + "\n" for x in by[h[0]])); return True
        except Exception as e: print(time.strftime("%H:%M:%S"), "push", e, flush=True); return False
    okp = dict(zip([h[0] for h in HOSTS if h[0] in by], POOL.map(push_s0, [h for h in HOSTS if h[0] in by])))
    for hn, ok in okp.items():
        if ok:
            for cid, _ in by[hn]: log(hn, "SENT %d" % cid)
    queued = []
    for h in HOSTS:
        try:
            outstanding = sum(1 for cid, v in ivl.items() if v[2] == h[0] and v[3] > 0 and v[0] not in bystart)
            new = []
            while outstanding < h[4]:
                if reissue:
                    a, b = reissue.pop(0)
                    if a in bystart: continue
                elif h[3] == "gpu" or lead == 0:
                    a = F; b = min(F + h[5], ahead[0][0] if ahead else F + h[5], BOUND)
                else:
                    lead_h = int(grate * host_T(h[0]) * 1.4)
                    tail = max([x[1] for x in ahead] + [F + lead_h])
                    a = tail; b = min(a + h[5], BOUND)
                if a >= BOUND or b <= a: break
                cid = nextid; nextid += 1
                new.append((cid, a, b)); add_interval(a, b)
                log(h[0], "ASSIGN2 %d %d %d %.0f" % (cid, a, b, time.time()))
                outstanding += 1
            if new: queued.append((h, "".join("%d %d %d\n" % x for x in new)))
        except Exception as e:
            print(time.strftime("%H:%M:%S"), "assign", e, flush=True)
    def push_q(hq):
        for attempt in range(5):
            try: sh(hq[0], "cat >> queue.log", hq[1]); return
            except Exception as e: print(time.strftime("%H:%M:%S"), "queue push", e, flush=True); time.sleep(2)
    list(POOL.map(push_q, queued))
    # all-done prefix: every chunk below it has DONE (its divisibility checks ran)
    while dprefix in ids_at and dprefix < pos:
        if not (ids_at[dprefix] & done): break
        v = sums[bystart[dprefix]]
        dprefix = v[1]; Kd = v[3] + v[5]
    with open("status.txt.tmp", "w") as st:
        st.write("%s  frontier %.6g  summed-prefix %.6g  all-done-prefix %.6g\n" % (
            time.strftime("%Y-%m-%d %H:%M:%S"), F, pos, dprefix))
        st.write("verified through p <= %d, k <= %d\n" % (dprefix, Kd))
        st.write("lead %.3g  gpu rate %.3g/s  cpu chunk turnaround %.0f s  reserved ahead %d  slowest per host: %s\n" % (lead, grate, cpu_T, len(ahead),
                 ", ".join("%s %.0f" % (hn, host_T(hn)) for hn in sorted(turn))))
        if alert: st.write("ALERT " + alert + "\n")
        for e in errs[-12:]: st.write("ERR " + e + "\n")
        per = {}
        for cid in done:
            if cid in ivl: per[ivl[cid][2]] = per.get(ivl[cid][2], 0) + (ivl[cid][1] - ivl[cid][0])
        st.write("done per host (numbers): %s\n" % ", ".join("%s %.3g" % kv for kv in sorted(per.items())))
        st.write("hits (k, q, chunk id) are final for q <= all-done-prefix:\n")
        for k in sorted(hits): st.write("  %d %d %d\n" % (k, hits[k][0], hits[k][1]))
    os.replace("status.txt.tmp", "status.txt")
    if dprefix >= BOUND: print("finished", flush=True); break
    time.sleep(max(1, POLL - (time.time() - t0)))
