#!/usr/bin/env python3
"""Distribute the A174862 scan over CPU and GPU workers on several machines.

Range k = [BASE + k*U, BASE + (k+1)*U), S_k = S_BASE + sum_{j<k} D_j (mod 1e18).
  P1(k): range sum only (chunk sums cached in cs_k.txt on that host) -> D_k
  P2(k): full scan with known S_k (CPU reuses cached chunk sums; GPU is a single pass)
  F(k):  GPU single pass on a range with known S_k and no P1 yet -> hits and D_k together
Policy: CPUs do P1 at least LEAD ranges ahead of the scan frontier; GPUs take frontier
work (P2/F) first, else the nearest unclaimed P1. A GPU taking F over a CPU's running P1
preempts (kills) it. When two workers both sum a range, the sums are cross-checked.
Control files: coord.drain (finish current jobs, then exit), pause_<worker> (take no new jobs).
State persisted in coord_state.json; hits appended to hits_all.txt.
"""
import json, os, subprocess, sys, threading, time

M18 = 10**18
BASE = 10**13
S_BASE = 670513970349205634          # sum of p^2 over p < 1e13, mod 1e18 (studio block 1)
U = 5 * 10**13
CHUNK = 10**10
STOP = 10**17
RMIN = 11
LEAD = 24
HERE = os.path.dirname(os.path.abspath(__file__))
STATE = os.path.join(HERE, "coord_state.json")
HITS = os.path.join(HERE, "hits_all.txt")
LOG = os.path.join(HERE, "coord.log")
DRAIN = os.path.join(HERE, "coord.drain")

MACHINES = [
    # name, ssh target (None = local), remote dir, threads, nice, kind
    ("studio", "jeffsponauglejbs@10.1.10.6", "A174862", 22, 0, "cpu"),
    ("m5pro", "jbs@10.1.1.212", "A174862", 16, 0, "cpu"),
    ("local", None, HERE, 12, 10, "cpu"),
    ("studio-gpu", "jeffsponauglejbs@10.1.10.6", "A174862", 0, 0, "gpu"),
    ("m5pro-gpu", "jbs@10.1.1.212", "A174862", 0, 0, "gpu"),
    ("local-gpu", None, HERE, 0, 0, "gpu"),
]
MACH = {m[0]: m for m in MACHINES}
BIN = {"cpu": "./a174862", "gpu": "./gpu/a174862_gpu"}

lock = threading.Lock()
preempted = set()   # (worker name, k) whose job was killed on purpose


def log(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    with open(LOG, "a") as f:
        f.write(line + "\n")


st = json.load(open(STATE)) if os.path.exists(STATE) else {"ranges": {}}


def save():
    tmp = STATE + ".tmp"
    json.dump(st, open(tmp, "w"), indent=1)
    os.replace(tmp, STATE)


def R(k):
    return st["ranges"].setdefault(str(k), {"p1": None, "p2": None})


def owner(v):
    return v.split(":", 1)[1] if v and v.startswith("running:") else None


def run(m, cmd):
    name, host, d, _, nice, _ = m
    full = f"cd {d} && nice -n {nice} {cmd}"
    if host is None:
        p = subprocess.run(full, shell=True, capture_output=True, text=True)
    else:
        p = subprocess.run(["ssh", "-o", "ServerAliveInterval=30", host, full], capture_output=True, text=True)
    return p.returncode, p.stdout, p.stderr


def kill_job(m, pattern):
    if m[1] is None:
        subprocess.run(["pkill", "-f", pattern])
    else:
        subprocess.run(["ssh", m[1], f"pkill -f '{pattern}'"])


def fetch_csums(src, dst, k):
    """Copy cs_k.txt from machine src to machine dst (via local)."""
    fn = f"cs_{k}.txt"
    if (src[1], src[2]) == (dst[1], dst[2]):
        return
    local_tmp = os.path.join(HERE, "csums", fn)
    os.makedirs(os.path.dirname(local_tmp), exist_ok=True)
    if src[1] is None:
        subprocess.run(["cp", os.path.join(src[2], fn), local_tmp], check=True)
    else:
        subprocess.run(["scp", "-q", f"{src[1]}:{src[2]}/{fn}", local_tmp], check=True)
    if dst[1] is None:
        subprocess.run(["cp", local_tmp, os.path.join(dst[2], fn)], check=True)
    else:
        subprocess.run(["scp", "-q", local_tmp, f"{dst[1]}:{dst[2]}/{fn}"], check=True)


def pick(m):
    """Return (job type, k, S_k or None)."""
    nk = (STOP - BASE) // U
    fk = 0
    while R(fk)["p2"] == "done":
        fk += 1
    if m[5] == "gpu":
        s = S_BASE
        for k in range(nk):
            r = R(k)
            if r["p2"] is None:
                if r["p1"] == "done":
                    return ("P2", k, s)
                o = owner(r["p1"])
                if r["p1"] is None or MACH[o][5] == "cpu":
                    return ("F", k, s)
            if r["p1"] != "done":
                break
            s = (s + r["D"]) % M18
        for k in range(fk, nk):
            if R(k)["p1"] is None:
                return ("P1", k, None)
    else:
        for k in range(fk + LEAD, nk):
            if R(k)["p1"] is None:
                return ("P1", k, None)
    return None


def worker(m):
    name, host, d, T, _, kind = m
    exe = BIN[kind]
    while True:
        if os.path.exists(DRAIN):
            return
        if os.path.exists(os.path.join(HERE, "pause_" + name)):
            time.sleep(20)
            continue
        with lock:
            job = pick(m)
            if job is None:
                pass
            else:
                jt, k, S = job
                r = R(k)
                if jt == "P1":
                    r["p1"] = "running:" + name
                else:
                    r["p2"] = "running:" + name
                    if jt == "F":
                        o = owner(r["p1"])
                        if o is not None:
                            preempted.add((o, k))
                            kill_job(MACH[o], f"a174862 p1_{k}.st")
                            log(f"{name} F k={k} preempts {o} P1")
                        r["p1"] = "running:" + name
                save()
        if job is None:
            time.sleep(30)
            continue
        lo = BASE + k * U
        hi = lo + U
        t0 = time.time()
        if jt == "P1":
            cmd = (f"rm -f cs_{k}.txt p1_{k}.st && echo '{lo} 0' > p1_{k}.st && "
                   f"CSUMS=cs_{k}.txt {exe} p1_{k}.st {hi} {CHUNK} {U} {T} 0")
            rc, out, err = run(m, cmd)
            D = None
            for line in out.splitlines():
                if line.startswith("RANGE_END") and int(line.split()[1]) == hi:
                    D = int(line.split()[3])
            with lock:
                if rc == 0 and D is not None:
                    if r["p1"] == "done":
                        log(f"{name} P1 k={k} CROSSCHECK {'ok' if r['D'] == D else 'MISMATCH %d vs %d' % (D, r['D'])}")
                    else:
                        r["p1"] = "done"; r["D"] = D
                    r["p1host"] = name
                    log(f"{name} P1 k={k} [{lo},{hi}) D={D} {time.time()-t0:.0f}s")
                else:
                    if r["p1"] == "running:" + name:
                        r["p1"] = None
                    if (name, k) in preempted:
                        preempted.discard((name, k)); rc = 0
                        log(f"{name} P1 k={k} preempted after {time.time()-t0:.0f}s")
                    else:
                        log(f"{name} P1 k={k} FAILED rc={rc} err={err[-500:]}")
                save()
        else:
            try:
                if kind == "cpu":
                    fetch_csums(MACH[r["p1host"]], m, k)
                cmd = (f"echo '{lo} {S}' > p2_{k}.st && "
                       f"CSUMS=cs_{k}.txt {exe} p2_{k}.st {hi} {CHUNK} {U} {T} {RMIN}")
                rc, out, err = run(m, cmd)
            except Exception as e:
                rc, out, err = -1, "", str(e)
            ok = rc == 0 and f"block done pos={hi} " in err and "loaded" in err
            with lock:
                if ok:
                    hits = [l for l in out.splitlines() if l.startswith("HIT")]
                    with open(HITS, "a") as f:
                        for h in hits:
                            f.write(h + f" range={k}\n")
                    r["p2"] = "done"
                    endS = [l for l in err.splitlines() if l.startswith("block done")][-1]
                    Dk = (int(endS.split("S=")[1].split()[0]) - S) % M18
                    if r["p1"] == "done":
                        if r["D"] != Dk:
                            log(f"{name} {jt} k={k} CROSSCHECK MISMATCH D={Dk} vs {r['D']}")
                    else:
                        r["p1"] = "done"; r["D"] = Dk; r["p1host"] = name
                    log(f"{name} {jt} k={k} [{lo},{hi}) hits={len(hits)} {time.time()-t0:.0f}s | {endS}")
                    for h in hits:
                        log("   " + h)
                else:
                    r["p2"] = None
                    if r["p1"] == "running:" + name:
                        r["p1"] = None
                    log(f"{name} {jt} k={k} FAILED rc={rc} err={err[-500:]}")
                save()
        if rc != 0:
            time.sleep(60)


if __name__ == "__main__":
    if os.path.exists(DRAIN):
        os.remove(DRAIN)
    for k, r in st["ranges"].items():   # forget jobs left "running" by a previous instance
        if r["p1"] and r["p1"].startswith("running"): r["p1"] = None
        if r["p2"] and r["p2"].startswith("running"): r["p2"] = None
    save()
    log("coordinator start")
    only = sys.argv[1:]
    ths = [threading.Thread(target=worker, args=(m,)) for m in MACHINES if not only or m[0] in only]
    for t in ths: t.start()
    for t in ths: t.join()
    log("coordinator exit (drained)")
