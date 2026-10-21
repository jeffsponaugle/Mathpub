#!/usr/bin/env python3
"""coord.py: distribute the A174862 search over the CPU and GPU workers of several machines.

THEORY OF OPERATION
-------------------
The search needs, for every prime p, the running sum S(p) = sum of q^2 over primes q <= p (mod 10^18).
A prefix sum is sequential, so the line is cut into ranges k = [BASE + k*U, BASE + (k+1)*U)
(U = 5e13) and S is chained across them:

    S_k = S_BASE + sum_{j<k} D_k   (mod 10^18),   D_k = sum of p^2 over primes in range k.

Each range needs two things: its sum D_k, and a scan that tests every prefix sum against S_k. Jobs:
  P1(k)  range sum only: ./a174862 or ./gpu/a174862_gpu with record_min 0. Prints D_k and leaves
         per-chunk sums in cs_k.txt on the worker's host.
  P2(k)  full scan of range k starting from the known S_k. A CPU reuses the cached chunk sums (so
         only its second pass runs); a GPU does its single pass anyway.
  F(k)   a GPU single pass on a range whose S_k is known but whose P1 is not done: hits and D_k at once.
A P2/F can only start once every earlier range has its D. GPUs therefore work at the "frontier"
(the first ranges whose S_k is known), while CPUs pre-compute P1 sums at least LEAD ranges ahead, so
that several frontier ranges become scannable in parallel.

Scheduling (pick):
  GPU: the earliest scannable range: P2 if its P1 is done, else F. If a CPU is still running that
       range's P1, it is preempted (killed). With nothing scannable, P1 on the nearest unclaimed range.
  CPU: P1 on the first unclaimed range at least LEAD ranges beyond the frontier.
Cross-checks: whenever a range is summed twice (P1 and P2/F, or an injected sum) the two D values
must agree. On a disagreement the range is reset and recomputed; on a repeat it is held ("halt"),
the frontier stops there and the log says so. A range is "done" only when its scan has finished
and nothing contradicts its sum.

Workers (MACHINES) are (name, host, dir, threads, nice, kind):
  host None    run on this machine (the coordinator host)
  host "user@h" run over ssh (key auth; the remote dir holds the binaries)
  host "PULL"  the machine cannot be reached by ssh, so it runs laptop_agent.py, which polls JOBDIR
               on this host: <name>.job (cmd), <name>.result (rc/out/err), <name>.ready (heartbeat).
               Work is only assigned while the heartbeat is fresh; a stale agent's job is released.
The configuration below is for running ON THE STUDIO (where it ran from 2026-10-12 22:15).

Files (in HERE): coord_state.json (state, rewritten atomically), coord.log, hits_all.txt (every
HIT line, tagged with its range). Control files:
  coord.drain    every worker exits after its current job; then the coordinator exits
  pause_<name>   that worker takes no new jobs
  inject_d.json  range sums recovered outside the coordinator (import_csums.py); merged at the next pick
Restart rules: jobs still "running" in the state file are forgotten at start-up and get re-run. Stop
the coordinator with coord.drain, or kill it AND the worker processes (match "^./a174862" on each
host; a plain `pkill -f` on this host would also hit the ssh clients of remote jobs).
"""
import json, os, subprocess, sys, threading, time

M18 = 10**18
BASE = 10**13
S_BASE = 670513970349205634          # sum of p^2 over primes p < 1e13, mod 1e18 (sequential CPU scan)
U = 5 * 10**13                       # range width
CHUNK = 10**10                       # chunk width inside a range (unit of cs_k.txt)
STOP = 10**17
RMIN = 11                            # report primes with >= RMIN trailing zeros
LEAD = 24                            # CPU P1 jobs stay at least this many ranges ahead of the frontier
HERE = os.path.dirname(os.path.abspath(__file__))
STATE = os.path.join(HERE, "coord_state.json")
HITS = os.path.join(HERE, "hits_all.txt")
LOG = os.path.join(HERE, "coord.log")
DRAIN = os.path.join(HERE, "coord.drain")
INJECT = os.path.join(HERE, "inject_d.json")    # externally recovered range sums {k: {"D": .., "host": ..}}
JOBDIR = os.path.join(HERE, "jobs")             # pull workers: <name>.job / <name>.result / <name>.ready
PULL_STALE = 180                                # agent heartbeat older than this => agent unavailable
PULL_TIMEOUT = 3600                             # longest a pulled job may take
NK = -(-(STOP - BASE) // U)                     # number of ranges (the last one may be shorter)

MACHINES = [
    # name, ssh target (None = this machine), dir, threads, nice, kind
    ("studio", None, HERE, 22, 0, "cpu"),
    ("m5pro", "jbs@10.1.1.212", "A174862", 16, 0, "cpu"),
    ("studio-gpu", None, HERE, 0, 0, "gpu"),
    ("m5pro-gpu", "jbs@10.1.1.212", "A174862", 0, 0, "gpu"),
    # the M4 Max laptop pulls GPU jobs itself (laptop_agent.py there; no ssh into the laptop needed)
    ("laptop-gpu", "PULL", "/Users/jbs/src/math/A174862", 0, 0, "gpu"),
]
MACH = {m[0]: m for m in MACHINES}
BIN = {"cpu": "./a174862", "gpu": "./gpu/a174862_gpu"}

lock = threading.Lock()   # guards st, preempted, and the state/log/hits files
preempted = set()         # (worker name, k) whose P1 was killed on purpose (not a failure)


def log(msg):
    """Append a timestamped line to coord.log."""
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    with open(LOG, "a") as f:
        f.write(line + "\n")


# Per range (key str(k)): p1/p2 = None | "running:<worker>" | "done" (p2 also "halt"),
# D = range sum mod 1e18 once known, p1host = worker whose cs_k.txt holds the chunk sums,
# mismatch = number of failed cross-checks.
st = json.load(open(STATE)) if os.path.exists(STATE) else {"ranges": {}}


def save():
    """Atomically rewrite coord_state.json (call with lock held)."""
    tmp = STATE + ".tmp"
    json.dump(st, open(tmp, "w"), indent=1)
    os.replace(tmp, STATE)


def R(k):
    """State record of range k (created on first use)."""
    return st["ranges"].setdefault(str(k), {"p1": None, "p2": None})


def bounds(k):
    """[lo, hi) of range k (the last range is clipped at STOP)."""
    lo = BASE + k * U
    return lo, min(lo + U, STOP)


def owner(v):
    """Worker name from a "running:<worker>" claim, else None."""
    return v.split(":", 1)[1] if v and v.startswith("running:") else None


def purge_hits(k):
    """Remove range k's lines from hits_all.txt (its scan is no longer trusted)."""
    if not os.path.exists(HITS):
        return
    tag = f" range={k}\n"
    lines = [l for l in open(HITS) if not l.endswith(tag)]
    with open(HITS + ".tmp", "w") as f:
        f.writelines(lines)
    os.replace(HITS + ".tmp", HITS)


def reset_range(k, why):
    """A cross-check failed: forget everything about range k (including any hits it reported) so
    it is recomputed from scratch; after a repeat failure hold it ("halt") so neither the frontier
    nor the chain of sums can pass it unnoticed (call with lock held)."""
    purge_hits(k)
    r = R(k)
    r["mismatch"] = r.get("mismatch", 0) + 1
    r["p1"] = None
    r.pop("D", None)
    if r["mismatch"] >= 2:
        r["p2"] = "halt"
        log(f"k={k} {why}: second mismatch, range HALTED; needs manual attention")
    else:
        r["p2"] = None
        log(f"k={k} {why}: range reset for recomputation")


def agent_alive(name):
    """True if the pull agent for this worker sent a heartbeat within PULL_STALE seconds."""
    try:
        return time.time() - os.path.getmtime(os.path.join(JOBDIR, name + ".ready")) < PULL_STALE
    except OSError:
        return False


def run_pull(m, cmd):
    """Hand a job to a pull agent through files in JOBDIR and wait for its result.
    Returns (rc, stdout, stderr); rc = -1 if the agent went away or the job timed out."""
    name = m[0]
    os.makedirs(JOBDIR, exist_ok=True)
    job, res = os.path.join(JOBDIR, name + ".job"), os.path.join(JOBDIR, name + ".result")
    jid = str(int(time.time() * 1000))
    if os.path.exists(res):
        os.remove(res)
    json.dump({"id": jid, "cmd": cmd}, open(job + ".tmp", "w"))
    os.replace(job + ".tmp", job)
    t0 = time.time()
    while True:
        time.sleep(5)
        if os.path.exists(res):
            try:
                r = json.load(open(res))
            except Exception:
                r = {}
            if r.get("id") == jid:
                os.remove(res)
                os.remove(job)
                return r["rc"], r["out"], r["err"]
        if not agent_alive(name) or time.time() - t0 > PULL_TIMEOUT:
            if os.path.exists(job):
                os.remove(job)
            return -1, "", "pull agent went away or timed out"


def run(m, cmd):
    """Run a shell command for worker m (locally, over ssh, or via its pull agent), in its dir.
    Returns (rc, stdout, stderr); never raises."""
    name, host, d, _, nice, _ = m
    if host == "PULL":
        return run_pull(m, cmd)
    full = f"cd {d} && {cmd}"
    try:
        if host is None:
            p = subprocess.run(full, shell=True, capture_output=True, text=True)
        else:
            p = subprocess.run(["ssh", "-o", "ServerAliveInterval=30", host, full], capture_output=True, text=True)
        return p.returncode, p.stdout, p.stderr
    except Exception as e:
        return -1, "", f"run failed: {e}"


def kill_job(m, k):
    """Kill worker m's running P1 job for range k. The pattern is anchored to the scanner binary,
    so it cannot match the shells or ssh clients whose command lines merely contain it."""
    pattern = f"^\\./a174862 p1_{k}\\.st "
    if m[1] is None:
        subprocess.run(["pkill", "-f", pattern])
    elif m[1] != "PULL":
        subprocess.run(["ssh", m[1], f"pkill -f '{pattern}'"])


def fetch_csums(src, dst, k):
    """Copy cs_k.txt (P1 chunk sums) from worker src's host to worker dst's host, via this host.
    Needed only when a CPU runs P2 on a range summed elsewhere (the current policy never does)."""
    fn = f"cs_{k}.txt"
    if (src[1], src[2]) == (dst[1], dst[2]):
        return
    if "PULL" in (src[1], dst[1]):
        raise RuntimeError(f"cannot copy {fn} to or from a pull-only host")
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


def apply_injections():
    """Merge inject_d.json (written by import_csums.py) into the state (call with lock held).
    The file is first renamed away, so a concurrent writer starts a fresh file instead of losing data;
    entries for ranges whose P1 is still running are put back for a later attempt."""
    if not os.path.exists(INJECT):
        return
    taken = INJECT + ".taken"
    try:
        os.replace(INJECT, taken)
        inj = json.load(open(taken))
    except Exception:
        return
    os.remove(taken)
    keep = {}
    for k, v in inj.items():
        r = R(int(k))
        if r["p1"] == "done":
            if r["D"] == v["D"]:
                log(f"inject k={k} CROSSCHECK ok")
            else:
                reset_range(int(k), f"inject CROSSCHECK MISMATCH {v['D']} vs {r['D']}")
        elif r["p1"] is None:
            r["p1"] = "done"; r["D"] = v["D"]; r["p1host"] = v["host"]
            log(f"inject k={k} D={v['D']} from {v['host']}")
        else:
            keep[k] = v                       # P1 still running: retry at a later pick
    if keep:
        if os.path.exists(INJECT):
            try:
                keep.update(json.load(open(INJECT)))
            except Exception:
                pass
        json.dump(keep, open(INJECT + ".tmp", "w"))
        os.replace(INJECT + ".tmp", INJECT)
    save()


def pick(m):
    """Choose the next job for worker m: (job type, k, S_k or None), or None (call with lock held)."""
    apply_injections()
    nk = NK
    fk = 0                                     # frontier: first range whose scan is not done
    while fk < nk and R(fk)["p2"] == "done":
        fk += 1
    if m[5] == "gpu":
        # Walk the chain of known sums: S_k is known while every earlier range has its D.
        s = S_BASE
        for k in range(nk):
            r = R(k)
            if r["p2"] == "halt":
                break
            if r["p2"] is None:
                if r["p1"] == "done":
                    return ("P2", k, s)
                o = owner(r["p1"])
                # F (preempting a CPU's P1 if needed), except after a failed cross-check: then the
                # range must again be computed twice (P1 + P2) so the new sum is cross-checked too.
                if not r.get("mismatch") and (r["p1"] is None or MACH[o][5] == "cpu"):
                    return ("F", k, s)
            if r["p1"] != "done":
                break
            s = (s + r["D"]) % M18
        for k in range(fk, nk):
            if R(k)["p1"] is None and R(k)["p2"] != "halt":
                return ("P1", k, None)
    else:
        for k in range(fk + LEAD, nk):
            if R(k)["p1"] is None and R(k)["p2"] != "halt":
                return ("P1", k, None)
    return None


def worker(m):
    """Loop for one worker: claim a job under the lock, run it without the lock, record the result."""
    name, host, d, T, nice, kind = m
    exe = (f"nice -n {nice} " if nice else "") + BIN[kind]   # nice applies to the scanner itself
    while True:
        if os.path.exists(DRAIN):
            return
        if os.path.exists(os.path.join(HERE, "pause_" + name)) or (host == "PULL" and not agent_alive(name)):
            time.sleep(20)
            continue
        victim = None                          # a CPU P1 to preempt (killed after the lock is released)
        with lock:
            job = pick(m)
            if job is None and all(R(j)["p2"] == "done" for j in range(NK)):
                return                         # everything up to STOP is scanned
            if job is not None:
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
                            victim = MACH[o]
                            log(f"{name} F k={k} preempts {o} P1")
                        r["p1"] = "running:" + name
                save()
        if job is None:
            time.sleep(30)
            continue
        if victim is not None:
            kill_job(victim, k)
        try:
            rc = run_job(m, name, kind, exe, T, jt, k, S, r)
        except Exception as e:                 # never leave a range claimed by a dead job
            rc = -1
            with lock:
                if r["p1"] == "running:" + name:
                    r["p1"] = None
                if r["p2"] == "running:" + name:
                    r["p2"] = None
                log(f"{name} {jt} k={k} INTERNAL ERROR {e!r}")
                save()
        if rc != 0:
            time.sleep(60)


def run_job(m, name, kind, exe, T, jt, k, S, r):
    """Run one claimed job (P1, P2 or F) for worker m and record its outcome; returns the exit code."""
    lo, hi = bounds(k)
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
                preempted.discard((name, k))   # finished before a preemption kill landed
                if r["p1"] == "done":          # an F already summed this range: cross-check
                    if r["D"] == D:
                        log(f"{name} P1 k={k} CROSSCHECK ok")
                    else:
                        reset_range(k, f"P1 CROSSCHECK MISMATCH {D} vs {r['D']}")
                else:
                    r["p1"] = "done"; r["D"] = D; r["p1host"] = name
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
        return rc
    try:
        if kind == "cpu":
            fetch_csums(MACH[r["p1host"]], m, k)
        cmd = (f"echo '{lo} {S}' > p2_{k}.st && "
               f"CSUMS=cs_{k}.txt {exe} p2_{k}.st {hi} {CHUNK} {U} {T} {RMIN}")
        rc, out, err = run(m, cmd)
    except Exception as e:
        rc, out, err = -1, "", str(e)
    # Success needs a clean exit, the final "block done" at the range end, and the "loaded" line
    # (proof that a CPU found its chunk-sum cache; the GPU always prints it).
    ok = rc == 0 and f"block done pos={hi} " in err and "loaded" in err
    with lock:
        if ok:
            endS = [l for l in err.splitlines() if l.startswith("block done")][-1]
            Dk = (int(endS.split("S=")[1].split()[0]) - S) % M18
            if r["p1"] == "done" and r["D"] != Dk:
                reset_range(k, f"{name} {jt} CROSSCHECK MISMATCH D={Dk} vs {r['D']}")
            else:
                hits = [l for l in out.splitlines() if l.startswith("HIT")]
                with open(HITS, "a") as f:
                    for h in hits:
                        f.write(h + f" range={k}\n")
                r["p2"] = "done"
                if r["p1"] != "done":
                    r["p1"] = "done"; r["D"] = Dk; r["p1host"] = name
                log(f"{name} {jt} k={k} [{lo},{hi}) hits={len(hits)} {time.time()-t0:.0f}s | {endS}")
                for h in hits:
                    log("   " + h)
        else:
            if rc == 0:
                rc = -1                        # a "successful" exit without the expected output
            r["p2"] = None
            if r["p1"] == "running:" + name:
                r["p1"] = None
            log(f"{name} {jt} k={k} FAILED rc={rc} err={err[-500:]}")
        save()
    return rc


if __name__ == "__main__":
    if os.path.exists(DRAIN):
        os.remove(DRAIN)
    for k, r in st["ranges"].items():   # forget jobs left "running" by a previous instance
        if r["p1"] and r["p1"].startswith("running"): r["p1"] = None
        if r["p2"] and r["p2"].startswith("running"): r["p2"] = None
    save()
    log("coordinator start")
    only = sys.argv[1:]                 # optional: run only the named workers
    ths = [threading.Thread(target=worker, args=(m,)) for m in MACHINES if not only or m[0] in only]
    for t in ths: t.start()
    for t in ths: t.join()
    log("coordinator exit (drained)")
