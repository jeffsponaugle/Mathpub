#!/usr/bin/env python3
"""Per-host driver for A263541. Run in the work dir: driver.py NTHREADS MAXWAIT

The coordinator appends "id a b" lines to queue.log and "id hi lo" lines to s0.log.
The driver runs ./chunk on each queued chunk (up to NTHREADS sieving at once) and appends
"SUM id ...", "HIT id k q", "DONE id" and "ERR id ..." lines to results.log.
A finished sieve keeps its buffer while it waits for S0 if fewer than MAXWAIT are waiting;
otherwise it is dropped, and once S0 arrives the chunk is run again in one shot
(./chunk a b seq hi lo). So the host never stalls on S0, at worst it sieves twice.
Restarting is safe: unfinished chunks are taken up again from queue.log and s0.log.
"""
import os, subprocess, sys, threading, time

NT, MAXWAIT = int(sys.argv[1]), int(sys.argv[2])
lock = threading.Lock()
res = open("results.log", "a", buffering=1)
s0 = {}                    # id -> "hi lo"
s0_ev = {}                 # id -> Event
sieving = set(); waiting = set(); recheck = {}   # recheck: id -> (a, b), buffer dropped
done = set()
if os.path.exists("results.log"):
    for ln in open("results.log"):
        f = ln.split()
        if len(f) >= 2 and f[0] == "DONE": done.add(int(f[1]))

def emit(s):
    with lock:
        res.write(s + "\n")

def run(cid, a, b):
    try:
        p = subprocess.Popen(["./chunk", str(a), str(b)], stdin=subprocess.PIPE,
                             stdout=subprocess.PIPE, text=True, bufsize=1)
        ln = p.stdout.readline().split()
        if not ln or ln[0] != "SUM": raise RuntimeError("bad SUM " + " ".join(ln))
        emit("SUM %d %s" % (cid, " ".join(ln[1:])))
        with lock:
            sieving.discard(cid)
            keep = cid in s0 or len(waiting) < MAXWAIT
            if keep: waiting.add(cid)
            else: recheck[cid] = (a, b)
        if not keep:
            p.kill(); p.wait(); return
        s0_ev[cid].wait()
        p.stdin.write(s0[cid] + "\n"); p.stdin.flush()
        for ln in p.stdout:
            f = ln.split()
            if f[0] == "HIT": emit("HIT %d %s %s" % (cid, f[1], f[2]))
            elif f[0] == "DONE": emit("DONE %d" % cid)
        if p.wait() != 0: emit("ERR %d exit %d" % (cid, p.returncode))
    except Exception as e:
        emit("ERR %d %r" % (cid, e))
    finally:
        with lock:
            sieving.discard(cid); waiting.discard(cid)

def run_check(cid, a, b):
    """one-shot rerun with a known S0 (the buffer was dropped)"""
    try:
        hi, lo = s0[cid].split()
        out = subprocess.run(["./chunk", str(a), str(b), "seq", hi, lo], capture_output=True, text=True).stdout
        for ln in out.split("\n"):
            f = ln.split()
            if not f: continue
            if f[0] == "HIT": emit("HIT %d %s %s" % (cid, f[1], f[2]))
            elif f[0] == "DONE": emit("DONE %d" % cid)
    except Exception as e:
        emit("ERR %d %r" % (cid, e))
    finally:
        with lock: sieving.discard(cid)

def tail(fn, pos):
    if not os.path.exists(fn): return pos, []
    with open(fn) as f:
        f.seek(pos); data = f.read()
    cut = data.rfind("\n") + 1
    return pos + len(data[:cut].encode()), data[:cut].split("\n")[:-1]

qpos = spos = 0
pending = []
seen = set()
while True:
    qpos, ql = tail("queue.log", qpos)
    for ln in ql:
        f = ln.split()
        if f and f[0] == "QUIT": sys.exit(0)
        cid = int(f[0])
        if cid not in seen and cid not in done:
            seen.add(cid); pending.append((cid, int(f[1]), int(f[2])))
            s0_ev[cid] = threading.Event()
            if cid in s0: s0_ev[cid].set()
    spos, sl = tail("s0.log", spos)
    for ln in sl:
        f = ln.split()
        cid = int(f[0])
        if cid not in s0:                      # S0 may arrive before the queue line
            s0[cid] = f[1] + " " + f[2]
            if cid in s0_ev: s0_ev[cid].set()
    while True:
        with lock:
            if len(sieving) >= NT: break
            ready = [c for c in recheck if c in s0]
            if ready:
                cid = min(ready); a, b = recheck.pop(cid); sieving.add(cid)
                job = (run_check, cid, a, b)
            elif pending:
                cid, a, b = pending.pop(0); sieving.add(cid)
                job = (run, cid, a, b)
            else: break
        threading.Thread(target=job[0], args=job[1:], daemon=True).start()
    time.sleep(1)
