#!/usr/bin/env python3
"""GPU host driver for A263541: gpu_driver.py BINARY [ARGS...], run in the work dir.

Bridges the coordinator's files to one long-running GPU process: queue.log lines
"id a b" become "C id a b", s0.log lines "id hi lo" become "S id hi lo", and the
process's output lines (SUM/HIT/DONE/ERR) are appended to results.log.
If the process dies it is restarted and every unfinished chunk is sent again.
"""
import os, subprocess, sys, threading, time

res = open("results.log", "a", buffering=1)
lock = threading.Lock()
done = set()
if os.path.exists("results.log"):
    for ln in open("results.log"):
        f = ln.split()
        if len(f) >= 2 and f[0] == "DONE": done.add(int(f[1]))

def pump(p):
    for ln in p.stdout:
        f = ln.split()
        if not f: continue
        with lock:
            res.write(ln if ln.endswith("\n") else ln + "\n")
            if f[0] == "DONE": done.add(int(f[1]))

def tail(fn, pos):
    if not os.path.exists(fn): return pos, []
    with open(fn) as f:
        f.seek(pos); data = f.read()
    cut = data.rfind("\n") + 1
    return pos + len(data[:cut].encode()), data[:cut].split("\n")[:-1]

chunks = {}; s0 = {}
qpos = spos = 0
p = None
while True:
    if p is None or p.poll() is not None:
        if p is not None:
            with lock: res.write("ERR -1 gpu process exited with %d, restarting\n" % p.returncode)
            time.sleep(5)
        p = subprocess.Popen(sys.argv[1:], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
        threading.Thread(target=pump, args=(p,), daemon=True).start()
        for cid in sorted(chunks):
            if cid not in done:
                p.stdin.write("C %d %d %d\n" % (cid, chunks[cid][0], chunks[cid][1]))
                if cid in s0: p.stdin.write("S %d %s\n" % (cid, s0[cid]))
        p.stdin.flush()
    qpos, ql = tail("queue.log", qpos)
    spos, sl = tail("s0.log", spos)
    try:
        for ln in ql:
            f = ln.split()
            cid = int(f[0])
            if cid in chunks or cid in done: continue
            chunks[cid] = (int(f[1]), int(f[2]))
            p.stdin.write("C %d %s %s\n" % (cid, f[1], f[2]))
        for ln in sl:
            f = ln.split()
            cid = int(f[0])
            if cid in s0: continue
            s0[cid] = f[1] + " " + f[2]
            if cid in chunks and cid not in done: p.stdin.write("S %d %s\n" % (cid, s0[cid]))
        p.stdin.flush()
    except BrokenPipeError:
        pass
    time.sleep(1)
