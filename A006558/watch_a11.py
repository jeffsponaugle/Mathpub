#!/usr/bin/env python3
"""Exit (printing why) when the a(11) search completes or needs attention.

usage: watch_a11.py [remote_up=0|1]   (the remote state we last saw, so a change is reported)
"""
import os
import re
import subprocess
import sys
import time

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs", "a11")
NUNITS, SPLIT = 219231, 85301
REMOTE = "jbs@10.1.1.212"
SSH = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=8", "-o", "ControlMaster=auto",
       "-o", "ControlPath=/tmp/a6-ssh-%r@%h:%p", "-o", "ControlPersist=600"]
PAT = "a006558.* 8 2642166652554075"


def done_units():
    """Union of the four pass-1 done files (complete lines only)."""
    s = set()
    for f in ("done.txt", "done_gpu.txt", "done_remote_cpu.txt", "done_remote_gpu.txt"):
        p = os.path.join(D, f)
        if os.path.exists(p):
            s.update(int(x) for x in open(p).read().split("\n")[:-1] if x.strip().isdigit())
    return s


def run(cmd):
    """Run cmd with a 30 s timeout; return (exit code, stdout), or (-1, "") on error or timeout."""
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
        return r.returncode, r.stdout
    except Exception:
        return -1, ""


def say(msg, code):
    """Print why the watcher stops and exit with code; the background job's exit is what notifies the operator."""
    print(msg)
    sys.exit(code)


remote_was_up = len(sys.argv) > 1 and sys.argv[1] == "1"
while True:
    s = done_units()
    miss_lo = sum(1 for u in range(0, SPLIT) if u not in s)
    miss_hi = sum(1 for u in range(SPLIT, NUNITS) if u not in s)
    tag = f"(missing lower={miss_lo} upper={miss_hi})"
    if miss_lo + miss_hi == 0:
        say("COMPLETE: all units searched", 0)
    for f in ("progress.log", "progress_gpu.log", "progress_remote_cpu.log", "progress_remote_gpu.log"):
        p = os.path.join(D, f)
        if os.path.exists(p) and re.search(r"FATAL|GPU error|Abort|Segmentation", open(p).read()[-20000:]):
            say(f"ATTENTION: error in {f} {tag}", 2)
    _, loc = run(["pgrep", "-lf", PAT])
    lcpu = bool(re.search(r"\d+ \./a006558 8", loc))
    lgpu = "a006558_gpu 8" in loc
    rc, rem = run(SSH + [REMOTE, f"pgrep -lf '{PAT}'; echo ok"])
    remote_up = rc == 0 and "ok" in rem
    if remote_up != remote_was_up:
        say(f"REMOTE now {'reachable' if remote_up else 'unreachable'}; workers: "
            f"cpu={bool(re.search(r'[0-9]+ ./a006558 8', rem))} gpu={'a006558_gpu 8' in rem} {tag}", 3)
    if miss_lo > 50 and not lcpu:
        say(f"ATTENTION: local CPU worker gone with lower region unfinished {tag}", 2)
    if miss_hi > 50 and not lgpu:
        say(f"ATTENTION: local GPU worker gone with upper region unfinished {tag}", 2)
    if miss_hi == 0 and miss_lo > 50 and not lgpu:
        say(f"UPPER DONE: local GPU idle, lower region still has work {tag}", 4)
    if remote_up:
        if miss_lo > 50 and "a006558_gpu 8" not in rem:
            say(f"ATTENTION: remote GPU worker gone with lower region unfinished {tag}", 2)
        if miss_hi > 50 and not re.search(r"[0-9]+ ./a006558 8", rem):
            say(f"ATTENTION: remote CPU worker gone with upper region unfinished {tag}", 2)
    time.sleep(60)
