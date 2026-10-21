#!/usr/bin/env python3
"""Pass 2 watcher: exit (printing why) when a machine finishes its share, all is done,
a worker dies with work left, or the M5 becomes unreachable."""
import os, re, subprocess, sys, time
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs", "a11_pass2")
NUNITS = 219231
REMOTE = "jbs@10.1.1.212"
SSH = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=8", "-o", "ControlMaster=auto",
       "-o", "ControlPath=/tmp/a6-ssh-%r@%h:%p", "-o", "ControlPersist=600"]
PAT = "a006558.* 8 2642166652554075"
def units(*fs):
    """Union of the unit indices in the given pass-2 files (complete lines only)."""
    s = set()
    for f in fs:
        p = os.path.join(B, f)
        if os.path.exists(p):
            s.update(int(x) for x in open(p).read().split("\n")[:-1] if x.strip().isdigit())
    return s
m5set = units("exclude_local.txt")            # units assigned to the M5
locset = set(range(NUNITS)) - m5set
fails = 0
while True:
    done = units("done_local_cpu.txt", "done_local_gpu.txt", "done_m5_cpu.txt", "done_m5_gpu.txt")
    left_loc, left_m5 = len(locset - done), len(m5set - done)
    tag = f"(left: local share {left_loc}, M5 share {left_m5})"
    if left_loc + left_m5 == 0:
        print("PASS 2 COMPLETE", tag); sys.exit(0)
    try:
        loc = subprocess.run(["pgrep", "-lf", PAT], capture_output=True, text=True, timeout=20).stdout
        r = subprocess.run(SSH + [REMOTE, f"pgrep -lf '{PAT}'; echo ok"], capture_output=True, text=True, timeout=30)
        rem_ok, rem = (r.returncode == 0 and "ok" in r.stdout), r.stdout
    except Exception:
        rem_ok, rem = False, ""
    fails = 0 if rem_ok else fails + 1
    if fails >= 3:
        print("M5 UNREACHABLE for 3 checks", tag); sys.exit(3)
    lw = (bool(re.search(r"\d+ \./a006558 8", loc)), "a006558_gpu 8" in loc)
    final_phase = len(sys.argv) > 1 and sys.argv[1] == "final"
    if not final_phase and left_loc == 0 and not any(lw):
        print("LOCAL SHARE DONE: local workers idle", tag); sys.exit(4)
    if final_phase and not any(lw) and left_m5 > 2000:
        print("LOCAL HELPERS DONE early: M5 still has work", tag); sys.exit(4)
    if left_loc > 50 and not all(lw):
        print(f"ATTENTION: local worker gone cpu={lw[0]} gpu={lw[1]}", tag); sys.exit(2)
    if rem_ok and left_m5 > 50 and not (re.search(r"\d+ \./a006558 8", rem) and "a006558_gpu 8" in rem):
        print("ATTENTION: M5 worker gone", tag); sys.exit(2)
    time.sleep(60)
