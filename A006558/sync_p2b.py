#!/usr/bin/env python3
"""Pass 2, helping phase: every 10 s
  - pull the M5's pass-2 done/run/progress files into runs/a11_pass2/ (atomic replace)
  - push exclude_m5.txt = this Mac's pass-2 share + every unit this Mac has finished,
    so the M5 workers skip units the local workers have taken (atomic replace on the M5).
Only complete, newline-terminated lines are ever used."""
import io
import os
import subprocess
import tarfile
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
L = os.path.join(ROOT, "runs", "a11_pass2")
REMOTE = "jbs@10.1.1.212"
RDIR = "src/math/A006558/runs/a11_pass2"
SSH = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", "-o", "ControlMaster=auto",
       "-o", "ControlPath=/tmp/a6-ssh-%r@%h:%p", "-o", "ControlPersist=600", REMOTE]
PULL = ["done_m5_cpu.txt", "done_m5_gpu.txt", "runs_m5_cpu.txt", "runs_m5_gpu.txt",
        "progress_m5_cpu.log", "progress_m5_gpu.log"]


def complete_units(path):
    """Unit indices in a done or exclude file, from complete newline-terminated lines only, so a half-copied number is never used."""
    if not os.path.exists(path):
        return set()
    return {int(x) for x in open(path).read().split("\n")[:-1] if x.strip().isdigit()}


base = complete_units(os.path.join(L, "exclude_m5_base.txt"))
while True:
    try:
        r = subprocess.run(SSH + [f"cd {RDIR} && tar cf - $(ls {' '.join(PULL)} 2>/dev/null)"],
                           capture_output=True, timeout=60)
        if r.returncode == 0 and r.stdout:
            with tarfile.open(fileobj=io.BytesIO(r.stdout)) as t:
                for m in t.getmembers():
                    if m.name in PULL:
                        data = t.extractfile(m).read()
                        tmp = os.path.join(L, "." + m.name + ".tmp")
                        open(tmp, "wb").write(data)
                        os.replace(tmp, os.path.join(L, m.name))
        excl = base | complete_units(os.path.join(L, "done_local_cpu.txt")) | complete_units(os.path.join(L, "done_local_gpu.txt"))
        payload = "".join(f"{u}\n" for u in sorted(excl)).encode()
        subprocess.run(SSH + [f"cd {RDIR} && cat > .exclude_m5.tmp && mv .exclude_m5.tmp exclude_m5.txt"],
                       input=payload, capture_output=True, timeout=60)
    except Exception as e:
        print("sync error:", e, flush=True)
    time.sleep(10)
