#!/usr/bin/env python3
"""Watch the shared run above 1.5e16 (runq.sh on every worker) and exit when something is worth a look.

    ./watch_frontier.py MILESTONE "YYYY-MM-DD HH:MM" [--once]

Exits, with one summary, as soon as
  - the workers together have logged every unit of [1.5e16, MILESTONE) (e.g. 3e16); the units of
    the MacBook's own slices (queues/queue.mac, the first is [9.5e16, 1e17)) in ./mac.log count too;
  - a worker has an error line or a rejected GPU unit in its log;
  - a worker's log has not grown for 25 minutes, its run or its queue runner is gone, its queue
    is used up, or it cannot be reached (seen on consecutive polls, so a blip does not count);
  - a worker's hottest sensor reads 100 C or more on two polls in a row (a DGX Spark switches
    itself off at 104 C; it ran at 89 to 96 C on 2026-12-06 with all cores and the GPU busy);
  - the time limit is reached.
It only reads: one short ssh command per worker every five minutes.  --once prints the state
after a single poll.  The count of units is a trigger, not a proof: `./collect.sh` and
`./audit_counts.py` say what is verified.  Since 11 Dec 2026 it runs on the Studio, which is a
worker too: its own state is read directly, not over ssh (here()).
"""
import getpass
import socket
import subprocess
import sys
import time

UNIT = 10**11
START = 15 * 10**15
HOT = 100.0                  # degrees C
MAC_FIRST = (95 * 10**15, 10**17)        # the first slice of the MacBook this script runs on (mac.log)
WORKERS = [
    ("atom1", "jbs@10.1.30.36"), ("atom2", "jbs@10.1.30.37"), ("atom3", "jbs@10.1.30.38"), ("atom4", "jbs@10.1.30.39"),
    ("m5", "jbs@10.1.1.212"), ("studio", "jeffsponauglejbs@10.1.10.6"),
    ("mathx-a", "jbs@10.1.30.41"), ("mathx-b", "jbs@10.1.30.41"),
]
REMOTE = ("cd ~/gapgap/run && { echo \"E=$(grep -c '^E ' @N@.log)\"; echo \"GPUC=$(grep -c '^# gpu' @N@.log)\"; "
          "echo \"AGE=$(( $(date +%s) - $(stat -c %Y @N@.log 2>/dev/null || stat -f %m @N@.log) ))\"; "
          "kill -0 $(cat @N@.run.pid 2>/dev/null) 2>/dev/null && echo RUN=1 || echo RUN=0; "
          "kill -0 $(cat @N@.queue.pid 2>/dev/null) 2>/dev/null && echo RUNNER=1 || echo RUNNER=0; "
          "tail -1 @N@.queue.out 2>/dev/null | grep -q 'queue used up' && echo IDLE=1 || echo IDLE=0; "
          "echo \"POS=$(cat @N@.queue.pos 2>/dev/null || echo 0)\"; "
          "echo \"TEMP=$(cat /sys/class/thermal/thermal_zone*/temp 2>/dev/null | sort -n | tail -1)\"; "
          "echo \"CNT=$(awk -v a=@A@ -v b=@B@ '/^U /{v=substr($2,4)+0; if(v>=a && v<b) n++} END{print n+0}' @N@.log)\"; }")


def here(target):
    """Whether an ssh target is this machine (the Studio runs this script and is a worker too)."""
    user, host = target.split("@")
    if user != getpass.getuser():
        return False
    try:
        with socket.socket() as s:
            s.bind((host, 0))       # works only for an address of this machine
        return True
    except OSError:
        return False


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    milestone = int(float(sys.argv[1]))
    limit = time.mktime(time.strptime(sys.argv[2], "%Y-%m-%d %H:%M"))
    once = len(sys.argv) > 3
    need = (milestone - START) // UNIT
    strikes = {name: 0 for name, _ in WORKERS}
    hot = {name: 0 for name, _ in WORKERS}
    while True:
        reasons, lines, total, answered = [], [], 0, 0
        for name, target in WORKERS:
            cmd = REMOTE.replace("@N@", name).replace("@A@", str(START)).replace("@B@", str(milestone))
            argv = (["bash", "-c", cmd] if here(target)
                    else ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", target, cmd])
            try:
                out = subprocess.run(argv, capture_output=True, text=True, timeout=90).stdout
            except subprocess.TimeoutExpired:
                out = ""
            kv = dict(line.split("=", 1) for line in out.split() if "=" in line)
            try:
                e, gpuc, age, run, runner, idle, pos, cnt = (int(kv[k]) for k in
                                                             ("E", "GPUC", "AGE", "RUN", "RUNNER", "IDLE", "POS", "CNT"))
            except (KeyError, ValueError):
                strikes[name] += 1
                lines.append(f"{name}: no answer ({strikes[name]} in a row)")
                if strikes[name] >= 3:
                    reasons.append(f"{name} unreachable")
                continue
            answered += 1
            total += cnt
            trouble = []
            if e:
                reasons.append(f"{name} has {e} error lines")
            if gpuc:
                reasons.append(f"{name} has {gpuc} rejected GPU units")
            if idle:
                trouble.append("queue used up")
            elif not runner:
                trouble.append("queue runner gone")
            elif not run:
                trouble.append("no run")
            elif age > 1500:
                trouble.append(f"log silent for {age // 60} min")
            strikes[name] = strikes[name] + 1 if trouble else 0
            if trouble and strikes[name] >= 2:
                reasons.append(f"{name}: {', '.join(trouble)}")
            temp = int(kv["TEMP"]) / 1000 if kv.get("TEMP", "").isdigit() else 0.0   # no reading on a Mac
            hot[name] = hot[name] + 1 if temp >= HOT else 0
            if hot[name] >= 2:
                reasons.append(f"{name}: hottest sensor at {temp:.1f} C")
            lines.append(f"{name}: block {pos + 1}, {cnt} units below {milestone:.4g}" + (f", {temp:.1f} C" if temp else "")
                         + (f"; {', '.join(trouble)}" if trouble else ""))
        blocks = [MAC_FIRST]
        try:
            for ln in open("queues/queue.mac"):
                f = ln.split()
                if f and not ln.startswith("#") and (int(f[0]), int(f[1])) not in blocks:
                    blocks.append((int(f[0]), int(f[1])))
        except OSError:
            pass
        blocks = [(a, min(b, milestone)) for a, b in blocks if a < milestone]
        if blocks:
            try:
                with open("mac.log") as f:
                    mine = {int(ln.split()[1][3:]) for ln in f if ln.startswith("U ")}
            except OSError:
                mine = set()
            cnt = sum(1 for lo in mine if any(a <= lo < b for a, b in blocks))
            total += cnt
            lines.append(f"mac: {cnt} of {sum((b - a) // UNIT for a, b in blocks)} units of its slices below {milestone:.4g}")
        lines.append(f"together {total} of {need} units of [{START:.4g}, {milestone:.4g})")
        if answered == len(WORKERS) and total >= need:
            reasons.append(f"everything below {milestone:.4g} is logged")
        if time.time() >= limit:
            reasons.append("time limit")
        if reasons or once:
            print(time.strftime("%F %T"), "result:", "; ".join(reasons) if reasons else "nothing to report")
            print("\n".join(lines))
            return
        time.sleep(300)


if __name__ == "__main__":
    main()
