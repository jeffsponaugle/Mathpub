#!/usr/bin/env python3
"""Plan the blocks of the shared run above 2.5e16 and write one queue file per worker (runq.sh).

The run goes to 1e18 (TOP): the user raised the target from 1e17 on 6 Dec 2026.
Since 11 Dec 2026 this script and the other fleet scripts run on the Studio, which coordinates the
run in place of the MacBook (the user's choice) and is one of the WORKERS itself: a worker that is
this machine is read and written directly, not over ssh (here()).

    ./plan_queues.py                  plan from the workers' present state, write queues/
    ./plan_queues.py --deploy         ... and install the queue files on the workers
    ./plan_queues.py --override mathx-a=0.55 --override mathx-b=0.55
                                      use these speeds (units/s at the worker's present height)
                                      instead of the measured ones, e.g. before a faster build runs

Layout of the work (a unit is 1e11 numbers):
  below B = 2.5e16   every worker finishes its residue classes mod 12 (line 1 of its queue; the
                     scheme of chain.sh, in which the workers started at 1.5e16);
  [2.5e16, 9.5e16)   slices of 5e15, each cut into one contiguous block per worker.  A block's
  and [1e17, 1e18)   size follows the worker's expected speed at that height, so the blocks of
                     a slice finish together.  The first planned slice also makes up for the
                     workers becoming free at different times.  Everything up to TOP is in the
                     queues, so the workers never run dry; what is planned days ahead is only
                     as good as today's speeds and is planned anew at every milestone;
  the MacBook        the user's own laptop, on which this script ran until 11 Dec 2026, is not one of the WORKERS:
                     it took whole slices of its own, which the others' queues leave out
                     (queues/queue.mac, run by mac_queue.sh in a Terminal tab).  Its first was
                     [9.5e16, 1e17), since 2026-12-06 02:09; on 6 Dec the user said to keep it
                     going after that.  On 9 Dec 2026 at 20:13 the user took it out of the run
                     (MAC_IN_RUN below): it takes no new slices, queues/queue.mac keeps only the
                     parts it finished, the last of them [2.65e17, 2.691234e17), and the rest of
                     that slice, [2.691234e17, 2.7e17), is planned for the others like any range
                     (8 of its units had been done by the MacBook out of order and are done
                     again).  While it was in the run, a further slice became the MacBook's when it can
                     finish it, by its measured speed, MAC_MARGIN before the others get there,
                     so that the verified bound does not wait for a laptop.  The slices it has
                     started stay its own; the later ones are chosen anew at every planning.
                     It does about 0.49 units/s at 1e17 on mains power, less while an audit
                     runs on it, nothing on battery or with the lid closed.  If it stalls, the
                     verified bound stops at its slice: give what is left of that slice to the
                     others as extra queue lines and stop its run where the two meet.
                     Its pipeline needs 2.0 s per unit at 1e17, 2.7 s at 3.5e17 and 3.3 s at
                     1e18 (measured 6 Dec; the GPU kernel starts one thread per sieving prime).

Above 1e17, to do before the workers get there:
  - With CUDASieve's big sieve at 4096 kb the bucket kernel is only possible while the largest
    sieving prime is below 62/6 spans of 2^26 numbers, that is for blocks that end below
    4.8088e17 (bucketInit returns 1 above; the scan kernel then does the work, correct but
    two to three times slower: measured on a GB10 at 1e18 on 6 Dec, a unit every 3 to 5 s
    against 1 to 2 s).  Blocks that end above 4.8e17 therefore get `--gpu-kb 8192` on their
    queue line for the NVIDIA workers (GPU_KB_ABOVE below; good up to 1.9e18).  Tested on a
    Spark at 1e18 against the scan kernel and the CPU path (logs/gpu-validation/above-1e17/).
    Still to do when the first worker gets there: a canary with --gpu-verify, and a look at
    an RTX A5500 (24 GB; the GB10 needed 14.8 GiB of device memory at 1e18).
  - The curves in shape() are measured up to 1e17 and flat above; the measured speeds at every
    planning make up for that, the dates far ahead are too early.  One CPU core needs 55 to 60 s
    per unit at 4.4e16, 70 s at 3.5e17 and 73 s at 1e18 (M4 Max, 6 Dec).
  - Done 7 Dec 2026 at 1e17: the bound still moves every 1e16 (the user wants the web pages
    that close to the front), but a full frozen copy is made only every 5e16 and the steps in
    between keep the lines since then (milestone.sh, logs/step-BOUND.log); the audit uses pieces
    of 1e14 there (audit_counts.py --coarse 1e17:1e14; 9,000 values of primecount up to 1e18
    instead of 90,000, about 10 s each at 1e18 with 4 threads), the report checks pi(x) every
    1e15 there, and the Verification page and its table of pi(x) show both grids (PI_GRID).
  - collect.sh copies every worker's log whole each time (3.3 GB in all at 1e18): change it to
    rsync --append-verify before that hurts.
  - The web pages publish the unit lines in files of 1e16 numbers, 7 MB each: 100 files and
    about 720 MB at 1e18.  The user knows (6 Dec); group the rows of the files table by then.

Planning again later is safe: lines that a worker has finished or is working on are kept, the
slices nobody has started are planned anew from the speeds measured at that moment.  A speed is
the number of units logged in the last 20 minutes; a change of block inside that window costs 3
to 5% (the tail of one run, the start of the next), so plan at least 20 minutes after the
workers have started their blocks, or the finishing times come out half an hour too late.

Speeds fall with height, and differently per machine: a CPU core loses 12% from 2e16 to 1e17,
the Spark's GPU sieve 35% and the A5500's 9% with CUDASieve's kernels (measured 2026-12-05),
6% and 5% with the bucket kernel that all six GPUs run since 2026-12-06 02:45.
"""
import getpass
import math
import os
import shutil
import socket
import subprocess
import sys
import time

UNIT = 10**11
START = 15 * 10**15          # the residue scheme starts here
B = 25 * 10**15              # ... and ends here
TOP = 10**18                 # the target
MAC_FIRST = (95 * 10**15, 10**17)        # the MacBook's first slice
MAC_MARGIN = 3600.0                      # s: it should be done with a slice this long before the others arrive
MAC_WINDOW = 10800.0                     # s: its speed is taken over three hours, because the planning after a
                                         # milestone falls into the audit, which runs on it and slows it by a third
MAC_IN_RUN = False                       # the user took the MacBook out of the run on 9 Dec 2026: no new slices
SLICE = 5 * 10**15
# NVIDIA workers: (height, options) for blocks that end above that height (see above)
GPU_KB_ABOVE = (48 * 10**16, "--gpu-kb 8192")
STRIDE = 12
# name, ssh target, residues below B, kind
WORKERS = [
    ("studio", "jeffsponauglejbs@10.1.10.6", (10,), "studio-metal"),
    ("mathx-b", "jbs@10.1.30.41", (11,), "a5500-bk"),
    ("mathx-a", "jbs@10.1.30.41", (5,), "a5500-bk"),
    ("m5", "jbs@10.1.1.212", (4,), "m5-metal"),
    ("atom4", "jbs@10.1.30.39", (2, 8), "spark-bk"),
    ("atom1", "jbs@10.1.30.36", (1, 7), "spark-bk"),
    ("atom3", "jbs@10.1.30.38", (0, 6), "spark-bk"),
    ("atom2", "jbs@10.1.30.37", (3, 9), "spark-bk"),
]


def e16(x):
    """A height as the plan writes it: 24.50e16, with more digits where it is not a multiple of 1e14."""
    return f"{x / 1e16:.2f}e16" if x % 10**14 == 0 else f"{x / 1e16:.6f}e16"


def lerp(x, pts):
    """Piecewise linear in log10(x) through pts = [(x, value), ...], flat outside."""
    lx = math.log10(x)
    if lx <= math.log10(pts[0][0]):
        return pts[0][1]
    for (x0, v0), (x1, v1) in zip(pts, pts[1:]):
        l0, l1 = math.log10(x0), math.log10(x1)
        if lx <= l1:
            return v0 + (v1 - v0) * (lx - l0) / (l1 - l0)
    return pts[-1][1]


# how much longer the device takes per unit in production (CPU threads busy beside it) than alone
SPARK_BK_LOAD = 1.15
A5500_BK_LOAD = 1.02


def shape(kind, x):
    """Relative speed of a worker of this kind at height x (only ratios matter)."""
    cpu = 1.0 / lerp(x, [(2e16, 1.672), (5e16, 1.785), (1e17, 1.865)])        # s per test range, one core
    if kind == "cpu":
        return cpu
    if kind == "spark":      # GB10, big sieve 4096 kb: s per 2^33 numbers; 62% of the units come from the GPU at 1.6e16
        gpu = 1.0 / (1.15 * (11.64 * lerp(x, [(2e16, 0.129), (5e16, 0.165), (1e17, 0.199)]) + 0.35))
        return gpu + 0.287 * cpu * 1.652
    if kind == "a5500":      # RTX A5500 with --gpu-async: s per unit on the device; 28 CPU threads beside it
        gpu = 1.0 / lerp(x, [(2e16, 3.29), (1e17, 3.59)])
        return gpu + 0.197 * cpu * 1.652
    if kind == "spark-bk":   # GB10 with the bucket kernel (6 Dec): the sieve of a unit hardly depends on the height
        gpu = 1.0 / (SPARK_BK_LOAD * (lerp(x, [(3e16, 0.905), (1e17, 0.96)]) + 0.33))
        return gpu + 0.287 * cpu * 1.652
    if kind == "a5500-bk":   # RTX A5500 with the bucket kernel and the copy overlapping the next sieve
        gpu = 1.0 / (A5500_BK_LOAD * (lerp(x, [(3e16, 1.30), (1e17, 1.36)]) + 0.30))
        return gpu + 0.197 * cpu * 1.652
    if kind == "studio-metal":   # split sieve, --gpu-async: s per unit in the pipeline (the GPU is the limit)
        return 1.0 / lerp(x, [(2.5e16, 1.48), (9.5e16, 1.72)])
    if kind == "m5-metal":       # split sieve: s per unit in the pipeline (the CPU is the limit)
        return 1.0 / lerp(x, [(2.5e16, 1.84), (9.5e16, 2.11)])
    if kind == "m4-metal":       # the MacBook: split sieve, s per unit in the pipeline
        return 1.0 / lerp(x, [(1e17, 2.0), (3.5e17, 2.67), (1e18, 3.33)])
    raise ValueError(kind)


REMOTE = ("cd ~/gapgap/run && { echo \"POS=$(cat @N@.queue.pos 2>/dev/null || echo 0)\"; "
          "echo \"NOW=$(date +%s)\"; "
          "awk -v a=@LO@ -v b=@HI@ -v now=$(date +%s) '/^U /{v=substr($2,4)+0; if(v>=a && v<b) n++; if(v>m) m=v; "
          "i=index($0,\" t=\"); if(i){t=substr($0,i+3)+0; if(t>now-1200) r++}} "
          "END{printf \"CNT=%d\\nRECENT=%d\\nMAXLO=%.0f\\n\", n, r, m}' @N@.log; "
          "echo QUEUE; grep -v '^#' queue.@N@ 2>/dev/null; }")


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


def remote(target, cmd):
    """The command line that runs a shell command on a worker: over ssh, or directly if it is this machine."""
    if here(target):
        return ["bash", "-c", cmd]
    return ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", target, cmd]


def state(name, target):
    cmd = REMOTE.replace("@N@", name).replace("@LO@", str(START)).replace("@HI@", str(B))
    out = subprocess.run(remote(target, cmd), capture_output=True, text=True, timeout=120).stdout
    head, _, queue = out.partition("QUEUE\n")
    kv = dict(line.split("=", 1) for line in head.split() if "=" in line)
    return {"pos": int(kv["POS"]), "cnt": int(kv["CNT"]), "rate": int(kv["RECENT"]) / 1200.0,
            "maxlo": int(kv["MAXLO"]), "queue": [q for q in queue.splitlines() if q.strip()]}


def mac_state(now, override):
    """The MacBook (this machine): its slices from queues/queue.mac, what mac.log has of each, its speed."""
    blocks = [MAC_FIRST]
    try:
        for ln in open("queues/queue.mac"):
            f = ln.split()
            if f and not ln.startswith("#") and (int(f[0]), int(f[1])) not in blocks:
                blocks.append((int(f[0]), int(f[1])))
    except OSError:
        pass
    have = {b: set() for b in blocks}
    recent = 0
    try:
        for ln in open("mac.log"):
            if not ln.startswith("U "):
                continue
            lo = int(ln.split()[1][3:])
            for b in blocks:
                if b[0] <= lo < b[1]:
                    have[b].add(lo)
            i = ln.rfind(" t=")
            if i >= 0 and int(ln[i + 3:].split()[0]) > now - MAC_WINDOW:
                recent += 1
    except OSError:
        pass
    started = [b for b in blocks if have[b] or b == MAC_FIRST]
    left = [(b, (b[1] - b[0]) // UNIT - len(have[b])) for b in started]
    cur = next((b for b, n in left if n > 0), None)
    height = max(have[cur]) if cur and have[cur] else (cur[0] if cur else started[-1][1])
    rate = override.get("mac", recent / MAC_WINDOW)
    return {"started": started, "left": left, "height": height, "rate": rate,
            "speed": lambda x: rate * shape("m4-metal", x) / shape("m4-metal", height)}


def main():
    args = sys.argv[1:]
    deploy = "--deploy" in args
    if deploy and os.path.exists(os.path.join(os.path.dirname(os.path.abspath(__file__)), "MOVED_TO_STUDIO.txt")):
        sys.exit(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "MOVED_TO_STUDIO.txt")).read())
    override = {}
    for i, a in enumerate(args):
        if a == "--override":
            k, v = args[i + 1].split("=")
            override[k] = float(v)
    now = time.time()
    a, b = START // UNIT, B // UNIT
    info = {}
    for name, target, offs, kind in WORKERS:
        st = state(name, target)
        need = sum(len(range(a + ((o - a) % STRIDE), b, STRIDE)) for o in offs)
        height = max(st["maxlo"], START)
        rate = override.get(name, st["rate"])
        st.update(need=need, kind=kind, height=height, rate=rate, offs=offs, target=target)
        # speed at height x: the present speed scaled by the kind's curve
        st["speed"] = lambda x, k=kind, r=rate, h=height: r * shape(k, x) / shape(k, h)
        info[name] = st

    # Slices in which some worker has started its block stay as they are, for every worker; the
    # slices above them are planned anew.
    first_free_slice = B
    lines = {}
    for name, st in info.items():
        q = st["queue"] or [f"{START} {B} --stride {STRIDE} --offset {','.join(map(str, st['offs']))}"]
        lines[name] = q
        cur = q[min(st["pos"], len(q) - 1)]
        first_free_slice = max(first_free_slice, int(cur.split()[1]))
    first_free_slice = B + -(-(first_free_slice - B) // SLICE) * SLICE      # round up to a slice boundary
    plan = {}
    for name, st in info.items():
        plan[name] = [ln for ln in lines[name] if int(ln.split()[1]) <= first_free_slice]
        # the worker is free when the lines it keeps are done
        t = now
        for idx, ln in enumerate(plan[name]):
            lo, hi = int(ln.split()[0]), int(ln.split()[1])
            if idx < st["pos"]:
                continue
            if idx == 0:
                left = max(st["need"] - st["cnt"], 0)                      # the residue classes below B
            elif idx == st["pos"]:
                left = max(hi - max(lo, st["maxlo"] + UNIT), 0) // UNIT     # a block is done roughly in order
            else:
                left = (hi - lo) // UNIT
            t += left / st["speed"]((max(lo, min(st["height"], hi)) + hi) / 2)
        st["free"] = t

    mac = mac_state(now, override)
    if not MAC_IN_RUN:
        short = [(b, n) for b, n in mac["left"] if n > 0]
        if short:       # a slice of its own that nobody would finish
            sys.exit(f"the MacBook is out of the run, but its slice [{short[0][0][0]}, {short[0][0][1]}) misses "
                     f"{short[0][1]} units: cut that line of queues/queue.mac to the part it finished")
        mac["rate"] = 0.0
    mac_blocks = list(mac["started"])
    mac_free = now
    for b, n in mac["left"]:
        if n > 0 and mac["rate"] > 0:
            mac_free += n / mac["speed"]((max(b[0], min(mac["height"], b[1])) + b[1]) / 2)
    if MAC_IN_RUN:
        mac_note = (f"mac: {mac['rate']:.3f} units/s at {mac['height'] / 1e16:.3f}e16{' (override)' if 'mac' in override else ''}, "
                    + ", ".join(f"[{b[0] / 1e16:.2f}e16, {b[1] / 1e16:.2f}e16) {(b[1] - b[0]) // UNIT - n}/{(b[1] - b[0]) // UNIT}"
                                for b, n in mac["left"])
                    + f", free {time.strftime('%a %d %b %H:%M', time.localtime(mac_free))}")
    else:
        mac_note = ("mac: out of the run since 9 Dec 2026; it finished "
                    + ", ".join(f"[{e16(b[0])}, {e16(b[1])})" for b in mac_blocks))

    report = []
    t_sync = None
    for s_lo in range(first_free_slice, TOP, SLICE):
        s_hi = min(s_lo + SLICE, TOP)
        lo = s_lo
        for b in sorted(mac_blocks):    # the MacBook's slices are left out, and so is the part of a slice
            if b[0] <= lo < b[1]:       # that it finished before it went out of the run
                lo = b[1]
        if lo >= s_hi:
            continue
        mid = (lo + s_hi) / 2
        units = (s_hi - lo) // UNIT
        if t_sync is not None and mac["rate"] > 0:
            # the others get here at t_sync: the slice is the MacBook's if it is done with it well before
            t_mac = mac_free + units / mac["speed"](mid)
            if t_mac + MAC_MARGIN <= t_sync:
                mac_blocks.append((s_lo, s_hi))
                mac_free = t_mac
                report.append(f"[{s_lo / 1e16:.2f}e16, {s_hi / 1e16:.2f}e16) the MacBook, done "
                              f"{time.strftime('%a %d %b %H:%M', time.localtime(t_mac))} (the others get there "
                              f"{time.strftime('%a %d %b %H:%M', time.localtime(t_sync))})")
                continue
        speed = {n: info[n]["speed"](mid) for n in info}
        if t_sync is None:
            # first planned slice: all blocks end at the same time T although the workers start at different times
            lo_t, hi_t = now, now + 40 * 86400
            for _ in range(80):
                T = (lo_t + hi_t) / 2
                got = sum(max(0.0, speed[n] * (T - info[n]["free"])) for n in info)
                lo_t, hi_t = (T, hi_t) if got < units else (lo_t, T)
            share = {n: max(0.0, speed[n] * (T - info[n]["free"])) for n in info}
            order = sorted(info, key=lambda n: info[n]["free"])
        else:
            total = sum(speed.values())
            share = {n: units * speed[n] / total for n in info}
            T = t_sync + units / total
            order = [n for n, _, _, _ in WORKERS]
        t_sync = T
        # whole units, the rounding remainder to the largest block
        blocks = {n: int(share[n]) for n in order}
        rest = units - sum(blocks.values())
        blocks[max(order, key=lambda n: share[n])] += rest
        pos = lo
        cells = []
        for n in order:
            if blocks[n] <= 0:
                continue
            extra = ""
            if GPU_KB_ABOVE and info[n]["kind"] in ("spark-bk", "a5500-bk") and pos + blocks[n] * UNIT > GPU_KB_ABOVE[0]:
                extra = " " + GPU_KB_ABOVE[1]
            plan[n].append(f"{pos} {pos + blocks[n] * UNIT}{extra}")
            cells.append(f"{n} {blocks[n]}")
            pos += blocks[n] * UNIT
        assert pos == s_hi
        report.append(f"[{e16(lo)}, {e16(s_hi)}) done {time.strftime('%a %d %b %H:%M', time.localtime(T))}: "
                      + ", ".join(cells))

    os.makedirs("queues", exist_ok=True)
    with open("queues/plan.txt", "w") as f:
        f.write(f"planned {time.strftime('%F %T')}\n")
        for name, st in info.items():
            f.write(f"{name}: {st['rate']:.3f} units/s at {st['height'] / 1e16:.3f}e16"
                    f"{' (override)' if name in override else ''}, {st['cnt']}/{st['need']} of its classes below "
                    f"{B / 1e16:.1f}e16, free {time.strftime('%a %H:%M', time.localtime(st['free']))}, "
                    f"queue position {st['pos']}\n")
        f.write(mac_note + "\n")
        f.write("\n".join(report) + "\n")
    text = open("queues/plan.txt").read().splitlines()
    shown = len(info) + 2 + 12          # the workers, the MacBook and the next twelve slices; the rest is in queues/plan.txt
    print("\n".join(text[:shown]))
    if len(text) > shown:
        print(f"... {len(text) - shown - 1} more slices in queues/plan.txt, the last:\n{text[-1]}")
    if MAC_IN_RUN:
        print("the MacBook's slices:\n  " + "\n  ".join(ln for ln in text if "the MacBook" in ln))
    print()
    with open("queues/queue.mac.planned", "w") as f:
        if MAC_IN_RUN:
            f.write(f"# slices of the MacBook, planned {time.strftime('%F %T')} by plan_queues.py (see mac_queue.sh)\n")
        else:
            f.write("# the MacBook's slices: it is out of the run since 2026-12-09 20:13 (the user's decision); these are the parts it\n"
                    "# finished, the last one the start of [2.65e17, 2.7e17), whose rest the others' queues cover (plan_queues.py, MAC_IN_RUN)\n")
        f.write("".join(f"{lo} {hi}\n" for lo, hi in mac_blocks))
    for name in info:
        with open(f"queues/queue.{name}", "w") as f:
            f.write(f"# queue of {name}, planned {time.strftime('%F %T')} by plan_queues.py (see runq.sh)\n")
            f.write("\n".join(plan[name]) + "\n")
    if deploy:
        for name, st in info.items():
            if here(st["target"]):
                shutil.copyfile(f"queues/queue.{name}", os.path.expanduser(f"~/gapgap/run/queue.{name}.new"))
            else:
                subprocess.run(["scp", "-q", "-o", "BatchMode=yes", f"queues/queue.{name}",
                                f"{st['target']}:gapgap/run/queue.{name}.new"], check=True)
            subprocess.run(remote(st["target"], f"cd ~/gapgap/run && mv queue.{name}.new queue.{name}"), check=True)
            print(f"deployed queue.{name} ({len(plan[name])} blocks)")
        os.replace("queues/queue.mac.planned", "queues/queue.mac")
        print(f"queues/queue.mac ({len(mac_blocks)} slices)")


if __name__ == "__main__":
    main()
