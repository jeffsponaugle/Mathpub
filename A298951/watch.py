#!/usr/bin/env python3
"""watch.py -- wait until something about the A298951 run needs attention, then exit.

Exits, printing the reason and status.txt, when:
  * hits.txt gains a line not tagged "known" (a new Wieferich prime);
  * status.txt shows a new alert (MISMATCH, PRIMECOUNT mismatch, a worker E line,
    undelivered blocks, ...);
  * a working host is DOWN or failed, or has logged no unit for 30 minutes;
  * a phase's done frontier has not moved for an hour although its primes done grew
    (a hole: a unit that was lost or is not being computed);
  * the coordinator is not running, or status.txt is more than 5 minutes old;
  * with --recheck: the recheck phases have been dealt (RECHECK lines in master.log);
  * with --until HH:MM: that time has come;
  * with --idle a,b: all of those hosts have worked through their queues.
Hosts listed with --ignore a,b are not checked for stalls (e.g. ones that are idle by design).
After this Mac has slept (lid closed), the staleness and host checks wait for 4 minutes of
awake time, so the coordinator can reconnect and catch up first.
Usage: watch.py [--recheck] [--until HH:MM] [--idle a,b] [--ignore a,b]
"""
import os, re, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
PHASE = re.compile(r"^phase (\d+)  \[([\d.e+]+), ([\d.e+]+)\)")
DONE = re.compile(r"^   done to (\d+) ")
PRIMES = re.compile(r"^   primes done ([\d.e+]+) ")
HOSTLINE = re.compile(r"^  (\S+)\s+[\d.]+M/s\s+queued\s+([\d.]+) h\s+last unit\s+(\d+)s ago\s*(.*)$")

def lines(fn):
    try:
        with open(os.path.join(HERE, fn)) as f: return f.read().split("\n")
    except OSError: return []

def alerts(st):
    if "alerts:" not in "\n".join(st): return []
    i = next(k for k, l in enumerate(st) if l.startswith("alerts:"))
    return [l.strip() for l in st[i + 1:] if l.strip()]

def main():
    recheck = "--recheck" in sys.argv
    until = None
    if "--until" in sys.argv:
        hh, mm = sys.argv[sys.argv.index("--until") + 1].split(":")
        n = time.localtime()
        until = time.mktime((n.tm_year, n.tm_mon, n.tm_mday, int(hh), int(mm), 0, 0, 0, -1))
        if until <= time.time(): until += 86400
    def names(opt): return sys.argv[sys.argv.index(opt) + 1].split(",") if opt in sys.argv else []
    idle, ignore = names("--idle"), names("--ignore")
    hits0 = len([l for l in lines("hits.txt") if l.strip() and not l.rstrip().endswith(" known")])
    alerts0 = alerts(lines("status.txt"))
    wall, mono, grace = time.time(), time.monotonic(), 0.0
    fronts = {}                                    # phase -> (frontier, primes done, since)
    while True:
        why = []
        st = lines("status.txt")
        w, mo = time.time(), time.monotonic()          # monotonic time stops while the Mac sleeps
        if (w - wall) - (mo - mono) > 90: grace = mo + 240
        wall, mono = w, mo
        judge = st if mo >= grace else [l for l in st if not HOSTLINE.match(l)]   # hosts not yet
        if subprocess.run(["pgrep", "-f", "coord[.]py 2e14"], capture_output=True).returncode != 0:
            why.append("the coordinator is not running")
        try:
            age = time.time() - os.path.getmtime(os.path.join(HERE, "status.txt"))
            if age > 300 and mo >= grace: why.append("status.txt is %.0f s old" % age)
        except OSError:
            why.append("no status.txt")
        hits = [l for l in lines("hits.txt") if l.strip() and not l.rstrip().endswith(" known")]
        if len(hits) > hits0: why.append("NEW HIT: " + "; ".join(hits[hits0:]))
        new = [a for a in alerts(st) if a not in alerts0]
        if new: why.append("new alerts: " + "; ".join(new))
        queued = {}
        for l in judge:
            m = HOSTLINE.match(l)
            if not m or "RETIRED" in m.group(4): continue
            queued[m.group(1)] = float(m.group(2))
            if m.group(1) in ignore: continue
            if m.group(4).strip(): why.append("%s: %s" % (m.group(1), m.group(4).strip()))
            elif int(m.group(3)) > 1800: why.append("%s has logged no unit for %s s" % (m.group(1), m.group(3)))
        if mo >= grace:
            for i, l in enumerate(st[:-2]):
                p = PHASE.match(l)
                d = DONE.match(st[i + 1]) if p else None
                n = PRIMES.match(st[i + 2]) if d else None
                if not n or "complete" in st[i + 2]: continue
                fr, pd = int(d.group(1)), float(n.group(1))
                old = fronts.get(p.group(1))
                if old is None or old[0] != fr or pd < old[1]: fronts[p.group(1)] = (fr, pd, w)
                elif w - old[2] > 3600 and pd > old[1]:
                    why.append("phase %s: frontier stuck at %d for %.0f min while %.3g primes were done"
                               % (p.group(1), fr, (w - old[2]) / 60, pd - old[1]))
        if idle and all(queued.get(h, 1.0) == 0.0 for h in idle):
            why.append("%s have worked through their queues" % ",".join(idle))
        if recheck and any(l.startswith("RECHECK") for l in lines("master.log")):
            why.append("the recheck phases have been dealt")
        if until and time.time() >= until: why.append("it is %s" % time.strftime("%H:%M"))
        if why:
            print(time.strftime("%Y-%m-%d %H:%M:%S"), "--", "\n".join(why))
            print("\n".join(st))
            return
        time.sleep(60)

if __name__ == "__main__":
    main()
