#!/usr/bin/env python3
"""A298951 coordinator: hands out ranges of primes to wief / wief_gpu queue-mode workers.

Runs on this Mac and only makes outbound ssh connections.  Each host runs one long-lived
worker (`wief -q runs/queue.txt -o runs/wief.log` on CPU hosts, `wief_gpu -q runs/gq.txt
-o runs/gpu.log` on GPU hosts), started from here whenever it is not running.  The
coordinator reads the hosts' logs for finished units (U), Wieferich primes (H), near
misses (N) and errors (E).

Phases:  coord.py LO HI [then LO2 HI2 KINDS [bulk]] ...
         e.g.  coord.py 2e14 2^50 then 2^50 1e16 gpu bulk
A host takes work from the first phase that admits its kind (the first phase admits
all) and still has unassigned work, so a host moves on as soon as an earlier phase has
nothing left to give it.  Normal phases are handed out in increasing order: each host is
kept about `lead` seconds ahead at its measured rate, and near the end of a phase what
is left is split so that all the hosts' queues run out at the same time, so the finished
region stays contiguous.
A bulk phase is assigned completely the first time a host needs work from it: the range
is cut into BLOCK-aligned blocks dealt round-robin to the phase's live hosts, so the
hosts keep working for days without this coordinator (which is only needed for the
checks, the hit notifications and the status).

Checks: a unit reported twice must agree exactly (nprimes, psum, chk); whenever a
phase's contiguous done frontier has moved by its step, the primes counted in
[LO, frontier) must equal pi(frontier - 1) - pi(LO - 1) (primecount).

Rechecks:  ... then recheck LO HI KINDS SRC
A recheck phase re-runs, on hosts of KINDS, every unit of [LO, HI) so far computed only by
hosts of kind SRC (the other engine); the two results must agree exactly.  It is dealt in
one go, balanced by rate and appended to the hosts' queues, as soon as [LO, HI) is
completely done.  `then recheck 2e14 2^50 cpu gpu then recheck 2e14 2^50 gpu cpu` gets
every unit of [2e14, 2^50) computed once by a CPU and once by a GPU.

Retiring a host: list its name in retired.txt (read every poll) and stop its worker.
It gets no new work and is never restarted; its unfinished units of normal phases are
handed to the other hosts before any new work.  Its log is still read.

State: master.log (ASSIGN lines, replayed on restart); status.txt; hits.txt; retired.txt.
Stop: kill this process (workers keep their queues).  `touch QUEUE.PAUSE` on a host keeps
its worker stopped; `ONLY=a,b coord.py ...` restricts the hosts.
"""
import bisect, fcntl, math, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

UNIT = 10**10
POLL = 20
BLOCK = 10**12
# A fresh connection per call (a few per poll): shared ControlMaster connections all died in a
# network blip on Oct 18 and the coordinator could not re-create them, so every host looked DOWN.
SSHO = ["-o", "BatchMode=yes", "-o", "ConnectTimeout=10", "-o", "ServerAliveInterval=15",
        "-o", "ServerAliveCountMax=3", "-o", "ControlMaster=no", "-o", "ControlPath=none"]
HERE = os.path.dirname(os.path.abspath(__file__))
# name, ssh target (None = local), work dir, threads, lead (s), expected rate (primes/s), kind
HOSTS = [
    ("local",   None, HERE, 14, 1800, 4.0e7, "cpu"),
    ("m5",      "jbs@10.1.1.212", "A298951", 18, 10800, 5.3e7, "cpu"),
    ("studio",  "jeffsponauglejbs@10.1.10.6", "A298951", 24, 10800, 4.8e7, "cpu"),
    ("spark1g", "jbs@10.1.30.36", "A298951", 8, 10800, 2.3e8, "gpu"),
    ("spark2g", "jbs@10.1.30.37", "A298951", 8, 10800, 2.3e8, "gpu"),
]
# per kind: worker command (threads / generator threads), queue file, log file
KIND = {"cpu": ("./wief -t %d", "runs/queue.txt", "runs/wief.log"),
        "gpu": ("./wief_gpu -g %d", "runs/gq.txt", "runs/gpu.log")}
if os.environ.get("ONLY"): HOSTS = [h for h in HOSTS if h[0] in os.environ["ONLY"].split(",")]
if os.environ.get("COORD_TEST_DIR"):  # self-contained test: three local "hosts" running wief on tiny units
    HERE = os.environ["COORD_TEST_DIR"]
    UNIT, BLOCK, POLL = 10**7, 10**8, 2
    HOSTS = [("c1", None, HERE + "/c1", 2, 30, 2e6, "cpu"), ("g1", None, HERE + "/g1", 2, 30, 4e6, "gpu"),
             ("g2", None, HERE + "/g2", 2, 30, 4e6, "gpu")]
    KIND = {"cpu": ("./wief -u 1e7 -c 0 -t %d", "runs/tq.txt", "runs/wief.log"),       # own queue names: the
            "gpu": ("./wief_gpu -u 1e7 -c 0 -t %d", "runs/tgq.txt", "runs/gpu.log")}   # live worker is here too
POOL = ThreadPoolExecutor(8)

# the known terms of the 18 OEIS sequences (wief.c's KNOWN): hits of these are re-finds, not news
KNOWN = {(2, 1093), (2, 3511), (3, 11), (3, 1006003), (5, 2), (5, 20771), (5, 40487), (5, 53471161),
         (5, 1645333507), (5, 6692367337), (5, 188748146801), (6, 66161), (6, 534851), (6, 3152573),
         (7, 5), (7, 491531), (10, 3), (10, 487), (10, 56598313), (12, 2693), (12, 123653), (13, 2),
         (13, 863), (13, 1747591), (14, 29), (14, 353), (14, 7596952219), (15, 29131), (15, 119327070011),
         (17, 2), (17, 3), (17, 46021), (17, 48947), (17, 478225523351), (18, 5), (18, 7), (18, 37),
         (18, 331), (18, 33923), (18, 1284043), (19, 3), (19, 7), (19, 13), (19, 43), (19, 137),
         (19, 63061489), (20, 281), (20, 46457), (20, 9377747), (20, 122959073), (22, 13), (22, 673),
         (22, 1595813), (22, 492366587), (22, 9809862296159), (23, 13), (23, 2481757), (23, 13703077),
         (23, 15546404183), (23, 2549536629329), (26, 3), (26, 5), (26, 71), (26, 486999673),
         (26, 6695256707), (30, 7), (30, 160541), (30, 94727075783), (30, 303632117562967)}

def parse(s):
    s = s.strip()
    if "^" in s: b, e = s.split("^"); return int(b) ** int(e)
    return int(float(s)) if any(c in s for c in "eE.") else int(s)

def sh(host, cmd, timeout=60, inp=None):
    if host[1] is None: args = ["bash", "-c", "cd %s && %s" % (host[2], cmd)]
    else: args = ["ssh"] + SSHO + [host[1], "cd %s && %s" % (host[2], cmd)]
    r = subprocess.run(args, input=inp, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0: raise RuntimeError("%s: %s" % (host[0], r.stderr.strip()[:200]))
    return r.stdout

def notify(msg):
    """macOS notification (best effort) for hits and alerts"""
    if sys.platform == "darwin":
        subprocess.run(["osascript", "-e", 'display notification "%s" with title "A298951 search"' % msg.replace('"', "'")],
                       capture_output=True)

def est(lo, hi):
    """primes in [lo, hi), roughly"""
    return (hi - lo) / math.log((lo + hi) / 2) if hi > lo else 0.0

def primecount(x):
    r = subprocess.run(["primecount", str(x), "-t", "4"], capture_output=True, text=True, timeout=3600)
    return int(r.stdout.split()[-1])

def units(lo, hi):
    """the units a worker makes of the range [lo, hi)"""
    for k in range(lo // UNIT, (hi - 1) // UNIT + 1):
        yield max(k * UNIT, lo), min((k + 1) * UNIT, hi)

class Phase:
    def __init__(s, i, lo, hi, kinds, bulk, src=None):
        s.i, s.lo, s.hi, s.kinds, s.bulk = i, lo, hi, kinds, bulk
        s.src = src                   # recheck phase: re-run units first computed by these kinds
        s.dealt = s.restored = False
        s.F = lo                      # next unassigned position
        s.pending = []                # bulk: blocks still to be delivered
        s.reissue = []                # normal: ranges of retired hosts' unfinished units
        s.fr = lo                     # contiguous done frontier
        s.prefix = 0                  # primes in [lo, fr)
        s.done_n = 0                  # primes in all done units of the phase
        s.pc_at, s.pc_ok, s.pi_lo = lo, True, None
        s.step = max(10**13, (hi - lo) // 100 // UNIT * UNIT)

class Host:
    def __init__(s, cfg):
        s.cfg, s.name, s.lead, s.kind = cfg, cfg[0], cfg[4], cfg[6]
        s.cmd, s.queue, s.log = KIND[s.kind]
        s.off = 0                     # bytes of the log consumed
        s.need = {}                   # phase -> estimated primes assigned and not yet done
        s.samples = []                # (time, primes done) for the rate estimate
        s.done_primes = 0
        s.rate = cfg[5]
        s.last_unit = time.time()
        s.err = None
        s.down = False
        s.down_since = 0.0
        s.paused = False
        s.retired = False
        s.retire_pending = False
        s.first = {}                  # phase -> time it was first given work of that phase (queue order)

    def fetch(s):
        """new complete lines of the host's log"""
        out = sh(s.cfg, "tail -c +%d %s 2>/dev/null || true" % (s.off + 1, s.log), timeout=300)
        cut = out.rfind("\n") + 1
        s.off += len(out[:cut].encode())
        return out[:cut].split("\n")[:-1]

    def ensure_running(s):
        # [.] keeps the pattern from matching the shell that runs this pgrep
        pat = "[.]/%s .*-q %s" % (s.cmd.split()[0][2:], s.queue.replace(".", "[.]"))
        st = sh(s.cfg, "if [ -e %s.PAUSE ]; then echo paused; elif pgrep -f '%s' >/dev/null; then echo yes; else echo no; fi"
                % (s.queue, pat)).strip()
        s.paused = st == "paused"
        if st != "no":                # running, or paused by hand (touch QUEUE.PAUSE on the host)
            return False
        cmd = (s.cmd % s.cfg[3]) + " -q %s -o %s" % (s.queue, s.log)
        sh(s.cfg, "mkdir -p runs && touch %s && (nohup $(command -v caffeinate >/dev/null && echo caffeinate -i) "
                  "nice -n 10 %s >> %s.out 2>&1 < /dev/null &) ; sleep 1" % (s.queue, cmd, s.log))
        return True

    def need_total(s): return sum(max(0.0, x) for x in s.need.values())

def main():
    a = sys.argv[1:]
    if len(a) < 2: sys.exit(__doc__)
    phases = [Phase(0, parse(a[0]), parse(a[1]), {"cpu", "gpu"}, False)]
    i = 2
    while i < len(a):
        if a[i] != "then" or i + 3 >= len(a): sys.exit(__doc__)
        if a[i + 1] == "recheck":
            if i + 5 >= len(a): sys.exit(__doc__)
            phases.append(Phase(len(phases), parse(a[i + 2]), parse(a[i + 3]), set(a[i + 4].split(",")), True,
                                set(a[i + 5].split(","))))
            i += 6
            continue
        bulk = i + 4 < len(a) and a[i + 4] == "bulk"
        phases.append(Phase(len(phases), parse(a[i + 1]), parse(a[i + 2]), set(a[i + 3].split(",")), bulk))
        i += 5 if bulk else 4
    work = [p for p in phases if p.src is None]       # phases that search
    rchk = [p for p in phases if p.src is not None]   # phases that recheck
    KBIT = {"cpu": 1, "gpu": 2}
    def kbits(kinds): return sum(KBIT[k] for k in kinds)
    def phase_of(x):
        for ph in work:
            if ph.lo <= x < ph.hi: return ph
        return None
    hosts = [Host(c) for c in HOSTS]
    byname = {h.name: h for h in hosts}
    master = open(os.path.join(HERE, "master.log"), "a+", buffering=1)
    try: fcntl.flock(master, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError: sys.exit("another coordinator holds master.log")

    alo, arng = [], []                # assigned ranges sorted by start: starts, (lo, hi, host)
    def record(h, lo, hi, when=None):
        ph = phase_of(lo)
        h.first[ph.i] = min(h.first.get(ph.i, float("inf")), when or time.time())
        k = bisect.bisect_right(alo, lo)
        alo.insert(k, lo)
        arng.insert(k, (lo, hi, h))
        h.need[ph.i] = h.need.get(ph.i, 0.0) + est(lo, hi)
        ph.F = max(ph.F, hi)
    rlo, rrng = [], []                # recheck assignments sorted by start: starts, (lo, hi, host, phase)
    def record_recheck(h, ph, lo, hi, when=None):
        h.first[ph.i] = min(h.first.get(ph.i, float("inf")), when or time.time())
        k = bisect.bisect_right(rlo, lo)
        rlo.insert(k, lo)
        rrng.insert(k, (lo, hi, h, ph))
        h.need[ph.i] = h.need.get(ph.i, 0.0) + est(lo, hi)
        ph.dealt = True
    def recheck_of(lo, hi):
        k = bisect.bisect_right(rlo, lo) - 1
        for _ in range(64):
            if k < 0: break
            r = rrng[k]
            if r[0] <= lo and hi <= r[1]: return r
            k -= 1
        return None
    master.seek(0)
    for ln in master:
        f = ln.split()
        if len(f) >= 4 and f[0] == "ASSIGN" and f[1] in byname:
            lo, hi = int(f[2]), int(f[3])
            ph = phase_of(lo)
            if ph and hi <= ph.hi: record(byname[f[1]], lo, hi, int(f[4]) if len(f) > 4 else None)
        elif len(f) >= 4 and f[0] == "RECHECK" and f[1] in byname:
            lo, hi, h = int(f[2]), int(f[3]), byname[f[1]]
            ph = next((p for p in rchk if h.kind in p.kinds and p.lo <= lo < p.hi), None)
            if ph: record_recheck(h, ph, lo, hi, int(f[4]) if len(f) > 4 else None)
    def owner_of(lo, hi):
        """host of the assigned range covering unit [lo, hi): of several (a range and a
        reissued part of it), the one with the largest start, i.e. the latest"""
        k = bisect.bisect_right(alo, lo) - 1
        for _ in range(256):
            if k < 0: break
            r = arng[k]
            if r[0] <= lo and hi <= r[1]: return r[2]
            k -= 1
        return None
    def covered(b):
        k = bisect.bisect_right(alo, b[0]) - 1
        return k >= 0 and arng[k][0] <= b[0] and b[1] <= arng[k][1]
    for ph in work:                   # a bulk phase that was dealt: re-deliver any missing blocks
        if ph.bulk and ph.F > ph.lo:
            ph.pending = [b for b in blocks(ph.lo, ph.hi) if not covered(b)]
            ph.F = ph.hi

    done = {}                         # (lo, hi) -> (host, n, psum, chk)
    seen = {}                         # unit in a recheck range -> kinds that reported it, consistently
    mism = [0]
    hits, nears, alerts = [], set(), []
    hitsfn = os.path.join(HERE, "hits.txt")
    seen_hits = set(" ".join(l.split()[:3]) for l in open(hitsfn)) if os.path.exists(hitsfn) else set()
    hitsf = open(hitsfn, "a", buffering=1)

    def ingest(h, ln, t):
        f = ln.split()
        if not f: return
        if f[0] == "U":
            key = (int(f[2]), int(f[3]))
            v = (int(f[4]), int(f[5]), f[6])
            first = done.get(key)
            if first is not None and first[1:] != v:
                mism[0] += 1
                alerts.append("MISMATCH unit %d-%d: %s %s vs %s %s" % (key[0], key[1], first[0], first[1:], h.name, v))
                notify(alerts[-1])
            elif any(p.lo <= key[0] < p.hi for p in rchk):
                seen[key] = seen.get(key, 0) | KBIT[h.kind]
            r = recheck_of(*key)                              # a recheck this host was given
            if r is not None and r[2] is h:
                h.need[r[3].i] = h.need.get(r[3].i, 0.0) - est(*key)
            h.done_primes += v[0]                             # activity and rate count every report,
            h.last_unit = t                                   # rechecks included
            if first is not None: return
            done[key] = (h.name,) + v
            ph = phase_of(key[0])
            if ph is None: return
            ph.done_n += v[0]
            o = owner_of(*key)                                # the host it was assigned to
            if o is not None:
                o.need[ph.i] = o.need.get(ph.i, 0.0) - est(*key)
        elif f[0] == "H":
            hits.append((int(f[1]), int(f[2]), h.name))
            if ln not in seen_hits:
                seen_hits.add(ln)
                known = (int(f[1]), int(f[2])) in KNOWN
                hitsf.write("%s %s %s%s\n" % (ln, h.name, time.strftime("%Y-%m-%d %H:%M:%S"), " known" if known else ""))
                if not known: notify("NEW Wieferich prime! base %s, p = %s (%s)" % (f[1], f[2], h.name))
        elif f[0] == "N": nears.add((int(f[1]), int(f[2]), int(f[3])))
        elif f[0] == "E" or ln.startswith("# FAILED"):
            h.err = ln; alerts.append("%s: %s" % (h.name, ln)); notify("%s: %s" % (h.name, ln))

    def poll(h):
        try:
            if not (h.err or h.retired): h.ensure_running()
            lines = h.fetch()               # last: a later failure must not drop the lines read
            if h.down:
                print("%s %s reachable again" % (time.strftime("%Y-%m-%d %H:%M:%S"), h.name), flush=True)
                h.back = True
            h.down = False
            return lines
        except Exception as e:
            msg = "%s: %s" % (type(e).__name__, str(e).strip()[:300])
            if not h.down or msg != getattr(h, "last_err", None):   # log each new failure once
                print("%s %s poll failed: %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), h.name, msg), flush=True)
            h.last_err = msg
            if not h.down: h.down_since = time.time()
            h.down = True
            return None

    def deliver(ph, live):
        """deal ph.pending to the phase's live hosts, each block to the host that would
        finish soonest (queued work / rate), one append per host"""
        elig = [x for x in live if x.kind in ph.kinds]
        if not elig or not ph.pending: return
        share = {x.name: [] for x in elig}
        add = {x.name: x.need_total() for x in elig}
        for b in ph.pending:
            x = min(elig, key=lambda x: (add[x.name] + est(*b)) / x.rate)
            share[x.name].append(b)
            add[x.name] += est(*b)
        tag = "RECHECK" if ph.src else "ASSIGN"
        left = []
        for x in elig:
            bl = share[x.name]
            if not bl: continue
            try: sh(x.cfg, "cat >> %s" % x.queue, timeout=300, inp="".join("%d %d\n" % b for b in bl))
            except Exception:
                left += bl
                continue
            now = int(time.time())
            master.write("".join("%s %s %d %d %d\n" % (tag, x.name, b[0], b[1], now) for b in bl))
            for b in bl:
                if ph.src: record_recheck(x, ph, b[0], b[1])
                else: record(x, b[0], b[1])
        ph.pending = sorted(left)
        if ph.pending: alerts.append("phase %d: %d blocks not delivered yet" % (ph.i + 1, len(ph.pending)))

    def recheck_blocks(ph):
        """BLOCK-cut runs of the units of ph's range computed only by ph.src kinds (and not
        already handed out for recheck)"""
        sb, db = kbits(ph.src), kbits(ph.kinds)
        runs = []
        for key in sorted(k for k, m in seen.items() if ph.lo <= k[0] < ph.hi and m & sb and not m & db):
            if recheck_of(*key) is not None: continue
            if runs and runs[-1][1] == key[0]: runs[-1] = (runs[-1][0], key[1])
            else: runs.append(key)
        return [b for r in runs for b in blocks(*r)]

    def retire(h):
        """stop h's worker, read the rest of its log, and reissue its unfinished units of
        normal phases (h.retired is already set: no restarts, no new work)"""
        pat = "[.]/%s .*-q %s" % (h.cmd.split()[0][2:], h.queue.replace(".", "[.]"))
        try:
            sh(h.cfg, "pkill -f '%s'; sleep 2; true" % pat)
            for ln in h.fetch(): ingest(h, ln, time.time())
        except Exception:
            alerts.append("%s: could not stop its worker; retiring anyway" % h.name)
        for ph in work:
            if ph.bulk: continue
            runs = []
            for lo, hi, o in arng:
                if o is not h or phase_of(lo) is not ph: continue
                for a, b in units(lo, hi):
                    if (a, b) in done or owner_of(a, b) is not h: continue
                    if runs and runs[-1][1] == a: runs[-1] = (runs[-1][0], b)
                    else: runs.append((a, b))
            if runs:
                ph.reissue = sorted(ph.reissue + runs)
                alerts.append("%s retired: %.3g primes (%d ranges) of phase %d reissued"
                              % (h.name, sum(est(*r) for r in runs), len(runs), ph.i + 1))
        h.need = {}

    def host_eta(h, ph):
        """seconds until h has worked through its queue up to and including phase ph's work
        (phases in the order they were first given to it: the queue is FIFO)"""
        tot = 0.0
        for i in sorted(h.first, key=h.first.get):
            tot += max(0.0, h.need.get(i, 0.0))
            if i == ph.i: return tot / h.rate
        return 0.0

    def read_retired():
        try: return set(l.split()[0] for l in open(os.path.join(HERE, "retired.txt")) if l.split() and l[0] != "#")
        except OSError: return set()

    while True:
        t = time.time()
        for name in read_retired():                   # before polling, so they are never restarted
            if name in byname and not byname[name].retired:
                byname[name].retired = byname[name].retire_pending = True
        results = list(POOL.map(poll, hosts))
        for h, lines in zip(hosts, results):
            for ln in lines or []: ingest(h, ln, t)
            if h.down or getattr(h, "back", False):     # no rate from an outage, nor from the backlog
                h.samples, h.back = [(t, h.done_primes)], False   # of units read when it is over
                continue
            h.samples = [x for x in h.samples if x[0] > t - 900] + [(t, h.done_primes)]
            if len(h.samples) > 1 and h.samples[-1][0] - h.samples[0][0] > 300:
                dt = h.samples[-1][0] - h.samples[0][0]
                dn = h.samples[-1][1] - h.samples[0][1]
                if dn > 0: h.rate = dn / dt
        for h in hosts:
            if h.retire_pending:
                h.retire_pending = False
                retire(h)
        # hand out work, round-robin over the hosts
        live = [h for h in hosts if not (h.err or h.down or h.retired)]
        for ph in work:
            if ph.bulk and ph.pending and ph.F >= ph.hi: deliver(ph, live)
        for ph in rchk:                               # rechecks: dealt once their range is all done
            src = phase_of(ph.lo)
            if not ph.restored and ph.dealt:          # after a restart: anything missing from master.log
                ph.restored = True
                ph.pending = sorted(set(ph.pending) | set(recheck_blocks(ph)))
            if not ph.dealt and src and src.fr >= ph.hi:
                if any(x.down and t - x.down_since < 1800 for x in hosts if x.kind in ph.kinds and not x.err):
                    continue
                ph.pending = recheck_blocks(ph)
                ph.dealt = ph.restored = True
                alerts.append("phase %d: dealing %d recheck blocks (%.3g primes) to %s hosts"
                              % (ph.i + 1, len(ph.pending), sum(est(*b) for b in ph.pending), ",".join(ph.kinds)))
            if ph.pending: deliver(ph, live)
        progress = True
        while progress:
            progress = False
            for h in live:
                if h.need_total() / h.rate >= h.lead: continue
                ph = next((p for p in work if (h.kind in p.kinds or p.i == 0) and (p.F < p.hi or p.reissue)), None)
                if ph is None: continue
                if ph.bulk:
                    # deal only when the phase's hosts are all reachable (or one has been down 30 min)
                    if any(x.down and t - x.down_since < 1800 for x in hosts if x.kind in ph.kinds and not x.err):
                        continue
                    ph.pending = list(blocks(ph.F, ph.hi))
                    ph.F = ph.hi
                    deliver(ph, live)
                    progress = True
                    continue
                elig = [x for x in live if x.kind in ph.kinds or ph.i == 0]
                tot = sum(x.rate for x in elig) or 1.0
                rem = (ph.hi - ph.F) + sum(b - a for a, b in ph.reissue)
                lf = math.log(max(ph.F, 10**6))
                size = max(UNIT, int(h.rate * h.lead / 3 * lf / UNIT) * UNIT)
                # near the end: h's part of what is left such that all the queues run out together
                fin = (sum(x.need_total() for x in elig) + rem / lf) / tot
                if fin * h.rate <= h.need_total(): continue
                share = max(UNIT, int((fin * h.rate - h.need_total()) * lf / UNIT) * UNIT)
                if ph.reissue:                                # retired hosts' units first
                    lo, b = ph.reissue[0]
                    hi = min(b, (lo // UNIT) * UNIT + min(size, share))
                    if hi <= lo: hi = b
                else:
                    lo, hi = ph.F, min(ph.hi, (ph.F // UNIT) * UNIT + min(size, share))
                try: sh(h.cfg, "echo '%d %d' >> %s" % (lo, hi, h.queue))
                except Exception: continue
                if ph.reissue and ph.reissue[0][0] == lo:
                    if hi < ph.reissue[0][1]: ph.reissue[0] = (hi, ph.reissue[0][1])
                    else: ph.reissue.pop(0)
                master.write("ASSIGN %s %d %d %d\n" % (h.name, lo, hi, int(time.time())))
                record(h, lo, hi)
                progress = True
        # contiguous frontiers and the primecount checks
        for ph in work:
            while ph.fr < ph.hi:
                b = min((ph.fr // UNIT + 1) * UNIT, ph.hi)
                v = done.get((ph.fr, b))
                if v is None: break
                ph.prefix += v[1]
                ph.fr = b
            if ph.fr > ph.pc_at and (ph.fr - ph.pc_at >= ph.step or ph.fr == ph.hi):
                if ph.pi_lo is None: ph.pi_lo = primecount(ph.lo - 1) if ph.lo > 1 else 0
                want = primecount(ph.fr - 1) - ph.pi_lo
                ph.pc_at = ph.fr
                if ph.prefix != want:
                    ph.pc_ok = False
                    alerts.append("PRIMECOUNT mismatch in phase %d below %d: %d counted, pi gives %d"
                                  % (ph.i + 1, ph.fr, ph.prefix, want))
                    notify(alerts[-1])
        # status; a phase ends when the host with the most queued work up to it is done
        st = ["A298951 search   %s" % time.strftime("%Y-%m-%d %H:%M:%S"), ""]
        for ph in work:
            left = est(ph.fr, ph.hi) - (ph.done_n - ph.prefix)
            upto = [p for p in work if p.i <= ph.i]
            cum = [host_eta(h, ph) for h in live] or [0]
            un = sum(est(p.F, p.hi) + sum(est(*b) for b in p.pending + p.reissue) for p in upto)
            erate = sum(h.rate for h in live if h.kind in ph.kinds or ph.i == 0) or 1.0
            eta = max(cum) + un / erate
            st.append("phase %d  [%.4e, %.4e)  %s%s" % (ph.i + 1, ph.lo, ph.hi, ",".join(sorted(ph.kinds)),
                                                       " (bulk)" if ph.bulk else ""))
            st.append("   done to %d (%.4e, %.1f%%)   assigned to %.4e   primecount verified to %.4e %s"
                      % (ph.fr, ph.fr, 100.0 * (1 - left / max(1.0, est(ph.lo, ph.hi))), ph.F, ph.pc_at,
                         "ok" if ph.pc_ok else "MISMATCH"))
            st.append("   primes done %.4e of ~%.4e   %s" % (ph.done_n, est(ph.lo, ph.hi),
                      "complete" if ph.fr >= ph.hi else "ETA %.1f h (%s)" % (eta / 3600,
                      time.strftime("%a %b %d %H:%M", time.localtime(t + eta)))))
        for ph in rchk:
            mine = [r for r in rrng if r[3] is ph]
            dn = sum(1 for k, m in seen.items() if ph.lo <= k[0] < ph.hi and m & kbits(ph.src) and m & kbits(ph.kinds))
            tot = sum(1 for k in seen if ph.lo <= k[0] < ph.hi)
            hrs = [host_eta(h, ph) for h in hosts if h.need.get(ph.i, 0.0) > 0 and not h.retired] or [0]
            st.append("phase %d  recheck [%.4e, %.4e): %s units on %s   %s" % (ph.i + 1, ph.lo, ph.hi, ",".join(sorted(ph.src)),
                      ",".join(sorted(ph.kinds)), "dealt %d blocks (~%.3g primes)" % (len(mine), sum(est(r[0], r[1]) for r in mine))
                      if ph.dealt else "waits for [%.4g, %.4g) to finish" % (ph.lo, ph.hi)))
            st.append("   units computed by both cpu and gpu: %d of %d   mismatches: %d%s" % (dn, tot, mism[0],
                      "   ETA %.1f h (%s)" % (max(hrs) / 3600, time.strftime("%a %b %d %H:%M", time.localtime(t + max(hrs))))
                      if ph.dealt and max(hrs) > 0 else ""))
        st += ["", "units done %d   fleet %.1fM/s" % (len(done), sum(h.rate for h in live) / 1e6)]
        for h in hosts:
            st.append("  %-7s %6.1fM/s  queued %5.1f h  last unit %4.0fs ago  %s%s%s%s"
                      % (h.name, h.rate / 1e6, h.need_total() / h.rate / 3600, t - h.last_unit,
                         "RETIRED " if h.retired else "", "DOWN " if h.down else "",
                         "PAUSED " if h.paused else "", h.err or ""))
        newh = sorted({x for x in hits if (x[0], x[1]) not in KNOWN}, key=lambda x: x[1])
        st += ["", "hits: %d NEW, %d of the %d known terms re-found" % (len({(x[0], x[1]) for x in newh}),
               len({(x[0], x[1]) for x in hits} & KNOWN), len(KNOWN))] + ["  NEW H %d %d  [%s]" % x for x in newh]
        st += ["near misses |A| <= 100: %d" % len(nears)]
        st += ["", "alerts: %d" % len(alerts)] + ["  " + x for x in alerts[-20:]]
        with open(os.path.join(HERE, "status.txt.tmp"), "w") as f: f.write("\n".join(st) + "\n")
        os.replace(os.path.join(HERE, "status.txt.tmp"), os.path.join(HERE, "status.txt"))
        time.sleep(POLL)

def blocks(lo, hi):
    """BLOCK-aligned pieces of [lo, hi)"""
    while lo < hi:
        b = min(hi, (lo // BLOCK + 1) * BLOCK)
        yield lo, b
        lo = b

if __name__ == "__main__":
    main()
