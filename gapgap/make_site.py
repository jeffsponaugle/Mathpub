#!/usr/bin/env python3
"""make_site.py -- build the public web pages in site/ from the frozen record of the run.

    ./make_site.py                  from the latest logs/verified-BOUND.log that has its report and audit
    ./make_site.py --bound 4e16     from a particular one
    ./make_site.py --no-source      leave the program's source out of site/files/ (see SOURCE_FILES)
    ./make_site.py --out DIR        build into DIR and leave site/ alone (to try something out)

site/ needs nothing from anywhere else (no scripts, fonts or images from other hosts): copy it to
a web server as it is, for example
    rsync -av --delete site/ HOST:/var/www/gilbreath/
milestone.sh runs this after every audit, so site/ always shows the last verified bound.

What comes from where:
  site_src/*.html     the text of the pages; {{name}} is filled in below, {{?name}}...{{/name}} is
                      kept if name is true and {{!name}}...{{/name}} if it is not
  site_src/style.css  the one stylesheet
  site_src/check_depth.py, check_log.py     the two checkers that the Verification page offers;
                      both are run here on the files they are published with, and their output is
                      printed on that page
  logs/verified-BOUND.log, .report.txt, .audit.txt     every number about the verified range
  logs/all.log        what is computed above the bound (the meter on the first page) and the
                      statistics of depth against gap
  logs/pi_cache.txt   primecount's pi(x); compared here with the run's counts at every point of
                      PI_GRID below the bound (the build stops if one differs)
  logs/site_cache.json    results of the record checks and the checksums of the unit files, so that a
                      rebuild only does what is new

The build stops with a message if anything does not fit: a missing unit, a prime count that
differs from primecount's, a depth record that check_depth.py or `gilbreath probe` does not
reproduce, a source archive that does not build in an empty folder or does not compute the
deepest unit as published, a host name or address in anything that is published.  Text that describes OEIS (site_src/oeis.html) is written by hand: bring it and
OEIS_READ up to date when the entries change.
"""
import array
import gzip
import hashlib
import html
import io
import json
import os
import re
import shutil
import struct
import subprocess
import sys
import tarfile
import tempfile
import time
import zlib
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "site_src"
LOGS = Path(os.environ.get("GILBREATH_LOGS") or ROOT / "logs").resolve()     # another folder only for a trial
OUT = ROOT / "site"
CACHE = LOGS / "site_cache.json"
sys.path.insert(0, str(SRC))
import check_depth  # noqa: E402

AUTHOR = "Jeff Sponaugle"        # footer and <meta name="author">; "" leaves both out (LICENSE has the name too)
BY = "J. Sponaugle"              # the "by" of this run's line in the history table on the first page (user's wording)
OEIS_READ = "7 December 2026"    # when the entries described in site_src/oeis.html were last read
TARGET = 10**18                  # where the run is going (the user's decision of 6 Dec 2026; before: 10^17)
# The record gaps (maximal prime gaps) from 8e16 to 2e18, as in OEIS A005250 / A002386: (gap, the prime before it).
# The depth at each can be computed in advance, so the first page says what the ones still ahead will give.
MAXGAPS = [(1220, 80873624627234849), (1224, 203986478517455989), (1248, 218034721194214273),
           (1272, 305405826521087869), (1328, 352521223451364323), (1356, 401429925999153707),
           (1370, 418032645936712127), (1442, 804212830686677669), (1476, 1425172824437699411)]
# Grids of (up to, step): where the bound of the record is raised (milestone.sh: every 1e16; above 1e17
# a full copy of the record only every 5e16 and steps in between, see milestones()), and where pi(x) is
# compared with primecount (audit_counts.py --coarse 1e17:1e14: primecount takes longer higher up).
STEPS = [(TARGET, 10**16)]
PI_GRID = [(10**17, 10**13), (TARGET, 10**14)]
UNIT = 10**11
CHUNK = 10**16                   # the unit lines are published in files of this many numbers
ODLYZKO = 10**13
PAGES = [("index.html", "The conjecture"), ("algorithm.html", "How the search works"),
         ("verification.html", "Verification"), ("oeis.html", "OEIS sequences")]
# The program's source goes into site/files/gapgap-source.tar.gz (the user's decision of 6 Dec 2026;
# --no-source leaves it out for one build).  The scripts that drive the machines (hosts, addresses)
# and the logs stay out.  Licence (the user's choice of 6 Dec 2026): MIT for everything outside
# gpu/ (LICENSE), the GNU GPL version 3 for gpu/ (gpu/COPYING), which builds on CUDASieve.
PUBLISH_SOURCE = True
SOURCE_FILES = ["README.md", "LICENSE", "Makefile", "gilbreath.cpp", "kernels.h", "kernel_test.cpp", "rowstat.cpp",
                "audit_counts.py", "gpu"]
SOURCE_SUFFIXES = (".cpp", ".h", ".cu", ".mm", ".metal", ".py", ".patch", ".md")     # and Makefile, COPYING
GPL3_SHA256 = "3972dc9744f6499f0f9b2dbf76696f2ae7ad8af9b23dde66d6af86c9dfb36986"    # gpu/COPYING: the FSF's gpl-3.0.txt
# Nothing of this may be published: private addresses, home folders, e-mail addresses, and the names
# of the machines and accounts of the fleet.
PRIVATE = re.compile(r"\b(?:10|192\.168|172\.(?:1[6-9]|2\d|3[01]))\.\d{1,3}\.\d{1,3}(?:\.\d{1,3})?\b|/Users/\w+|/home/\w+|\w+@[\w.-]+\.\w+"
                     r"|\b(?:atom\d|mathx|jbs|jeffsponauglejbs)\b")


def die(msg):
    sys.exit(f"make_site: {msg}")


# ---------------------------------------------------------------- numbers and dates as text
def commas(n):
    return f"{n:,}"


def exact_sci(n, sup=True):
    """50000000000000000 -> 5 × 10^16, exactly (for bounds)."""
    s = str(n)
    m = s.rstrip("0")
    e = len(s) - 1
    mant = m[0] + ("." + m[1:] if len(m) > 1 else "")
    p = f"10<sup>{e}</sup>" if sup else f"10^{e}"
    if mant == "1":
        return p
    return f"{mant} × {p}" if sup else f"{mant}×{p}"


def e_tag(n):
    """50000000000000000 -> 5e16 (what primecount and the file names take)."""
    s = str(n)
    m = s.rstrip("0")
    return (m[0] + ("." + m[1:] if len(m) > 1 else "")) + "e" + str(len(s) - 1)


def grid_points(spec, upto):
    """The points of a grid of (up to, step) pairs (STEPS, PI_GRID) up to upto, in order."""
    pts, lo = [], 0
    for end, step in spec:
        if lo % step:
            die(f"grid {spec}: {lo} is not a multiple of {step}")
        pts += range(lo + step, min(end, upto) + 1, step)
        lo = end
        if lo >= upto:
            break
    return pts


def grid_text(spec, upto=None, sup=True):
    """'every multiple of 10^13 up to 10^17 and of 10^14 from there to 1.5 × 10^17' for the points of
    spec up to upto; with upto None, all of spec ('... and of 5 × 10^16 above')."""
    f = lambda n: exact_sci(n, sup)  # noqa: E731
    parts, lo = [], 0
    for end, step in spec:
        if upto is not None and lo >= upto:
            break
        parts.append((end, step))
        lo = end
    out = []
    for i, (end, step) in enumerate(parts):
        s = f"every multiple of {f(step)}" if i == 0 else f"of {f(step)}"
        if i < len(parts) - 1:
            s += f" up to {f(end)}"
        elif upto is None:
            s += " above" if i else ""
        else:
            s += f" up to {f(upto)}" if i == 0 else f" from there to {f(upto)}"
        out.append(s)
    return " and ".join(out)


def sci(x, digits=3):
    """1336094767763971 -> 1.336 × 10<sup>15</sup> (rounded)."""
    e = len(str(int(x))) - 1
    m = f"{x / 10**e:.{digits}f}"
    if m.startswith("10"):
        m, e = f"{1:.{digits}f}", e + 1
    m = m.rstrip("0").rstrip(".") if "." in m else m
    return f"10<sup>{e}</sup>" if m == "1" else f"{m} × 10<sup>{e}</sup>"


def utc(t):
    return datetime.fromtimestamp(t, timezone.utc)


def when(t):
    d = utc(t)
    return f"{d.day} {d:%b %Y}, {d:%H:%M} UTC"


def day(t):
    d = utc(t)
    return f"{d.day} {d:%B %Y}"


def size_text(n):
    for unit, k in (("GB", 10**9), ("MB", 10**6), ("kB", 10**3)):
        if n >= k:
            return f"{n / k:.1f} {unit}" if n < 10 * k else f"{n / k:.0f} {unit}"
    return f"{n} bytes"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


# ---------------------------------------------------------------- reading the logs
def fields(line):
    kv = {}
    for part in line.split()[1:]:
        k, eq, v = part.partition("=")
        if eq:
            kv[k] = v
    return kv


def milestones():
    """Every record with its report and audit: (bound, tag, [its log files from 0, in order], report, audit).
    A full milestone is logs/verified-TAG.log alone; a step (milestone.sh: the multiples of 1e16 above 1e17
    that are not multiples of 5e16) is the last full one below it followed by logs/step-TAG.log."""
    def scan(kind):
        for p in LOGS.glob(f"{kind}-*.log"):
            tag = p.name[len(kind) + 1:-len(".log")]
            try:
                b = int(float(tag))
            except ValueError:
                continue
            rep, aud = LOGS / f"{kind}-{tag}.report.txt", LOGS / f"{kind}-{tag}.audit.txt"
            if rep.exists() and aud.exists() and "pieces confirmed" in aud.read_text():
                yield b, tag, p, rep, aud
    out = [(b, tag, [p], rep, aud) for b, tag, p, rep, aud in scan("verified")]
    full = {b: paths[0] for b, tag, paths, rep, aud in out}
    for b, tag, p, rep, aud in scan("step"):
        below = [f for f in full if f < b]
        if below:                 # Run checks that the step file starts where the full one ends
            out.append((b, tag, [full[max(below)], p], rep, aud))
    return sorted(out, key=lambda m: m[0])


class Run:
    """Everything about the verified range [0, bound), from its frozen log (or logs, read one after the other)."""

    def __init__(self, paths, bound, chunk_writer):
        n = bound // UNIT
        self.bound, self.n = bound, n
        self.primes = array.array("Q")
        self.maxgap = array.array("I")
        self.maxgap_p = array.array("Q")
        self.lastbad = array.array("I")
        self.lastbad_p = array.array("Q")
        self.t = array.array("d")
        self.gpu = bytearray()
        self.t0 = float("inf")
        self.kmax = 10**9
        self.lines = {}                      # the full line of a few units, filled in later
        buf, buf_chunk = [], 0
        for path in paths:
            with open(path) as f:
                for line in f:
                    if not line.startswith("U "):
                        continue
                    kv = fields(line)
                    lo = int(kv["lo"])
                    i = len(self.primes)
                    if lo != i * UNIT:
                        die(f"{path.name}: expected the unit at {i * UNIT}, found {lo}")
                    if int(kv["hi"]) != lo + UNIT or kv["ok"] != "1":
                        die(f"{path.name}: the unit at {lo} is not a certified unit of 1e11")
                    if i >= n:
                        die(f"{path.name}: more units than the bound allows")
                    self.primes.append(int(kv["primes"]))
                    self.maxgap.append(int(kv["maxgap"]))
                    self.maxgap_p.append(int(kv["maxgap_p"]))
                    self.lastbad.append(int(kv["lastbad"]))
                    self.lastbad_p.append(int(kv["lastbad_p"]))
                    t = float(kv["t"])
                    self.t.append(t)
                    self.t0 = min(self.t0, t - float(kv["secs"]))
                    self.kmax = min(self.kmax, int(kv["kmax"]))
                    self.gpu.append(kv.get("via") == "gpu")
                    c = lo // CHUNK
                    if c != buf_chunk:
                        chunk_writer(buf_chunk, buf)
                        buf, buf_chunk = [], c
                    buf.append(line)
        if len(self.primes) != n:
            die(f"{path.name}: {len(self.primes)} units, expected {n}")
        chunk_writer(buf_chunk, buf)
        # sums and running maxima
        self.cum = array.array("Q", [0])     # cum[i] = primes below i * UNIT
        self.done_at = array.array("d")      # when everything below (i+1) * UNIT was logged
        self.records = []                    # units in which the depth exceeds all before
        self.gap_before = []                 # largest gap before each record unit
        total, latest, deepest, widest = 0, 0.0, -1, 0
        for i in range(n):
            total += self.primes[i]
            self.cum.append(total)
            latest = max(latest, self.t[i])
            self.done_at.append(latest)
            if self.lastbad[i] > deepest:
                deepest = self.lastbad[i]
                self.records.append(i)
                self.gap_before.append(widest)
            widest = max(widest, self.maxgap[i])
        self.total = total
        self.G = deepest + 1
        self.i_gap = max(range(n), key=lambda i: (self.maxgap[i], -i))
        if deepest + 64 >= self.kmax:
            die(f"depth {deepest} too close to kmax {self.kmax}")

    def pi(self, x):
        assert x % UNIT == 0 and x <= self.bound
        return self.cum[x // UNIT]


def read_all_log(path, bound):
    """Units above the bound, the time of the latest line, and depth against gap for every unit."""
    seen = {}
    with open(path) as f:
        for line in f:
            if not line.startswith("U "):
                continue
            kv = fields(line)
            lo = int(kv["lo"])
            if lo in seen or kv.get("ok") != "1" or int(kv["hi"]) != lo + UNIT:
                continue
            seen[lo] = (float(kv["t"]), int(kv["lastbad"]) + 1, int(kv["maxgap"]))
    return seen


def runs_of(los):
    """Sorted unit starts -> [(a, b)] with every unit of [a, b) present."""
    out = []
    for lo in los:
        if out and out[-1][1] == lo:
            out[-1][1] = lo + UNIT
        else:
            out.append([lo, lo + UNIT])
    return [(a, b) for a, b in out]


# ---------------------------------------------------------------- pictures
def write_png(path, width, rows, palette):
    """rows: bytes objects of palette indexes, one per line; palette: (r, g, b, alpha) tuples."""
    def chunk(tag, data):
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)
    assert all(len(r) == width for r in rows)
    raw = b"".join(b"\0" + bytes(r) for r in rows)
    png = (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", width, len(rows), 8, 3, 0, 0, 0))
           + chunk(b"PLTE", b"".join(bytes(c[:3]) for c in palette)) + chunk(b"tRNS", bytes(c[3] for c in palette))
           + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))
    path.write_bytes(png)


BLUE, ORANGE, GREY = (51, 140, 237, 255), (233, 106, 40, 255), (138, 138, 138, 96)
CLEAR = (0, 0, 0, 0)


def first_primes(count):
    out, n = [], 2
    while len(out) < count:
        if check_depth.is_prime(n):
            out.append(n)
        n += 1
    return out


def picture_top(path, cols=360, nrows=150, cell=2):
    """Rows 1..nrows of the triangle for the first `cols` primes."""
    row = first_primes(cols + nrows + 1)
    lines = []
    for k in range(1, nrows + 1):
        row = [abs(a - b) for a, b in zip(row, row[1:])]
        if row[0] != 1:
            die("a row of the picture does not start with 1")
        px = bytearray()
        for j in range(cols):
            v = row[j]
            px += bytes([3 if j == 0 else 2 if v > 2 else 1 if v == 2 else 0]) * cell
        lines += [bytes(px)] * cell
    write_png(path, cols * cell, lines, [CLEAR, GREY, ORANGE, BLUE])
    return cols * cell, nrows * cell


def picture_wedge(path, p, nrows=1240, left=1320, right=40):
    """Terms above 2 in rows 1..nrows of the columns from `left` primes before p to `right` after."""
    before, n = [], p
    while len(before) < left:
        n -= 2
        if check_depth.is_prime(n):
            before.append(n)
    after, n = [], p
    while len(after) < right + nrows + 1:
        n += 2
        if check_depth.is_prime(n):
            after.append(n)
    row = before[::-1] + [p] + after
    width = left + right + 1
    width -= width % 2
    half = [bytearray(width // 2) for _ in range(nrows // 2)]
    for k in range(1, nrows + 1):
        row = [abs(a - b) for a, b in zip(row, row[1:])]
        line = half[(k - 1) // 2]
        for j in range(width):
            if row[j] > 2:
                line[j // 2] = 1
    write_png(path, width // 2, [bytes(x) for x in half], [CLEAR, BLUE])
    return width // 2, nrows // 2, nrows


def picture_tip(path, col, G, cols=360, nrows=250, below=50, at=0.6, cell=2):
    """The lower end of the deepest wedge in the style of picture_top: rows G+below-nrows .. G-1+below in
    `cols` columns, the column of the prime `col` (where row G-1 has its last term above 2) at the fraction
    `at` from the left.  A ring around the terms above 2 of row G-1 and marks at both edges where row G
    begins.  Returns what the caption needs."""
    left = round(cols * at)
    r1 = G - 1 + below
    r0 = r1 - nrows + 1
    before, n = [], col
    while len(before) < left:
        n -= 2
        if check_depth.is_prime(n):
            before.append(n)
    after, n = [], col
    while len(after) < cols - left - 1 + r1:
        n += 2
        if check_depth.is_prime(n):
            after.append(n)
    primes = before[::-1] + [col] + after
    row, px = primes, []
    for k in range(1, r1 + 1):
        row = [abs(a - b) for a, b in zip(row, row[1:])]
        if k == G - 1:
            deepest = row[:cols]
        if k >= G and any(v > 2 for v in row[:cols]):
            die(f"the picture of the deepest place has a term above 2 in row {k}, below G = {G}")
        if k >= r0:
            px.append(bytes(2 if v > 2 else 1 if v == 2 else 0 for v in row[:cols]))
    if deepest[left] <= 2:
        die(f"row {G - 1} has no term above 2 in the column of {col}")
    a = b = left                            # the run of terms above 2 in row G-1 that holds that column
    while a > 0 and deepest[a - 1] > 2:
        a -= 1
    while b + 1 < cols and deepest[b + 1] > 2:
        b += 1
    W, H = cols * cell, nrows * cell
    img = [bytearray(c for c in line for _ in range(cell)) for line in px for _ in range(cell)]
    cx, cy = (a + b + 1) / 2 * cell, (G - 1 - r0 + 0.5) * cell
    radius = max(7 * cell, (b - a + 1) * cell / 2 + 4 * cell)
    for y in range(max(0, int(cy - radius - 2)), min(H, int(cy + radius + 3))):
        for x in range(max(0, int(cx - radius - 2)), min(W, int(cx + radius + 3))):
            if abs(((x + 0.5 - cx) ** 2 + (y + 0.5 - cy) ** 2) ** 0.5 - radius) <= 1:
                img[y][x] = 3
    y0 = (G - r0) * cell                    # the top edge of row G
    for y in (y0 - 1, y0):
        for x in list(range(5 * cell)) + list(range(W - 5 * cell, W)):
            img[y][x] = 3
    write_png(path, W, [bytes(line) for line in img], [CLEAR, GREY, ORANGE, BLUE])
    return {"w": W, "h": H, "r0": r0, "r1": r1, "cols": cols,
            "terms": deepest[a:b + 1], "first": primes[a]}


# ---------------------------------------------------------------- pieces of HTML
def small_triangle(count=12):
    row = first_primes(count)
    out = ['<div class="tri" role="img" aria-label="The triangle of absolute differences of the first '
           f'{count} primes. Every row after the first begins with 1.">']
    k = 0
    while row:
        cells = []
        for j, v in enumerate(row):
            cls = "p" if k == 0 else "one" if j == 0 else "big" if v > 2 else "z" if v == 0 else ""
            cells.append(f'<span class="{cls}">{v}</span>' if cls else f"<span>{v}</span>")
        out.append(f'<div style="padding-left:calc({k} * (1.15em + 1px))">' + "".join(cells) + "</div>")
        row = [abs(a - b) for a, b in zip(row, row[1:])]
        if row and k >= 0 and row[0] != 1:
            die("the small triangle is wrong")
        k += 1
    out.append("</div>")
    return "\n".join(out)


def render(text, ctx):
    def cond(m):
        return m.group(3) if bool(ctx[m.group(2)]) == (m.group(1) == "?") else ""
    while True:        # again for a condition inside a condition
        new = re.sub(r"\{\{([?!])(\w+)\}\}(.*?)\{\{/\2\}\}", cond, text, flags=re.S)
        if new == text:
            break
        text = new
    return re.sub(r"\{\{(\w+)\}\}", lambda m: str(ctx[m.group(1)]), text)


def source_check(tgz, lo, chunk_gz, key, cache):
    """The published archive, unpacked in an empty folder: build it, run the kernel test, compute the unit at
    `lo` on one core and compare every result with the published line.  Returns what compare_logs.py prints."""
    if cache.get("source", {}).get("key") == key:
        return cache["source"]["out"]
    print("  source: building the archive in an empty folder and computing one unit with it ...", flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        with tarfile.open(tgz) as tar:
            if hasattr(tarfile, "data_filter"):
                tar.extractall(tmp, filter="data")
            else:       # no extraction filters before Python 3.9.17 (the Studio has 3.9.6): check the names here
                for m in tar.getmembers():
                    if not (m.isfile() or m.isdir()) or m.name.startswith("/") or ".." in Path(m.name).parts:
                        die(f"source: unexpected member {m.name!r} in {tgz}")
                tar.extractall(tmp)
        d = Path(tmp) / "gapgap"

        def sh(*cmd):
            r = subprocess.run(cmd, cwd=d, capture_output=True, text=True)
            if r.returncode:
                die("source: `" + " ".join(cmd) + "` fails in a clean copy of the archive:\n" + (r.stdout + r.stderr)[-2000:])
            return r.stdout
        sh("make", "gilbreath", "kernel_test")
        sh("./kernel_test")
        t = time.time()
        sh("./gilbreath", "run", "--from", str(lo), "--to", str(lo + UNIT), "--threads", "1", "--allow-battery", "--log", "one.log")
        secs = time.time() - t
        with gzip.open(chunk_gz, "rb") as f, open(d / "published.log", "wb") as g:
            shutil.copyfileobj(f, g)
        out = sh(sys.executable, "gpu/compare_logs.py", "one.log", "published.log").strip()
        if "one.log: 1 unit in" not in out or "different: 0   not in the reference logs: 0" not in out:
            die("source: the unit computed from a clean copy of the archive is not the published one:\n" + out)
    print(f"  source: unit {lo} computed again in {secs:.0f} s, identical to the published line")
    cache["source"] = {"key": key, "out": out, "secs": round(secs)}
    return out


TIP_SCRIPT = """<script>
(function () {
  var tip;
  function show(e) {
    var el = e.currentTarget;
    if (!tip) { tip = document.createElement('div'); tip.className = 'tip'; document.body.appendChild(tip); }
    tip.textContent = el.getAttribute('data-tip');
    tip.hidden = false;
    var r = el.getBoundingClientRect();
    var x = r.left + r.width / 2 - tip.offsetWidth / 2;
    tip.style.left = Math.max(8, Math.min(window.innerWidth - tip.offsetWidth - 8, x)) + 'px';
    tip.style.top = Math.max(8, r.top - tip.offsetHeight - 8) + 'px';
  }
  function hide() { if (tip) tip.hidden = true; }
  var marks = document.querySelectorAll('.meter i');
  for (var i = 0; i < marks.length; i++) {
    marks[i].addEventListener('pointerenter', show);
    marks[i].addEventListener('focus', show);
    marks[i].addEventListener('pointerleave', hide);
    marks[i].addEventListener('blur', hide);
  }
})();
</script>"""


def main():
    global OUT
    args = sys.argv[1:]
    with_source = (PUBLISH_SOURCE or "--with-source" in args) and "--no-source" not in args
    if "--out" in args:
        OUT = Path(args[args.index("--out") + 1]).resolve()
    want = None
    if "--bound" in args:
        want = int(float(args[args.index("--bound") + 1]))
    ms = milestones()
    if want is not None:
        ms = [m for m in ms if m[0] == want]
    if not ms:
        die("no logs/verified-BOUND.log with its report and audit")
    bound, tag, log_paths, rep_path, aud_path = ms[-1]
    started = time.time()
    print(f"building site/ for all primes below {tag} ...", flush=True)
    cache = json.loads(CACHE.read_text()) if CACHE.exists() else {}
    cache.setdefault("chunks", {})
    cache.setdefault("depth", {})
    cache.setdefault("probe", {})
    cache.setdefault("ahead", {})

    for d in ("data", "files", "img"):
        (OUT / d).mkdir(parents=True, exist_ok=True)
    keep = set()            # everything that belongs in site/ this time
    files = []              # (path below site/, description) for the table on the Verification page

    # -------- the unit lines, in files of 1e16 numbers
    def chunk_writer(c, lines):
        if not lines:
            return
        a, b = c * CHUNK, min((c + 1) * CHUNK, bound)
        name = f"data/units-{c:02d}e16.log.gz"
        text = (f"# Gilbreath's conjecture, verification record: the units of 1e11 numbers from {a} to {b}\n"
                f"# one line per unit; the fields are explained on the page verification.html\n" + "".join(lines))
        raw = text.encode()
        digest = hashlib.sha256(raw).hexdigest()
        path = OUT / name
        if not (path.exists() and cache["chunks"].get(name) == digest):
            path.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
            cache["chunks"][name] = digest
            print(f"  wrote {name}", flush=True)
        keep.add(name)
        files.append((name, f"The unit lines from {exact_sci(a) if a else '0'} to {exact_sci(b)}: "
                            f"{commas(len(lines))} lines, gzip."))

    run = Run(log_paths, bound, chunk_writer)
    n = run.n
    report = rep_path.read_text()
    m = re.search(r"number of primes\s*:\s*(\d+)", report)
    if not m or int(m.group(1)) != run.total:
        die("the report's number of primes is not the sum of the unit lines")
    m = re.search(r"pi\(x\) checks\s*:\s*(\d+), all ok", report)
    if not m:
        die("the report does not say that all pi(x) checks are ok")
    pi_checks = int(m.group(1))
    if not re.search(r"head: d_k\(1\)=1.*: ok", report):
        die("the report does not confirm the head of the triangle")
    audit = aud_path.read_text().strip().splitlines()[-1]
    m = re.match(r"(\d+) pieces confirmed by primecount: (\d+) units \((\d+) via GPU\).*; 0 wrong, 0 conflicts", audit)
    if not m:
        die(f"unexpected last line of the audit: {audit}")
    audit_pieces, audit_units, audit_gpu = map(int, m.groups())

    # -------- pi(x) at the points of PI_GRID (multiples of 1e13, of 1e14 above 1e17): the run against primecount
    pc = {}
    for line in (LOGS / "pi_cache.txt").read_text().splitlines():
        f = line.split()
        if len(f) == 2:
            pc[int(f[0])] = int(f[1])
    pi_lines, pi_n = [], 0
    for x in grid_points(PI_GRID, bound):
        ours = run.pi(x)
        if x in pc:
            if pc[x] != ours:
                die(f"pi({x}): the run counts {ours}, primecount {pc[x]}")
            pi_n += 1
        pi_lines.append(f"{x} {ours}{'' if x in pc else '   # not compared with primecount'}")
    if pi_n < len(pi_lines):
        print(f"  note: primecount's value is missing at {len(pi_lines) - pi_n} of the {len(pi_lines)} points")
    name = "data/pi_1e13.txt"      # the name it had when the grid was 1e13 throughout; kept for the links to it
    (OUT / name).write_text(
        f"# pi(x), the number of primes below x, at {grid_text(PI_GRID, bound, False)}\n"
        "# column 2 is the sum of the prime counts of the unit lines; primecount gives the same value\n"
        "# at every x (compared when this file was written), unless a line says otherwise\n" + "\n".join(pi_lines) + "\n")
    keep.add(name)
    files.append((name, f"π(<var>x</var>) at {grid_text(PI_GRID, bound)}: "
                        f"{commas(len(pi_lines))} values, the same from the run and from primecount."))

    # -------- the depth records, each recomputed from the primes alone
    probe_bin = next((b for b in (ROOT / "gilbreath-live", ROOT / "gilbreath") if b.exists()), None)
    if not probe_bin:      # the Verification page says that `probe` agrees at every record
        die("no ./gilbreath-live or ./gilbreath to run `probe` with")
    recs = []
    for i, before in zip(run.records, run.gap_before):
        G, near = run.lastbad[i] + 1, run.lastbad_p[i]
        key = f"{near}:{G}"
        if key not in cache["depth"]:
            r = check_depth.check(near, 150000)
            cache["depth"][key] = [r["G"], r["column_prime"], r["gap"], r["gap_after"]]
            print(f"  check_depth: G = {r['G']} near {near}", flush=True)
        g2, col, gap, gap_after = cache["depth"][key]
        if g2 != G:
            die(f"check_depth.py finds G = {g2} near {near}, the log says {G}")
        if run.gpu[i] and col != near:
            die(f"GPU unit at {i * UNIT}: lastbad_p {near} is not the column {col} of the last term above 2")
        if key not in cache["probe"]:
            out = subprocess.run([str(probe_bin), "probe", str(col)], capture_output=True, text=True).stdout
            pm = re.search(r"G = (\d+)", out)
            cache["probe"][key] = int(pm.group(1)) if pm else -1
        if cache["probe"][key] != G:
            die(f"`probe {col}` gives G = {cache['probe'][key]}, the log says {G}")
        maximal = gap > before and (gap == run.maxgap[i] or run.maxgap_p[i] > gap_after)
        recs.append({"G": G, "col": col, "gap": gap, "gap_after": gap_after, "maximal": maximal,
                     "unit": i * UNIT, "gpu": bool(run.gpu[i]), "t": run.t[i]})
    top = recs[-1]
    name = "data/records.txt"
    (OUT / name).write_text(
        "# Places where the triangle of absolute differences of the primes is deeper than anywhere before.\n"
        "# G: the first row without a term above 2 (so row G-1 still has one); prime: the prime in whose\n"
        "# column the last term above 2 of row G-1 stands; gap, after: the largest gap between consecutive\n"
        "# primes near that place and the prime it follows; maximal: yes if that gap is larger than every\n"
        "# gap before it; unit: start of the unit of 1e11 numbers that holds the place.\n"
        "# One line per unit in which the depth grows.  Check with: python3 check_depth.py --table records.txt\n"
        "# G prime gap after maximal unit\n"
        + "".join(f"{r['G']} {r['col']} {r['gap']} {r['gap_after']} {'yes' if r['maximal'] else 'no'} {r['unit']}\n"
                  for r in recs))
    keep.add(name)
    files.append((name, f"The {len(recs)} places where the depth grows, from 417 in the first unit to {top['G']}."))

    # -------- a summary per 1e15
    lines = ["# per stretch of 1e15 numbers: from, to, primes, pi(to), largest gap, after the prime, depth G, near the prime\n"]
    per = 10**15 // UNIT
    for s in range(0, n, per):
        e = min(n, s + per)
        ig = max(range(s, e), key=lambda i: (run.maxgap[i], -i))
        ib = max(range(s, e), key=lambda i: (run.lastbad[i], -i))
        lines.append(f"{s * UNIT} {e * UNIT} {run.cum[e] - run.cum[s]} {run.cum[e]} {run.maxgap[ig]} {run.maxgap_p[ig]} "
                     f"{run.lastbad[ib] + 1} {run.lastbad_p[ib]}\n")
    name = "data/summary_1e15.txt"
    (OUT / name).write_text("".join(lines))
    keep.add(name)
    files.append((name, "For every stretch of 10<sup>15</sup> numbers: its number of primes, its largest gap and its deepest place."))

    # -------- report, audit, the two checkers
    for src, name, what in (
            (rep_path, f"data/verified-{tag}.report.txt", "The program&rsquo;s own report on the unit lines: the statement in full, and π(<var>x</var>) and the depth as the range grows."),
            (aud_path, f"data/verified-{tag}.audit.txt", "The last count audit: the stretches whose prime counts primecount confirms, including blocks still running above the bound."),
            (SRC / "check_depth.py", "files/check_depth.py", "Recomputes the depth near a prime from the primes alone. Python 3, no packages. MIT licence."),
            (SRC / "check_log.py", "files/check_log.py", "Checks the unit lines for completeness and against the table of π(<var>x</var>). Python 3, no packages. MIT licence.")):
        if src.suffix == ".py" and "SPDX-License-Identifier: MIT" not in src.read_text():
            die(f"{src.name} has lost its licence notice (MIT, the user's choice of 6 Dec 2026)")
        shutil.copyfile(src, OUT / name)
        keep.add(name)
        files.append((name, what))

    # -------- what is computed above the bound (logs/all.log)
    allu = read_all_log(LOGS / "all.log", bound) if (LOGS / "all.log").exists() else {}
    above = sorted(lo for lo in allu if bound <= lo < TARGET)
    runs = runs_of(above)
    asof = max([run.done_at[-1]] + [v[0] for v in allu.values()])
    recent = sum(1 for v in allu.values() if v[0] > asof - 3600)
    rate = recent / 3600 * UNIT
    done_units = n + len(above)
    todo_units = TARGET // UNIT - done_units
    running = bound < TARGET
    eta = asof + todo_units * UNIT / rate if running and rate > 0 else None
    days_left = (eta - asof) / 86400 if eta else 0
    ratios = sorted(g / mg for _, g, mg in allu.values())
    excess = max((g - mg for _, g, mg in allu.values()), default=0)
    q = (lambda f: ratios[min(len(ratios) - 1, int(f * len(ratios)))]) if ratios else (lambda f: 0)

    # -------- pictures
    tri_name = "triangle-top.png"
    tri_w, tri_h = picture_top(OUT / "img" / tri_name)
    wedge_name = f"wedge-{top['gap_after']}.png"
    wkey = f"wedge:{wedge_name}"
    if (OUT / "img" / wedge_name).exists() and wkey in cache:
        wedge_w, wedge_h, wedge_rows = cache[wkey]
    else:
        wedge_w, wedge_h, wedge_rows = picture_wedge(OUT / "img" / wedge_name, top["gap_after"],
                                                     nrows=2 * ((top["G"] + 60) // 2))
        cache[wkey] = [wedge_w, wedge_h, wedge_rows]
    tip_name = f"tip-{top['col']}.png"
    tkey = f"tip:{tip_name}:{top['G']}"
    if not ((OUT / "img" / tip_name).exists() and tkey in cache):
        cache[tkey] = picture_tip(OUT / "img" / tip_name, top["col"], top["G"])
    tip = cache[tkey]
    words = ["no", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine"]
    nt = len(tip["terms"])
    tip_terms = (f"{words[nt] if nt < 10 else nt} term{'s' if nt > 1 else ''} "
                 + (f"equal to {tip['terms'][0]}" if len(set(tip["terms"])) == 1
                    else f"({', '.join(map(str, tip['terms']))})"))
    tip_where = (f"in the column of the prime {tip['first']}"
                 + (f" and the next {words[nt - 1] if nt < 11 else nt - 1}" if nt > 1 else ""))
    keep.update({f"img/{tri_name}", f"img/{wedge_name}", f"img/{tip_name}"})

    # -------- the status card
    def pct(x):
        return f"{100 * x / TARGET:.4f}".rstrip("0").rstrip(".")

    def span(a, b):
        return f"{a / 1e16:.4f} to {b / 1e16:.4f} × 10^16"
    marks = [f'<i class="v" style="left:0;width:{pct(bound)}%" tabindex="0" '
             f'data-tip="Verified: every prime below {exact_sci(bound, False)}"></i>']
    shown = []              # runs with only a few units missing between them are drawn as one mark
    for a, b in runs:
        if shown and a - shown[-1][1] <= 50 * UNIT:
            shown[-1][1], shown[-1][2] = b, shown[-1][2] + (b - a) // UNIT
        else:
            shown.append([a, b, (b - a) // UNIT])
    for a, b, count in shown:
        marks.append(f'<i style="left:{pct(a)}%;width:{pct(b - a)}%" tabindex="0" '
                     f'data-tip="Computed: {span(a, b)} ({commas(count)} units)"></i>')
    ticks = "".join(f'<span style="left:{pct(x)}%">{exact_sci(x) if x else "0"}</span>'
                    for x in (0, TARGET // 4, TARGET // 2, 3 * TARGET // 4, TARGET))
    pct_done = f"{100 * done_units / (TARGET // UNIT):.1f}"
    times = bound // ODLYZKO
    d_reached = utc(run.done_at[-1])
    tiles = [("Primes checked", sci(run.total), commas(run.total)),
             ("Deepest row with a term above 2", str(top["G"] - 1), f"depth <var>G</var> = {top['G']}"),
             ("Reached", f"{d_reached.day} {d_reached:%b %Y}", f"{d_reached:%H:%M} UTC"),
             ("Beyond the bound of 1993", f"{commas(times)} ×", "Odlyzko: 10<sup>13</sup>")]
    card = ['<section class="status" aria-label="Where the search stands">',
            '<p class="eyebrow">Where the search stands</p>',
            f'<p class="hero">{exact_sci(bound)}</p>',
            f'<p class="hero-label">The conjecture holds for every prime below this bound: the first {commas(run.total)} primes, '
            'and as many rows of the triangle.</p>',
            '<ul class="tiles">'
            + "".join(f'<li><span class="k">{k}</span><span class="v">{v}</span><span class="s">{s}</span></li>' for k, v, s in tiles)
            + "</ul>"]
    if running:
        card += [f'<p class="meter-title">On the way to {exact_sci(TARGET)}</p>',
                 f'<div class="meter" role="group" aria-label="Progress: everything below {exact_sci(bound, False)} is verified, '
                 f'{pct_done}% of the range up to {exact_sci(TARGET, False)} is computed.">' + "".join(marks) + "</div>",
                 f'<div class="scale" aria-hidden="true">{ticks}</div>',
                 '<ul class="legend"><li><b class="v"></b>verified from 0 without a gap, counts audited</li>'
                 '<li><b class="c"></b>computed, waiting for what lies below</li><li><b></b>still to do</li></ul>',
                 f'<p class="asof">The run goes on to {exact_sci(TARGET)}. {pct_done}% of that range is computed, at about {sci(rate, 1)} '
                 f'numbers per second. The bound above is raised step by step, at {grid_text(STEPS)}, when '
                 'all records below it are in and their prime counts are confirmed.'
                 + ("" if not eta else
                    f" At this speed the rest would take about {days_left:.0f} more days; the speed falls slowly as the numbers grow."
                    if days_left > 3 else f" Expected end: {utc(eta).day} {utc(eta):%B %Y}, about {utc(eta + 1800):%H}h UTC.")
                 + f" State of {when(asof)}.</p>"]
    else:
        card += [f'<p class="asof">The run to {exact_sci(TARGET)} is complete. State of {when(asof)}.</p>']
    card.append("</section>")

    # -------- tables
    rec_rows = "\n".join(
        f'<tr><td class="num">{r["G"]}</td><td class="num">{r["col"]}</td><td class="num">{r["gap"]}</td>'
        f'<td class="num">{r["gap_after"]}</td><td class="remark">{"maximal gap" if r["maximal"] else ""}</td></tr>'
        for r in recs if r["G"] >= 635)
    marks_t = sorted({b for b in range(CHUNK, bound + 1, CHUNK)} | {bound})
    timeline = "\n".join(
        f'<tr><td class="num">{exact_sci(b)}</td><td class="num">{when(run.done_at[b // UNIT - 1])[:-4]}</td>'
        f'<td class="num">{(run.done_at[b // UNIT - 1] - run.t0) / 3600:.0f}</td></tr>' for b in marks_t)
    history = (f'<tr class="ours"><td class="n">2026</td><td>{BY} ({d_reached.day} {d_reached:%B})</td>'
               f'<td class="num">{exact_sci(bound)}</td><td class="num">{sci(run.total, 2)}</td><td class="num">{top["G"]}</td></tr>')

    # -------- the program's source
    source_name = "gapgap-source.tar.gz"
    compare_out, source_n = "", 0
    if with_source:
        members = []
        for entry in SOURCE_FILES:
            p = ROOT / entry
            if not p.exists():
                die(f"source: {entry} is missing")
            members += [p] if p.is_file() else sorted(
                q for q in p.rglob("*") if q.is_file() and "__pycache__" not in q.parts
                and (q.suffix in SOURCE_SUFFIXES or q.name in ("Makefile", "COPYING")))
        code = hashlib.sha256()         # everything but the README: what the clean build depends on
        for p in members:
            rel = str(p.relative_to(ROOT))
            raw = p.read_bytes()
            if p.suffix != ".md":
                code.update(rel.encode() + b"\0" + raw + b"\0")
            if p.name == "COPYING":     # the licence text, taken as it is
                if hashlib.sha256(raw).hexdigest() != GPL3_SHA256:
                    die(f"source: {rel} is not the text of the GNU GPL version 3")
                continue
            try:
                text = raw.decode()
            except UnicodeDecodeError:
                die(f"source: {rel} is not a text file")
            if p.suffix == ".patch":      # only what the patch adds is ours; the rest quotes the patched project
                text = "\n".join(line for line in text.splitlines() if line.startswith("+"))
            if rel == "LICENSE" and not ("MIT License" in text and "gpu/COPYING" in text and "Permission is hereby granted" in text):
                die("source: LICENSE is not the MIT licence with the note that gpu/ is under the GPL")
            found = PRIVATE.search(text)
            if found:
                die(f"source: {rel} contains '{found.group(0)}'; take it out of the file or of SOURCE_FILES")
        buf = io.BytesIO()              # the same bytes for the same files, whenever it is built
        with tarfile.open(fileobj=buf, mode="w", format=tarfile.USTAR_FORMAT) as tar:
            for p in members:
                info = tar.gettarinfo(str(p), arcname=f"gapgap/{p.relative_to(ROOT)}")
                info.uid = info.gid = 0
                info.uname = info.gname = ""
                info.mode = 0o755 if info.mode & 0o100 else 0o644
                info.mtime = int(info.mtime)
                with open(p, "rb") as f:
                    tar.addfile(info, f)
        blob = gzip.compress(buf.getvalue(), 9, mtime=0)
        tgz = OUT / "files" / source_name
        if not tgz.exists() or tgz.read_bytes() != blob:
            tgz.write_bytes(blob)
        source_n = len(members)
        chunk_gz = OUT / f"data/units-{top['unit'] // CHUNK:02d}e16.log.gz"
        compare_out = source_check(tgz, top["unit"], chunk_gz, f"{code.hexdigest()}:{top['unit']}", cache)
        keep.add(f"files/{source_name}")
        files.append((f"files/{source_name}", f"The source of the program: the verifier, its tests and the GPU paths ({source_n} files). "
                      "MIT licence; the folder for GPUs GPL version 3."))

    # -------- checksums, and the two checkers run on what is published
    names = sorted(f for f in keep if not f.startswith("img/"))
    sums = "".join(f"{sha256(OUT / f)}  {f}\n" for f in names)
    (OUT / "SHA256SUMS").write_text(sums)
    keep.add("SHA256SUMS")
    out_depth = subprocess.run([sys.executable, "files/check_depth.py", str(top["gap_after"])], cwd=OUT,
                               capture_output=True, text=True)
    if out_depth.returncode or f"G = {top['G']}" not in out_depth.stdout:
        die("files/check_depth.py does not reproduce the record: " + out_depth.stdout + out_depth.stderr)
    out_log = subprocess.run([sys.executable, "files/check_log.py", "--pi", "data/pi_1e13.txt"]
                             + sorted(f for f in keep if f.startswith("data/units-")), cwd=OUT, capture_output=True, text=True)
    if out_log.returncode or f"number of primes below {bound}: {run.total}" not in out_log.stdout:
        die("files/check_log.py fails on the published files: " + out_log.stdout + out_log.stderr)
    rejects = 0
    for p in list(LOGS.glob("*.log")) + [ROOT / "mac.log"]:
        if p.exists() and not p.name.startswith(("all", "verified-", "step-")):
            rejects += sum(1 for line in open(p) if line.lower().startswith("# gpu"))
    if rejects:
        die(f"{rejects} rejected GPU units in the logs: the Verification page says there are none; change its text")

    file_rows = "\n".join(
        f'<tr><td class="n"><a href="{f}">{f.split("/", 1)[1]}</a></td><td>{what}</td>'
        f'<td class="num">{size_text((OUT / f).stat().st_size)}</td></tr>' for f, what in files)
    example = None
    for p in log_paths:
        with open(p) as f:
            example = example or next((line for line in f if line.startswith(f"U lo={top['unit']} ")), None)
    if not example:
        die(f"the line of the unit {top['unit']} is not in the record")

    # -------- what the record gaps still ahead will give
    forecast, floor = "", top["G"]
    ahead = [(g, pr) for g, pr in MAXGAPS if bound <= pr < TARGET]
    if running and ahead:
        local = []
        for g, pr in ahead:
            if str(pr) not in cache["ahead"]:
                r = check_depth.check(pr)
                if (r["gap"], r["gap_after"]) != (g, pr):
                    die(f"MAXGAPS: the largest gap near {pr} is {r['gap']} after {r['gap_after']}, not {g}")
                cache["ahead"][str(pr)] = r["G"]
            local.append((cache["ahead"][str(pr)], g, pr))
        bg, gg, gp = max(local)
        biggest = max(g for g, pr in MAXGAPS if pr < TARGET)
        floor = max(floor, bg)
        words = "no one two three four five six seven eight nine ten eleven twelve".split()
        count = words[len(ahead)] if len(ahead) < len(words) else str(len(ahead))
        forecast = (f"<p>No prime gap below {exact_sci(TARGET)} is larger than {biggest}, and the {count} record gap{'s' if len(ahead) != 1 else ''} "
                    f"that still lie{'' if len(ahead) != 1 else 's'} ahead {'are' if len(ahead) != 1 else 'is'} known. The depth at each of them can be computed in advance. ")
        if bg > top["G"]:
            forecast += (f"The deepest is the gap of {gg} after {gp}, with a depth of {bg}: the depth for the whole search will "
                         f"therefore grow to at least {bg} when it passes {sci(gp, 2)}. ")
        else:
            forecast += (f"None of them reaches the present {top['G']}; the deepest, the gap of {gg} after {gp}, gives {bg}. "
                         "A larger depth can then only come from a gap that is not a record, as has happened before. ")
        forecast += (f"A depth beyond {biggest + excess}, which is that largest gap plus the {excess} rows by which the deepest unit so far "
                     "exceeds its own largest gap, would be without precedent in this run.</p>")

    # the deepest GPU unit of every stretch of 1e16 above 5e16 is recomputed on the CPU path at its milestone
    # (logs/gpu-validation/buckets/records-BOUND.*): the Verification page says up to where that has been done
    recheck = 0       # the deepest GPU unit of every step of the bound from 6e16 on, recomputed by the CPU path
    for b in grid_points(STEPS, bound):
        if b < 6 * 10**16:
            continue
        if not (LOGS / "gpu-validation" / "buckets" / f"records-{e_tag(b)}.cpu.log").exists():
            break
        recheck = b

    g17 = max((r["G"] for r in recs if r["unit"] < 10**17), default=0)
    later = [r["G"] for r in recs if r["unit"] >= 10**16]
    listed = ", ".join(map(str, later[:-1])) + (" and " if len(later) > 1 else "") + str(later[-1]) if later else ""
    ig = run.i_gap
    ctx = {
        "bound_html": exact_sci(bound), "bound_plain": exact_sci(bound, False), "bound_e": e_tag(bound),
        "pi_bound": commas(run.total), "pi_bound_raw": run.total, "pi_bound_sci": sci(run.total),
        "k_rows": commas(run.total + top["G"] - 1), "G": top["G"], "lastbad": top["G"] - 1,
        "margin_sci": sci(run.total / top["G"], 1), "n_units": commas(n), "n_gpu_units": commas(sum(run.gpu)),
        "rec_col": top["col"], "rec_gap": top["gap"], "rec_gap_after": top["gap_after"],
        "rec_exceeds": top["G"] - 1 > run.maxgap[ig], "maxgap": run.maxgap[ig], "maxgap_after": run.maxgap_p[ig],
        "reached_utc": when(run.done_at[-1]), "running": running, "start_utc": when(run.t0),
        "status_card": "\n".join(card) + ("\n" + TIP_SCRIPT if running else ""),
        "triangle_small": small_triangle(), "triangle_img": tri_name, "triangle_w": tri_w, "triangle_h": tri_h,
        "triangle_rows": tri_h // 2, "triangle_cols": tri_w // 2,
        "wedge_img": wedge_name, "wedge_w": wedge_w, "wedge_h": wedge_h, "wedge_rows": wedge_rows,
        "tip_img": tip_name, "tip_w": tip["w"], "tip_h": tip["h"], "tip_r0": tip["r0"], "tip_r1": tip["r1"],
        "tip_cols": tip["cols"], "tip_terms": tip_terms, "tip_where": tip_where,
        "history_ours": history, "pi_15e14_sci": sci(run.pi(15 * 10**14), 2) if bound >= 15 * 10**14 else "",
        "records_rows": rec_rows, "timeline_rows": timeline, "files_rows": file_rows,
        "stat_units": commas(len(allu)), "stat_median": f"{q(0.5):.2f}", "stat_p1": f"{q(0.01):.2f}",
        "stat_p99": f"{q(0.99):.2f}", "stat_excess": excess,
        "pi13_n": commas(pi_n), "pi_grid_html": grid_text(PI_GRID, bound), "pi_checks": pi_checks,
        "audit_pieces": commas(audit_pieces),
        "audit_units": commas(audit_units), "audit_gpu": commas(audit_gpu),
        "check_depth_out": html.escape(out_depth.stdout.strip()), "check_log_out": html.escape(out_log.stdout.strip()),
        "example_line": html.escape(example.strip()), "has_source": with_source, "source_name": source_name,
        "source_n": source_n, "source_lo": top["unit"], "source_hi": top["unit"] + UNIT, "source_unit_gpu": top["gpu"],
        "source_chunk": f"units-{top['unit'] // CHUNK:02d}e16.log.gz", "compare_out": html.escape(compare_out),
        "oeis_read": OEIS_READ,
        # "prepared, not yet entered": the OEIS session prepared the data for the primes below 1e17 on 7 Dec 2026;
        # when they are entered at OEIS, change these three texts and OEIS_READ
        "oeis_rows_next": ((f"Rows 969 to {g17 - 1}, from the primes below 10<sup>17</sup>: prepared, not yet entered."
                            + (f" The search has since found terms above 2 down to row {top['G'] - 1}." if top["G"] > g17 else ""))
                           if bound >= 10**17 else
                           f"Rows 969 to {top['G'] - 1}: the search has found terms above 2 that deep. Their exact values "
                           "will be submitted when the search has passed 10<sup>17</sup>." if top["G"] - 1 > 968 else "Nothing yet."),
        "oeis_incr_next": (f"The increases above 10<sup>16</sup>, where the depth has grown to {listed}"
                           + ("; those below 10<sup>17</sup> are prepared, not yet entered." if bound >= 10**17 else ".")
                           if later else "Nothing yet."),
        "oeis_a17": (f"The term for 10<sup>17</sup>, when the search has passed that bound; it will be at least {top['G']}. "
                     f"The term for 10<sup>18</sup> follows at the end of the run and will be at least {floor}."
                     if bound < 10**17 else
                     f"The term for 10<sup>17</sup>: {g17}, prepared, not yet entered. The term for 10<sup>18</sup>, when the "
                     f"run ends, will be at least {floor}." if running else
                     f"The terms for 10<sup>17</sup> and 10<sup>18</sup>: {g17} and {top['G']}."),
        "forecast": forecast, "below17": bound < 10**17, "target_html": exact_sci(TARGET),
        "recheck": recheck > 0, "recheck_html": exact_sci(recheck) if recheck else "",
    }

    # -------- the pages
    layout = (SRC / "layout.html").read_text()
    built = when(time.time())
    footer = ((f"By {html.escape(AUTHOR)}. " if AUTHOR else "") + f"Pages built {built} from the records of the run; "
              'the data are under <a href="verification.html#files">Verification</a>.')
    for page, label in PAGES:
        head, _, body = (SRC / page).read_text().partition("\n---\n")
        meta = dict(line.split(": ", 1) for line in head.splitlines())
        nav = "".join(f'<a href="{p}"' + (' aria-current="page"' if p == page else "") + f">{l}</a>" for p, l in PAGES)
        page_ctx = dict(ctx, title=html.escape(render(meta["title"], ctx)),
                        description=html.escape(render(meta["description"], ctx), quote=True), nav=nav, footer=footer,
                        author_meta=f'<meta name="author" content="{html.escape(AUTHOR, quote=True)}">\n' if AUTHOR else "",
                        content=render(body, ctx))
        (OUT / page).write_text(render(layout, page_ctx))
        keep.add(page)
    shutil.copyfile(SRC / "style.css", OUT / "style.css")
    keep.add("style.css")

    # -------- nothing private in what is published (the unit lines are numbers only and are not read again)
    for rel in sorted(keep):
        if rel.endswith((".html", ".css", ".txt", ".py")) or rel == "SHA256SUMS":
            found = PRIVATE.search((OUT / rel).read_text())
            if found:
                die(f"{rel} contains '{found.group(0)}', which must not be published")

    # -------- nothing stale stays behind
    for p in sorted(OUT.rglob("*"), reverse=True):
        rel = str(p.relative_to(OUT))
        if p.is_file() and rel not in keep:
            p.unlink()
            print(f"  removed {rel}")
    CACHE.write_text(json.dumps(cache, indent=1))
    total_size = sum(p.stat().st_size for p in OUT.rglob("*") if p.is_file())
    print(f"{OUT.name}/: all primes below {tag}, G = {top['G']}, {commas(run.total)} primes; {len(keep)} files, "
          f"{size_text(total_size)}; state of {when(asof)}; built in {time.time() - started:.0f} s")


if __name__ == "__main__":
    main()
