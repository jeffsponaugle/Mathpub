#!/usr/bin/env python3
"""build_site.py -- assemble the A400000 web site (index.html, scale-model.html, first-million.html, data.html, files/).

Inputs (in website/build/data/ unless noted):
  viz.json, heat.json, heat2.png      from src/viz_data100.py on mathb (checkpoint counts)
  blockmax_100T.bin, tall_100T.txt    from src/vizscan.c over the archive (merged)
  giants100.json                      from src/giants100.py on mathb (towers >= 100000)
  progress_sums.log                   the generator's progress.log (exact sums every 2^30 terms)
  results/viz/mean_small.json, results/viz/first1M.u16, release/, results/oeis_submission/
usage: build_site.py OUT_DIR "verification sentence for the footer" "verification paragraph for the data page"
"""
import base64, hashlib, json, math, os, re, shutil, struct, sys
B = os.path.dirname(os.path.abspath(__file__)); D = f"{B}/data"; ROOT = os.path.dirname(os.path.dirname(B))
OUT, VERIFY, VERIFY_LONG = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(f"{OUT}/files/bfiles", exist_ok=True)
SEG = 1 << 31; GROUP_SKY = 10
fmt = lambda x: f"{x:,}"

# ---------------------------------------------------------------- the city (index.html)
v = json.load(open(f"{D}/viz.json")); hm = json.load(open(f"{D}/heat.json"))
NEND = v["n_end"]; assert NEND == 10**14
seg_sky = v["skyline"]
for k, (a, b, top, c1000, c256) in enumerate(seg_sky): assert a == k * SEG + 1, k
sky = []                                               # groups of GROUP_SKY segments: five tallest distinct heights, count >= 1000
for g0 in range(0, len(seg_sky), GROUP_SKY):
    grp = seg_sky[g0:g0 + GROUP_SKY]
    top = sorted({h for s in grp for h in s[2]}, reverse=True)[:5]
    sky.append((top + [0] * 5)[:5] + [sum(s[3] for s in grp)])
tall = sorted(([int(h), int(n)] for n, h in (l.split() for l in open(f"{D}/tall_100T.txt"))), key=lambda t: t[1])
dist = dict((h, c) for h, c in v["dist"])
assert sum(1 for h, n in tall if h >= 20000) == sum(c for h, c in dist.items() if h >= 20000), "tall list vs distribution"
G = json.load(open(f"{D}/giants100.json")); REF = 147875405265
giants = []
for g in sorted(G, key=lambda g: g["n"]):
    giants.append({"h": g["h"], "n": g["n"], "ref": g["n"] == REF, "same": g.get("same") or 0, "same_lb": bool(g.get("same_lb")),
                   "first_mismatch": g["first_mismatch"][:3]})
# the run-up story, from the numbers: every tower's street matches the first giant's for one of a few lengths
recs = [r for r in v["records"] if r[0] >= 100000]
rec_ns = {r[1] for r in recs}
others = [g for g in G if g["n"] != REF]
r1, r2 = [g for g in G if g["n"] == recs[1][1]][0], [g for g in G if g["n"] == recs[2][1]][0]
assert r1["same"] == r2["same"] == 466145069, (r1["same"], r2["same"])
groups = {}
for g in others: groups.setdefault((g["same"], g.get("mine"), g.get("theirs")), []).append(g)
long_extra = [g for g in groups[(r1["same"], r1["mine"], r1["theirs"])] if g["n"] not in rec_ns]
txt = [f"The three record giants stand trillions of buildings apart, yet the {fmt(r1['same'])} buildings leading up to each of them are "
       f"identical. One building further back, the first difference is a single storey: {fmt(r1['theirs'])} on the first giant's street, "
       f"{fmt(r1['mine'])} on the other two."]
for g in long_extra:
    txt.append(f"A non-record tower of {fmt(g['h'])} storeys, at n = {fmt(g['n'])}, stands at the end of the same street.")
txt.append("The second and third giants share far more: the last 213,833,971,945 buildings before them are identical, and those two "
           "streets begin at towers of 67,791 and 67,792 storeys, one storey apart.")
rest = sorted(((k, gs) for k, gs in groups.items() if k[0] != r1["same"]), key=lambda kv: -kv[0][0])
covered = sum(len(gs) for k, gs in rest)
parts = [f"{len(gs)} match the first giant's street for the last {fmt(k[0])} buildings and then have {fmt(k[1])} storeys where it has {fmt(k[2])}"
         for k, gs in rest]
txt.append(f"Every other tower of 100,000 storeys or more ({covered} of them) stands at the end of a shorter piece of the same street: "
           + "; ".join(parts) + ".")
runup = " ".join(txt)
e0 = v["echo"][0]; assert e0["n"] == REF and e0["echo_len"] == 2721
for e in v["echo"]: assert e["echo_len"] == 2721, (e["height"], e["echo_len"])
holds = [g["first_mismatch"][:2] for g in G if g["n"] in [r[1] for r in recs]]
assert all(f[0] == 2722 for f in holds), holds
lo_b = sorted(g["h"] for g in G if g["first_mismatch"][0] == 1247); hi_b = sorted(g["h"] for g in G if g["first_mismatch"][0] == 2722)
assert len(lo_b) + len(hi_b) == len(G) and max(lo_b) < 138418 <= min(hi_b), (lo_b[-3:], hi_b[:3])
echo_more = (f"After the giants it breaks for good at i = 3,985. All {len(G)} buildings of 100,000 storeys or more follow the bound: "
             f"the {len(hi_b)} of at least 138,418 storeys keep the echo exactly to i = 2,721, and the {len(lo_b)} shorter ones "
             f"({fmt(lo_b[0])} to {fmt(lo_b[-1])} storeys) lose it at i = 1,247.")
data = {"nEnd": NEND, "seg": GROUP_SKY * SEG, "sky": sky, "tall": tall, "first": v["first"], "records": v["records"], "dist": v["dist"],
        "echo": {"start": e0["start"], "after": e0["after"]}, "giants": giants, "runupText": runup,
        "echoMore": echo_more,
        "heat": {"cols": hm["cols"], "rows": hm["rows"], "lo": hm["lo"], "hi": hm["hi"], "group": hm["group"], "seg": hm["seg"],
                 "vmax": hm["vmax_log10"], "nEnd": hm["n_end"]},
        "heatPng": "data:image/png;base64," + base64.b64encode(open(f"{D}/heat2.png", "rb").read()).decode()}
small = [tuple(x) for x in json.load(open(f"{ROOT}/results/viz/mean_small.json"))]
logged = {}
for line in open(f"{D}/progress_sums.log"):
    m = re.search(r" n=(\d+) .*? sum=(\d+)", line)
    if m: logged[int(m.group(1))] = int(m.group(2))
big, last = [], -1.0
ks = sorted(n for n in logged if n > SEG and (n % (1 << 30) == 0 or n == NEND))
for n in ks:
    if math.log10(n) - last >= 0.002 or n == ks[-1]: big.append((n, logged[n])); last = math.log10(n)
mean = sorted(set(small) | set(big)); mx = max(mean, key=lambda p: p[1] / p[0]); assert mx[0] == 429540755
data["mean"] = [list(p) for p in mean]; data["meanMax"] = [mx[0], mx[1] / mx[0]]
tpl = open(f"{B}/page_template100.html").read().replace("__VERIFY__", VERIFY)
out = tpl.replace("__DATA__", json.dumps(data, separators=(",", ":")).replace("</", "<\\/"))
open(f"{OUT}/index.html", "w").write(out)
print("index.html", len(out), "bytes;", len(sky), "skyline groups,", len(tall), "towers >= 20000,", len(giants), "towers >= 100000")

# ---------------------------------------------------------------- 3D scale model (one building per 10^8 terms)
BL = 10**8
raw = open(f"{D}/blockmax_100T.bin", "rb").read(); rec = struct.unpack("<%dq" % (len(raw) // 8), raw)
NB = len(rec) // 2; assert NB == 10**6
hs, ns = rec[1::2], rec[0::2]
offs = [ns[k] - 1 - k * BL for k in range(NB)]; assert all(0 <= o < BL for o in offs)
hb = b"".join(struct.pack("<H", min(x, 65535)) for x in hs)
bigs = [[k, x] for k, x in enumerate(hs) if x >= 65535]
pb = b"".join(struct.pack("<I", o) for o in offs)
t = open(f"{B}/scale_template100.html").read()
out = t.replace("__SEQ__", base64.b64encode(hb).decode()).replace("__POS__", base64.b64encode(pb).decode()).replace("__BIG__", json.dumps(bigs))
open(f"{OUT}/scale-model.html", "w").write(out)
print("scale-model.html", len(out), "bytes; block maxima from", min(hs), "to", max(hs), "; median", sorted(hs)[NB // 2])

# ---------------------------------------------------------------- the first million in 3D
raw = open(f"{ROOT}/results/viz/first1M.u16", "rb").read(); a = struct.unpack("<%dH" % (len(raw) // 2), raw)
seq = bytes(min(x, 255) for x in a); bg = [[k, x] for k, x in enumerate(a) if x >= 255]
m = open(f"{B}/million_template100.html").read().replace("__SEQ__", base64.b64encode(seq).decode()).replace("__BIG__", json.dumps(bg))
open(f"{OUT}/first-million.html", "w").write(m)

# ---------------------------------------------------------------- files/ and data.html
for f in ("A400000_view.c", "A400000_1T.c"): shutil.copy(f"{ROOT}/release/{f}", f"{OUT}/files/{f}")
readme = open(f"{ROOT}/release/README.md").read().replace("https://YOUR-SERVER/A400000_100T.a4z", "https://<this site>/files/A400000_100T.a4z")
open(f"{OUT}/files/README.md", "w").write(readme)
names = {"b400000.txt": "A400000", "b399763.txt": "A399763", "b397493.txt": "A397493", "b400121.txt": "A400121", "b399965.txt": "A399965",
         "b399949.txt": "A399949", "b399950.txt": "A399950", "b397740.txt": "A397740", "b397809.txt": "A397809", "b397831.txt": "A397831",
         "b399194.txt": "A399194", "b399977.txt": "A399977", "b400110.txt": "A400110", "b400111.txt": "A400111", "b400133.txt": "A400133",
         "b400134.txt": "A400134", "b400183.txt": "A400183", "b400184.txt": "A400184", "b400708.txt": "A400708", "b400709.txt": "A400709"}
rows = []
for f, a_ in names.items():
    src = f"{ROOT}/results/oeis_submission/{f}"; shutil.copy(src, f"{OUT}/files/bfiles/{f}")
    lines_ = [l for l in open(src) if l.strip() and not l.startswith("#")]
    title = next((l[1:].strip() for l in open(src) if l.startswith("#")), a_)
    rows.append(f'    <tr><td><a href="https://oeis.org/{a_}">{a_}</a></td><td class="r">{len(lines_):,}</td><td><a href="files/bfiles/{f}">{f}</a> <span class="mute">{title.split(":", 1)[-1].strip()[:90]}</span></td></tr>')
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
ARCH_SHA = "23782bd2751066fab21a2f4a4317cab25543126588d6f10866782bc2b584258d"; ARCH_BYTES = 16455776321
with open(f"{OUT}/files/SHA256SUMS.txt", "w") as s:
    s.write(f"{ARCH_SHA}  A400000_100T.a4z\n")
    for f in ("A400000_view.c", "A400000_1T.c", "README.md"): s.write(f"{sha(f'{OUT}/files/{f}')}  {f}\n")
    for f in names: s.write(f"{sha(f'{OUT}/files/bfiles/{f}')}  bfiles/{f}\n")
kb = lambda p: f"{os.path.getsize(p) / 1024:.0f}"
d = open(f"{B}/data_template.html").read()
for k_, v_ in {"__ARCH_GB__": f"{ARCH_BYTES / 1e9:.2f}", "__VIEW_KB__": kb(f"{OUT}/files/A400000_view.c"), "__GEN_KB__": kb(f"{OUT}/files/A400000_1T.c"),
               "__README_KB__": kb(f"{OUT}/files/README.md"), "__SHA256__": ARCH_SHA, "__VERIFY_LONG__": VERIFY_LONG, "__BFILES__": "\n".join(rows)}.items():
    assert k_ in d, k_; d = d.replace(k_, v_)
open(f"{OUT}/data.html", "w").write(d)
print("data.html, files/:", sorted(os.listdir(f"{OUT}/files")))
