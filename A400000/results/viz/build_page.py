#!/usr/bin/env python3
# build_page.py -- assemble city.html (the "10-Trillion City" page) from the data made on mathb:
# viz.json, heat.json, heat.png (viz_data.py), tall_pos.txt (seqtool find), giants.json (giants.py),
# giants3.json (giants3.py, optional).
import json, base64, os, sys
D0 = os.path.dirname(os.path.abspath(__file__))
v = json.load(open(f"{D0}/viz.json")); hm = json.load(open(f"{D0}/heat.json"))
SEG = 1 << 31
sky = []
for k, (a, b, top, c1000, c256) in enumerate(v["skyline"]):
    assert a == k * SEG + 1 and (b - a + 1 == SEG or k == len(v["skyline"]) - 1), (k, a, b)
    top = (top + [0] * 5)[:5]
    sky.append(top + [c1000])
tall = []
for line in open(f"{D0}/tall_pos.txt"):
    p = line.split()
    if len(p) >= 3: tall.append([int(p[0]), int(p[2])])
tall.sort(key=lambda t: t[1])
G = json.load(open(f"{D0}/giants.json"))["giants"]
G3 = {g["n"]: g for g in json.load(open(f"{D0}/giants3.json"))} if os.path.exists(f"{D0}/giants3.json") else {}
ref_n = 147875405265
giants = []
for g in sorted(G, key=lambda g: g["n"]):
    same = g["same_runup"]
    if g["n"] in G3: same = G3[g["n"]]["same"]
    lb = (not G3[g["n"]].get("diff_at")) if g["n"] in G3 else same >= 1 << 24   # no difference found within the window
    giants.append({"h": g["h"], "n": g["n"], "ref": g["n"] == ref_n, "same": same, "same_lb": bool(lb),
                   "first_mismatch": g["first_mismatch"][:3]})
e = v["echo"][0]
long_ = [g for g in giants if not g["ref"] and g["same"] >= 1 << 24]
short = [g for g in giants if not g["ref"] and g["same"] < 1 << 24]
fmt = lambda x: f"{x:,}"
# numbers below are from giants3.json (checked in the conversation that made this page)
runup = ("The two record giants stand 4.8 trillion buildings apart, yet the 466,145,069 buildings leading up to them "
         "are identical. The first difference, one building further back, is a single storey: 1,152 on the first giant's "
         "street, 1,151 on the second's. The other towers above 100,000 follow the same pattern. Six of them (141,451, "
         "141,203, 127,709, 127,646, 114,443 and 114,091) match the first giant's street for the last 109,425 buildings, "
         "then have a 105-storey building where it has 106. The 202,828 and 113,398 towers match it for the last "
         "28,735,311 buildings, then have 1,152 where it has 1,151.")
assert G3 and G3[4961932825110]["same"] == 466145069 and G3[8982077944554]["same"] == 28735311
data = {
    "nEnd": v["n_end"], "seg": SEG, "sky": sky, "tall": tall,
    "first": v["first"], "records": v["records"], "dist": v["dist"],
    "echo": {"start": e["start"], "after": e["after"]},
    "giants": giants, "runupText": runup,
    "echoMore": "It breaks for good at i = 3,985. Towers near 115,000 storeys lose their echo much sooner, at i = 1,247.",
    "heat": {"cols": hm["cols"], "rows": hm["rows"], "lo": hm["lo"], "hi": hm["hi"], "group": hm["group"],
             "vmax": hm["vmax_log10"], "nEnd": hm["n_end"]},
    "heatPng": "data:image/png;base64," + base64.b64encode(open(f"{D0}/heat2.png" if os.path.exists(f"{D0}/heat2.png") else f"{D0}/heat.png", "rb").read()).decode(),
}
# running mean: exact S(n) at log-spaced n <= 2^31 (mean_small.json) + the sums logged every 2^30 terms
import re, math
small = [tuple(x) for x in json.load(open(f"{D0}/mean_small.json"))]
logged = {}
for line in open(f"{D0}/progress_sums.log"):
    m = re.search(r" n=(\d+) .* sum=(\d+)", line)
    if m: logged[int(m.group(1))] = int(m.group(2))
big, last = [], -1.0
ks = sorted(n for n in logged if n > (1 << 31))
for n in ks:                                     # thin to ~500 points per decade, keep the last one
    if math.log10(n) - last >= 0.002 or n == ks[-1]: big.append((n, logged[n])); last = math.log10(n)
mean = sorted(set(small) | set(big))
mx = max(mean, key=lambda p: p[1] / p[0])
data["mean"] = [list(p) for p in mean]
data["meanMax"] = [mx[0], mx[1] / mx[0]]
assert mx[0] == 429540755, mx
tpl = open(f"{D0}/page_template.html").read()
js = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
out = tpl.replace("__DATA__", js)
open(f"{D0}/city.html", "w").write(out)
print("city.html", len(out), "bytes;", len(sky), "blocks,", len(tall), "towers >= 20000,", len(giants), "giants")
