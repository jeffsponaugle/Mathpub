#!/usr/bin/env python3
"""oeis_status.py -- compare our results with what OEIS shows now; write submissions.md.

    ./oeis_status.py --fetch   download the current entry, revision history and b-file (if
                               any) of each of the 96 sequences into data/oeis_now/
                               (about one request per second)
    ./oeis_status.py           rewrite submissions.md from bfiles/ (our complete term lists),
                               data/oeis/ + data/oeis_bfiles/ (what OEIS had on Oct 4, before
                               this project), data/oeis_now/ and results/verified.json

Status of each sequence, judged against the *published* OEIS version:
    🟢 done          every term we found is in OEIS (data, or b-file when the list is too
                     long for the data field) and a comment states the search limit
    🔵 in review     OEIS has a newer, not yet approved revision (editing/proposed/reviewed);
                     the checklist still shows what the published version lacks
    🟡 partly done   OEIS has some of the new terms or the new search limit, not all of it
    🔴 not started   OEIS still shows the Oct 4 state
    ⚠️ problem       OEIS has a term below our search limit that we did not find
"""
import datetime, html, json, os, re, sys, time, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
D_BASE = os.path.join(HERE, "data", "oeis")           # Oct 4 snapshot (before this project)
D_BASEB = os.path.join(HERE, "data", "oeis_bfiles")
D_NOW = os.path.join(HERE, "data", "oeis_now")         # current OEIS (from --fetch)
D_OURS = os.path.join(HERE, "bfiles")                  # our complete lists, from collect.py
NAME = "_[name]_"
FAMS = [(29495, "Rk"), (29519, "Ld"), (61931, "Rd"), (61955, "Lk")]
DESCR = {"Lk": "left concatenation, digits reversed, zeros kept",
         "Ld": "left concatenation, digits reversed, least significant zeros dropped",
         "Rk": "right concatenation, digits reversed, zeros kept",
         "Rd": "right concatenation, digits reversed, least significant zeros dropped"}
SEQS = [first + i for first, _ in FAMS for i in range(24)]


def family(a):
    for first, tag in FAMS:
        if first <= a < first + 24: return tag, a - first + 2


def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "A061955-project-status-check"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read().decode("utf-8", "replace")


def fetch():
    os.makedirs(D_NOW, exist_ok=True)
    for a in SEQS:
        key = f"A{a:06d}"
        t = get(f"https://oeis.org/search?q=id:{key}&fmt=text"); time.sleep(1)
        open(os.path.join(D_NOW, f"{key}.txt"), "w").write(t)
        h = get(f"https://oeis.org/history?seq={key}"); time.sleep(1)
        open(os.path.join(D_NOW, f"{key}.history.html"), "w").write(h)
        bpath = os.path.join(D_NOW, f"b{a:06d}.txt")
        if f"/{key}/b{a:06d}.txt" in t:
            open(bpath, "w").write(get(f"https://oeis.org/{key}/b{a:06d}.txt")); time.sleep(1)
        elif os.path.exists(bpath):
            os.remove(bpath)
        print(f"fetched {key}", flush=True)
    open(os.path.join(D_NOW, "FETCHED"), "w").write(datetime.datetime.now().strftime("%Y-%m-%d %H:%M\n"))


# ---------------------------------------------------------------- parsing helpers

def entry(path, key):
    t = open(path).read()
    data = "".join(re.findall(rf"^%[STU] {key} (.*)$", t, re.M)).replace(" ", "")
    rev = re.search(rf"^%I {key} #(\d+) (.*)$", t, re.M)
    return dict(text=t,
                data=[int(x) for x in data.split(",") if x],
                name=re.search(rf"^%N {key} (.*)$", t, re.M).group(1),
                offset=int(re.search(rf"^%O {key} (-?\d+)", t, re.M).group(1)),
                rev=int(rev.group(1)) if rev else 0, revdate=rev.group(2).strip() if rev else "",
                comments=re.findall(rf"^%C {key} (.*)$", t, re.M),
                links=re.findall(rf"^%H {key} (.*)$", t, re.M))


def bfile_terms(path):
    if not os.path.exists(path): return None
    return [int(l.split()[1]) for l in open(path) if l.strip() and not l.lstrip().startswith("#")]


def parse_bound(s):
    s = s.replace(" ", "").rstrip(".,;)")
    m = re.fullmatch(r"(\d+(?:\.\d+)?)\*10\^(\d+)", s)
    if m: return int(float(m.group(1)) * 10 ** int(m.group(2)))
    m = re.fullmatch(r"10\^(\d+)", s)
    if m: return 10 ** int(m.group(1))
    m = re.fullmatch(r"2\^(\d+)", s)
    if m: return 2 ** int(m.group(1))
    return int(s.replace(",", "")) if re.fullmatch(r"[\d,]+", s) else 0


def stated_limit(e):
    """Largest search bound stated in a comment or b-file link ('No more terms < X', 'below X')."""
    best = 0
    for line in e["comments"] + e["links"]:
        line = html.unescape(re.sub(r"<[^>]*>", "", line))
        for m in re.finditer(r"(?:<|below|less than)\s*(\d+(?:\.\d+)?\s*\*\s*10\^\d+|10\^\d+|2\^\d+|\d[\d,]*)", line):
            best = max(best, parse_bound(m.group(1)))
    return best


def history(path):
    """(latest revision number, its author, current status) from the history page."""
    if not os.path.exists(path): return 0, "", ""
    t = html.unescape(re.sub(r"<[^>]*>", " ", open(path).read()))
    t = re.sub(r"\s+", " ", t)
    revs = list(re.finditer(r"#(\d+) by (.+?) at \w{3} \w{3} +\d+ [\d:]+ \w+ \d{4}", t))
    if not revs: return 0, "", ""
    status = ""
    for i, m in enumerate(revs):          # newest first; the first STATUS change gives the state
        seg = t[m.end(): revs[i + 1].start() if i + 1 < len(revs) else len(t)]
        s = re.search(r"STATUS (\w+) (\w+)", seg)
        if s: status = s.group(2); break
    return int(revs[0].group(1)), revs[0].group(2).strip(), status


def nice_bound(x):
    for k in range(1, 20):
        if x == 10 ** k: return f"10^{k}"
    for m in range(2, 10):
        for k in range(1, 19):
            if x == m * 10 ** k: return f"{m}*10^{k}"
    return str(x)


def wrap(key, terms):
    """Up to three %S/%T/%U lines of <= 69 characters; returns (lines, terms shown, cut?)."""
    lines, cur, cnt = [], "", []
    for t in map(str, terms):
        piece = (cur + "," if cur else "") + t
        if len(piece) > 69:
            lines.append(cur + ","); cnt.append(len(cur.split(","))); cur = t
        else:
            cur = piece
    lines.append(cur); cnt.append(len(cur.split(",")))
    out = [f"{tag} {key} {l}" for tag, l in zip(("%S", "%T", "%U"), lines[:3])]
    if len(lines) > 3: out[-1] = out[-1].rstrip(",")
    return out, sum(cnt[:3]), len(lines) > 3


# ---------------------------------------------------------------- status

def analyse(a, verified):
    key = f"A{a:06d}"
    tag, b = family(a)
    base = entry(os.path.join(D_BASE, f"{key}.txt"), key)
    base_terms = bfile_terms(os.path.join(D_BASEB, f"b{a:06d}.txt")) or base["data"]
    ours_path = os.path.join(D_OURS, f"b{a:06d}.txt")
    ours = bfile_terms(ours_path) or []
    m = re.search(r"all terms below (\S+?)\.", open(ours_path).read()) if ours else None
    bound = parse_bound(m.group(1)) if m else 0
    now = entry(os.path.join(D_NOW, f"{key}.txt"), key)
    now_b = bfile_terms(os.path.join(D_NOW, f"b{a:06d}.txt"))
    pub = sorted(set(now["data"]) | set(now_b or []))
    hrev, hauthor, hstatus = history(os.path.join(D_NOW, f"{key}.history.html"))

    new = [x for x in ours if x not in set(base_terms)]                  # found by this project
    unverified = [x for x in new if verified.get(key, {}).get(str(x)) != 0]
    problems = [x for x in pub if x < bound and x not in set(ours)]
    lines, shown, cut = wrap(key, ours)
    limit = stated_limit(now)
    need = []                                                            # what is still missing
    if cut:
        missing = [x for x in ours if x not in set(now_b or [])]
        if missing:
            need.append(f"b-file `bfiles/b{a:06d}.txt` (n = {now['offset']}..{now['offset'] + len(ours) - 1}) — "
                        + ("OEIS has none" if now_b is None else f"the OEIS b-file lacks {len(missing)} of our terms"))
        if now["data"] != ours[:len(now["data"])]:      # data must be a prefix of the full list
            need.append(f"DATA disagrees with the full list: should be the first {shown} terms")
        elif len(now["data"]) < shown:                  # room left: fill DATA with new terms
            need.append(f"extend DATA from {len(now['data'])} to the first {shown} terms")
    else:
        missing = [x for x in ours if x not in set(now["data"])]
        if missing:
            need.append(f"add {len(missing)} term{'s' * (len(missing) > 1)} to DATA")
        if now_b is not None and now_b != ours:
            need.append(f"the existing OEIS b-file is incomplete: replace it with `bfiles/b{a:06d}.txt`")
    if limit < bound:
        need.append(f"comment “No other terms < {nice_bound(bound)}” (OEIS states "
                    + (f"< {nice_bound(limit)})" if limit else "no search limit)"))
    pending = hrev > now["rev"]
    changed = sorted(set(pub)) != sorted(set(base_terms)) or limit > stated_limit(base)
    if problems: st = "⚠️"
    elif not need: st = "🟢"
    elif pending: st = "🔵"
    elif changed: st = "🟡"
    else: st = "🔴"
    return dict(a=a, key=key, tag=tag, b=b, name=now["name"], status=st, need=need, new=new,
                unverified=unverified, problems=problems, ours=ours, bound=bound, pub=pub,
                limit=limit, rev=now["rev"], revdate=now["revdate"], hrev=hrev, hauthor=hauthor,
                hstatus=hstatus, pending=pending, lines=lines, shown=shown, cut=cut,
                base_n=len(base_terms),
                now_b=now_b, offset=now["offset"],
                blomberg=os.path.exists(os.path.join(D_BASEB, f"b{a:06d}.txt")))


ORDER = {"⚠️": 0, "🔴": 1, "🟡": 2, "🔵": 3, "🟢": 4}
LABEL = {"⚠️": "problem", "🔴": "not started", "🟡": "partly done", "🔵": "in review", "🟢": "done"}


def write(rows):
    fetched = open(os.path.join(D_NOW, "FETCHED")).read().strip()
    today = datetime.date.today().strftime("%b %d %Y")
    count = {s: sum(1 for r in rows if r["status"] == s) for s in ORDER}
    L = ["# OEIS submissions — status and what is left to do", "",
         f"Generated by `oeis_status.py` on {datetime.datetime.now():%Y-%m-%d %H:%M} from OEIS as fetched {fetched};",
         "do not edit by hand. Re-run `./oeis_status.py --fetch && ./oeis_status.py` after OEIS changes.", "",
         "Every sequence below was searched completely below its stated bound (10^11), and every term",
         "beyond what OEIS had on Oct 4 2026 was confirmed by direct evaluation from the definition.",
         f"Author placeholder: `{NAME}` — replace with your OEIS name.", "",
         "| | status | meaning | sequences |", "|---|---|---|---|"]
    for s in ORDER:
        if s == "⚠️" and not count[s]: continue
        meaning = {"🔴": "OEIS still shows the Oct 4 state", "🟡": "some of it is in OEIS",
                   "🔵": "an unapproved edit is in OEIS review", "🟢": "nothing left to do",
                   "⚠️": "OEIS has a term below our bound that we did not find"}[s]
        L.append(f"| {s} | {LABEL[s]} | {meaning} | {count[s]} |")
    L += ["", "## Overview", "",
          "| | sequence | base | family | our terms < 10^11 | new | in OEIS now | OEIS states | still needed |",
          "|---|---|---|---|---|---|---|---|---|"]
    rows.sort(key=lambda r: (ORDER[r["status"]], r["b"] != 2, r["a"]))
    for r in rows:
        need = "; ".join(n.split(" — ")[0].split(" (")[0] for n in r["need"]) or "—"
        L.append(f"| {r['status']} | [{r['key']}](https://oeis.org/{r['key']}) | {r['b']} | {r['tag']} | {len(r['ours'])} | "
                 f"{len(r['new'])} | {len(r['pub'])} | {'< ' + nice_bound(r['limit']) if r['limit'] else '—'} | {need} |")
    L.append("")
    for r in rows:
        if r["status"] == "🟢": continue
        k = r["key"]
        L += ["---", "", f"## {r['status']} {k} — base {r['b']}, {DESCR[r['tag']]}", "", r["name"], "",
              f"**Status: {LABEL[r['status']]}.** OEIS revision #{r['rev']} ({r['revdate']}) shows {len(r['pub'])} terms"
              + (f" (including a b-file of {len(r['now_b'])})" if r["now_b"] else "")
              + (f" and states < {nice_bound(r['limit'])}." if r["limit"] else " and no search limit.")]
        if r["pending"]:
            L.append(f"An edit is in review: revision #{r['hrev']} by {r['hauthor']}, status *{r['hstatus'] or 'unknown'}*.")
        if r["problems"]:
            L.append(f"**Problem:** OEIS has {r['problems'][:5]} below {nice_bound(r['bound'])}, which our search did not find.")
        if r["unverified"]:
            L.append(f"**Unverified:** {r['unverified']} — run `./collect.py --verify` first.")
        L += ["", "Still needed:"] + [f"- [ ] {n}" for n in r["need"]] + [""]
        todo = [x for x in r["ours"] if x not in set(r["pub"])]
        if todo:
            first = r["ours"].index(todo[0]) + r["offset"]; last = len(r["ours"]) - 1 + r["offset"]
            L += ["| term | value |", "|---|---|"]
            L += [f"| a({r['ours'].index(x) + r['offset']}) | {x} |" for x in todo] + [""]
        edit = []
        if any(n.startswith(("add ", "DATA", "extend DATA")) for n in r["need"]):
            edit += r["lines"]
        if r["limit"] < r["bound"]:
            edit.append(f"%C {k} No other terms < {nice_bound(r['bound'])}. - {NAME}, {today}")
        if any(n.startswith(("b-file", "the existing")) for n in r["need"]):
            credit = "; terms 1..{} from Lars Blomberg".format(r["base_n"]) if r["blomberg"] else ""
            edit.append(f'%H {k} {NAME}, <a href="/{k}/b{k[1:]}.txt">Table of n, a(n) for n = {r["offset"]}..'
                        f'{r["offset"] + len(r["ours"]) - 1}</a> (all terms below {nice_bound(r["bound"])}{credit})')
        if todo:
            edit.append(f"%E {k} a({first}){'-a(%d)' % last if last > first else ''} from {NAME}, {today}")
        if edit:
            L += ["Proposed edit (only what is missing):", "```"] + edit + ["```", ""]
        if r["cut"] and any(n.startswith("b-file") for n in r["need"]):
            L += [f"Not all {len(r['ours'])} terms fit in DATA: upload `bfiles/b{k[1:]}.txt` together with the edit"
                  + (" (DATA shows the first terms only)." if any(n.startswith("extend") for n in r["need"])
                     else " (DATA can stay as it is)."), ""]
    done = [r for r in rows if r["status"] == "🟢"]
    if done:
        L += ["---", "", "## 🟢 Done", ""] + [f"- {r['key']} (base {r['b']}, {r['tag']}): {len(r['ours'])} terms, "
                                               f"OEIS states < {nice_bound(r['limit'])}" for r in done] + [""]
    open(os.path.join(HERE, "submissions.md"), "w").write("\n".join(L))
    print("submissions.md:", ", ".join(f"{s} {LABEL[s]} {count[s]}" for s in ORDER if count[s]))


def main():
    if "--fetch" in sys.argv:
        fetch()
        if "--no-write" in sys.argv: return
    vpath = os.path.join(HERE, "results", "verified.json")
    verified = json.load(open(vpath)) if os.path.exists(vpath) else {}
    write([analyse(a, verified) for a in SEQS])


if __name__ == "__main__":
    main()
