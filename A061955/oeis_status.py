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
import collections, datetime, html, json, os, re, sys, time, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
D_BASE = os.path.join(HERE, "data", "oeis")           # Oct 4 snapshot (before this project)
D_BASEB = os.path.join(HERE, "data", "oeis_bfiles")
D_NOW = os.path.join(HERE, "data", "oeis_now")         # current OEIS (from --fetch)
D_OURS = os.path.join(HERE, "bfiles")                  # our complete lists, from collect.py
NAME = "_Jeff Sponaugle_"              # as on the published edits
FAMS = [(29495, "Rk"), (29519, "Ld"), (61931, "Rd"), (61955, "Lk")]
DESCR = {"Lk": "left concatenation, digits reversed, zeros kept",
         "Ld": "left concatenation, digits reversed, least significant zeros dropped",
         "Rk": "right concatenation, digits reversed, zeros kept",
         "Rd": "right concatenation, digits reversed, least significant zeros dropped"}
SEQS = [first + i for first, _ in FAMS for i in range(24)]


def family(a):
    for first, tag in FAMS:
        if first <= a < first + 24: return tag, a - first + 2


def get(url, tries=6):
    req = urllib.request.Request(url, headers={"User-Agent": "A061955-project-status-check"})
    for i in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read().decode("utf-8", "replace")
        except OSError:                # timeout, reset, no route: e.g. the Mac slept in mid-read
            if i == tries - 1: raise
            time.sleep(15 * (i + 1))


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
    """(latest revision number, author of the newest edit, current status) from the history page.
    The author is whoever proposed the newest edit (its "editing -> proposed" revision), not a
    reviewer who changed its status later (on A029542, Dec 2026, the edit was Dev Ambaram-Barth's
    and the latest revision only marked it reviewed)."""
    if not os.path.exists(path): return 0, "", ""
    t = html.unescape(re.sub(r"<[^>]*>", " ", open(path).read()))
    t = re.sub(r"\s+", " ", t)
    revs = list(re.finditer(r"#(\d+) by (.+?) at \w{3} \w{3} +\d+ [\d:]+ \w+ \d{4}", t))
    if not revs: return 0, "", ""
    status, author = "", revs[0].group(2).strip()
    for i, m in enumerate(revs):          # newest first; the first STATUS change gives the state
        seg = t[m.end(): revs[i + 1].start() if i + 1 < len(revs) else len(t)]
        s = re.search(r"STATUS (\w+) (\w+)", seg)
        if s and not status: status = s.group(2)
        if s and s.group(1) == "editing" and s.group(2) == "proposed":
            author = m.group(2).strip(); break
    return int(revs[0].group(1)), author, status


FIELD_ORDER = "NSTUCDHFeptoYKOAE"                         # the order of the OEIS edit form
FORM_NAME = {"N": "NAME", "S": "DATA", "C": "COMMENTS", "H": "LINKS", "F": "FORMULA", "e": "EXAMPLE", "p": "MAPLE",
             "t": "MATHEMATICA", "o": "PROG", "Y": "CROSSREFS", "K": "KEYWORD", "E": "EXTENSIONS"}   # fields of the edit form
PLAIN = NAME.strip("_")                # how OEIS writes the name in a b-file's LINKS line
# DATA as OEIS shows it ("1, 2, 3": spaces and commas count).  The editors' standard is 260 characters
# (M. S. Branicky on A029501 and A029507, Nov 2026); a list of up to DATA_WHOLE stays whole rather than
# needing a b-file for a term or two (A029500 at 263 and A029501 at 269 were approved).
DATA_STD, DATA_WHOLE = 260, 270
shown_len = lambda terms: len(", ".join(map(str, terms)))
FIELD_NAME = {"C": "COMMENT", "e": "EXAMPLE", "H": "LINK", "F": "FORMULA", "o": "PROG", "t": "MATHEMATICA"}


BLOCKS = "eo"          # fields whose lines in edits/<A>.txt form one block (an example, a program)


def extras(key, text_now, today):
    """Hand-written lines from edits/<A>.txt not yet on OEIS: [(field, line, replaces)].
    The %e lines form one example and the %o lines one program; each block is kept until
    all of its text is on OEIS (however the editors wrap its lines)."""
    path = os.path.join(HERE, "edits", f"{key}.txt")
    if not os.path.exists(path): return []
    norm = lambda x: re.sub(r"\s+", " ", re.sub(r"(?:^|\s+)(?:-|#)\s+_[^_]+_,.*$", "", x)).strip()   # without signature
    out, blocks, block_rep = [], {}, {}
    for line in open(path):
        line = line.rstrip("\n")
        m = re.match(rf"%(\w) {key} (.*)$", line)
        if not m: continue
        f, body = m.group(1), m.group(2)
        rep = None
        if "##replaces:" in body:
            body, rep = [x.strip() for x in body.split("##replaces:", 1)]
        body = body.replace("{NAME}", NAME).replace("{DATE}", today)
        if f in BLOCKS:
            blocks.setdefault(f, []).append(body)
            if rep: block_rep[f] = rep
            continue
        published = [norm(x) for x in re.findall(rf"^%{f} {key} (.*)$", text_now, re.M)]
        if norm(body) not in published:
            out.append((f, f"%{f} {key} {body}", rep))
    for f, lines in blocks.items():
        pub_lines = re.findall(rf"^%{f} {key} (.*)$", text_now, re.M)
        published = re.sub(r"\s+", " ", re.sub(rf"\b{key}\b", " ", " ".join(norm(x) for x in pub_lines)))
        if f == "o" and lines[0] == "(Python)" and any(x.startswith("(Python)") for x in pub_lines):
            continue                                       # OEIS has a Python program already
        if block_rep.get(f) and block_rep[f] not in " ".join(pub_lines):
            block_rep.pop(f)                               # the line it replaced is gone
        mine = " ".join(x for x in (norm(b) for b in lines) if x)
        if mine not in published and re.sub(r"\s", "", mine) not in re.sub(r"\s", "", published):
            out += [(f, f"%{f} {key} {b}", block_rep.get(f) if j == 0 else None) for j, b in enumerate(lines)]
    return out


def ours_example(key, today):
    """Our %e block from edits/<A>.txt (signature filled in), one line per a(n) item."""
    path = os.path.join(HERE, "edits", f"{key}.txt")
    lines = [re.sub(r"\s*##replaces:.*$", "", l.split(" ", 2)[2].rstrip("\n")).replace("{NAME}", NAME).replace("{DATE}", today)
             for l in (open(path) if os.path.exists(path) else []) if l.startswith(f"%e {key} ")]
    return one_line(lines)


def one_line(lines):
    """An example's wrapped lines joined into one line per a(n) item, so that pasting them cannot lose a space."""
    out = []
    for l in lines:
        if not out or re.match(r"a\(\d+\) = ", l): out.append(l)
        else: out[-1] += " " + l
    return out


def nice_bound(x):
    for k in range(1, 20):
        if x == 10 ** k: return f"10^{k}"
    for m in range(2, 10):
        for k in range(1, 19):
            if x == m * 10 ** k: return f"{m}*10^{k}"
    return str(x)


def wrap_all(key, terms):
    """%S and %T lines of <= 69 characters, then every remaining term in one %U line."""
    out, cur, i = [], "", 0
    for tag in "ST":
        while i < len(terms) and len(cur + str(terms[i]) + ",") <= 69:
            cur += f"{terms[i]},"; i += 1
        out.append(f"%{tag} {key} {cur}"); cur = ""
    out.append(f"%U {key} " + ",".join(map(str, terms[i:])))
    return [l for l in out if not l.endswith(f"{key} ")]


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
    prefix = now["data"] == ours[:len(now["data"])]                     # DATA must be a prefix of the full list
    if shown_len(ours) <= DATA_WHOLE:
        shown = len(ours)                                                # all of it in DATA, no b-file
    else:                                                                # the first terms, the b-file has all
        shown = 0
        while shown_len(ours[:shown + 1]) <= DATA_STD: shown += 1
        if prefix and shown < len(now["data"]) and shown_len(now["data"]) <= DATA_WHOLE:
            shown = len(now["data"])                                     # a little over, as approved: leave it
    lines, cut = wrap_all(key, ours[:shown]), shown < len(ours)
    limit = stated_limit(now)
    need = []                                                            # what is still missing
    if cut:                                            # DATA shows the first terms, the b-file has all
        missing = [x for x in ours if x not in set(now_b or [])]
        if missing:
            need.append(f"b-file `bfiles/b{a:06d}.txt` (n = {now['offset']}..{now['offset'] + len(ours) - 1}) — "
                        + ("OEIS has none" if now_b is None else f"the OEIS b-file lacks {len(missing)} of our terms"))
        if not prefix:
            need.append(f"DATA disagrees with the full list: should be the first {shown} terms")
        elif len(now["data"]) < shown:                  # room left: fill DATA with new terms
            need.append(f"extend DATA from {len(now['data'])} to the first {shown} terms")
        elif len(now["data"]) > shown:
            need.append(f"trim DATA to the first {shown} terms — it has {shown_len(now['data'])} characters as OEIS shows it; "
                        f"the editors' standard is {DATA_STD} (M. S. Branicky on A029507), and the b-file has the rest")
    else:                                              # every term fits in DATA
        later = [(i + now["offset"], x) for i, x in enumerate(ours) if x not in set(now["data"])]
        if later:
            need.append(f"add {len(later)} term{'s' * (len(later) > 1)} to DATA: "
                        + ", ".join(f"a({i}) = {x}" for i, x in later[:6]) + (", ..." if len(later) > 6 else ""))
        if now_b is not None and now_b != ours:
            need.append(f"the existing OEIS b-file is incomplete: replace it with `bfiles/b{a:06d}.txt`")
    extra = extras(key, now["text"], datetime.date.today().strftime("%b %d %Y"))
    states_bound = any(f"No other terms < {nice_bound(bound)}" in line for f, line, rep in extra)
    own = re.search(rf"^%C {key} No other terms < {re.escape(nice_bound(limit))}\. - {re.escape(NAME)}", now["text"], re.M) if limit else None
    if limit < bound and not states_bound and own:
        need.append(f"comment “No other terms < {nice_bound(bound)}” — raise the bound in your comment "
                    f"“No other terms < {nice_bound(limit)}”"
                    + (" (fine to wait for the final bound, 10^12)" if bound < 10 ** 12 else ""))
    elif limit < bound and not states_bound:
        need.append(f"comment “No other terms < {nice_bound(bound)}” (OEIS states "
                    + (f"< {nice_bound(limit)})" if limit else "no search limit)"))
    fix_example = None                                 # why our published example needs a fix, if it does
    pub_e = re.findall(rf"^%e {key} (.*)$", now["text"], re.M)
    for x in pub_e:
        m = re.search(rf"(\S+\s+\S+\s+){key}(\s+\S+\s+\S+)", x)
        if m:
            fix_example = f"it removes the stray “{key}”"
            need.append(f"fix EXAMPLE — remove the stray “{key}” in the published text “…{m.group(0)}…” "
                        "(left over from a %e prefix)")
    mine = " ".join(ours_example(key, ""))
    mine = re.sub(r"\s+", " ", re.sub(r"\s+-\s+_[^_]+_,.*$", "", mine)).strip()
    pub_txt = re.sub(r"\s+", " ", " ".join(pub_e))
    if mine and mine not in pub_txt and re.sub(r"\s", "", mine) in re.sub(r"\s", "", pub_txt):
        w, toks = mine.split(), set(pub_txt.split())
        lost = [f"{w[i]}{w[i + 1]}" for i in range(len(w) - 1) if f"{w[i]}{w[i + 1]}" in toks]
        if lost:
            fix_example = f"it puts back the space in “{lost[0]}”"
            need.append(f"fix EXAMPLE — the published copy of our example has “{lost[0]}” "
                        "(a space lost when its lines were joined)")
    for bf in BLOCKS:
        block = [(line.split(" ", 2)[2], rep) for f, line, rep in extra if f == bf]
        if block:
            what = f"the {block[0][0]} program" if bf == "o" else f"“{block[0][0][:60]}…”"
            head = "Python PROG" if bf == "o" and block[0][0] == "(Python)" else f"new {FIELD_NAME[bf]}"
            act = f"replace “{block[0][1]}” with {what}" if block[0][1] else f"add {what}"
            need.append(f"{head} — {act} (from `edits/{key}.txt`; paste the {FIELD_NAME[bf]} box below)")
    for f, line, rep in extra:
        body = line.split(" ", 2)[2]
        if f in BLOCKS: continue
        if rep:
            need.append(f"replace the {FIELD_NAME.get(f, f)} beginning “{rep}…” with “{body[:70]}…” (from `edits/{key}.txt`)")
        else:
            need.append(f"add {FIELD_NAME.get(f, f)}: “{body[:70]}…” (from `edits/{key}.txt`)")
    m = re.search(rf"^%K {key} (.*)$", now["text"], re.M)
    kw = m.group(1).strip().split(",") if m else []
    if "more" in kw and shown_len(ours) > DATA_STD:     # "Once Data goes over 260 characters ... keyword:more should be removed"
        need.append("KEYWORD: remove “more” — DATA is full (over 260 characters as OEIS shows it; "
                    "M. S. Branicky on A029501)")
    m = re.fullmatch(r"Numbers n such that n divides (the \((?:left|right)\) concatenation of all numbers) <= n "
                     r"(written in base .*)", now["name"])
    new_name = f"Numbers k such that k divides {m.group(1)} <= k {m.group(2)}" if m else None
    if new_name:
        need.append("NAME: n → k — “Numbers k such that k divides …”, as on the edits already published")
    pending = hrev > now["rev"]
    changed = sorted(set(pub)) != sorted(set(base_terms)) or limit > stated_limit(base)
    if problems: st = "⚠️"
    elif not need: st = "🟢"
    elif pending: st = "🔵"
    elif changed: st = "🟡"
    else: st = "🔴"
    return dict(a=a, key=key, tag=tag, b=b, name=now["name"], status=st, need=need, new=new, extra=extra, own_limit=bool(own), fix_example=fix_example, pub_e=pub_e,
                unverified=unverified, problems=problems, ours=ours, bound=bound, pub=pub,
                limit=limit, rev=now["rev"], revdate=now["revdate"], hrev=hrev, hauthor=hauthor,
                hstatus=hstatus, pending=pending, lines=lines, shown=shown, cut=cut,
                text=now["text"], kw=kw, new_name=new_name,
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
         *(["All 96 sequences were searched completely below 10^12 (the search is finished), and the",
            "proposed edits use that bound."] if all(r["bound"] == 10 ** 12 for r in rows) else
           ["Every sequence below was searched completely below its bound (column “searched to”): 10^12 for",
            "the four base-2 sequences; 10^11 or more for the others while their run to 10^12 is under way.",
            "Searched so far: " + ", ".join(f"{nice_bound(b)} ({c} sequence{'s' if c > 1 else ''})" for b, c in
                                            sorted(collections.Counter(r["bound"] for r in rows).items(), reverse=True))
            + ". The proposed edits use these bounds; they rise as the run to 10^12 continues."]),
         *(["Every new term was confirmed by direct evaluation from the definition (brute2)."]
           if not any(r["unverified"] for r in rows) else
           ["Terms listed as **Unverified** were found by the search and still need confirming by direct",
            "evaluation from the definition (brute2); every other new term has been confirmed that way."]),
         "Each sequence's edit is given field by field: copy each box into that field of the OEIS edit form.",
         f"Comments, programs and extensions are signed as {NAME}, as on the edits already published;",
         "examples are not (“Examples are usually not signed”, an editor on A029497). DATA holds the first",
         f"terms within {DATA_STD} characters as OEIS shows them (spaces and commas count), the editors' standard;",
         f"a list of up to {DATA_WHOLE} stays whole instead of needing a b-file. Keyword “more” goes once DATA is full.", "",
         "| | status | meaning | sequences |", "|---|---|---|---|"]
    for s in ORDER:
        if s == "⚠️" and not count[s]: continue
        meaning = {"🔴": "OEIS still shows the Oct 4 state", "🟡": "some of it is in OEIS",
                   "🔵": "an unapproved edit is in OEIS review", "🟢": "nothing left to do",
                   "⚠️": "OEIS has a term below our bound that we did not find"}[s]
        L.append(f"| {s} | {LABEL[s]} | {meaning} | {count[s]} |")
    L += ["", "## Overview", "",
          "| | sequence | base | family | searched to | our terms | new | in OEIS now | OEIS states | still needed |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    rows.sort(key=lambda r: (ORDER[r["status"]], r["b"] != 2, r["a"]))
    for r in rows:
        need = "; ".join(n.split(" — ")[0].split(" (")[0] for n in r["need"]) or "—"
        L.append(f"| {r['status']} | [{r['key']}](https://oeis.org/{r['key']}) | {r['b']} | {r['tag']} | "
                 f"{nice_bound(r['bound'])} | {len(r['ours'])} | "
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
            L.append(f"An edit by {r['hauthor']} is in review (status *{r['hstatus'] or 'unknown'}*, latest revision #{r['hrev']}). "
                     "The boxes below build on the published version; OEIS takes one edit at a time, so once "
                     "this one is approved, re-run `./oeis_status.py --fetch && ./oeis_status.py` and the boxes "
                     "will build on it (DATA, and the a(K) of EXTENSIONS, start after its terms).")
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
        boxes = []          # (field, label, lines): exactly what goes into each field of the edit form
        notes = []          # steps without a box
        if r["new_name"]:
            boxes.append(("N", "NAME — replace the whole field (n → k)", [r["new_name"]]))
        if any(n.startswith(("DATA", "extend DATA", "trim DATA")) or re.match(r"add \d+ (new )?terms? to DATA", n) for n in r["need"]):
            terms = "".join(l.split(" ", 2)[2] for l in r["lines"]).rstrip(",").split(",")
            more = f" (the first {len(terms)} of {len(r['ours'])} terms; the b-file has all of them)" \
                if len(terms) < len(r["ours"]) else ""
            boxes.append(("S", f"DATA — replace the whole field{more}", [", ".join(terms)]))
        if any(n.startswith("KEYWORD: remove") for n in r["need"]):
            boxes.append(("K", "KEYWORD — replace the whole field (without “more”)", [",".join(x for x in r["kw"] if x != "more")]))
        if r["limit"] < r["bound"] and not any(f"No other terms < {nice_bound(r['bound'])}" in line for f, line, rep in r["extra"]):
            how = (f"replace your published “No other terms < {nice_bound(r['limit'])}.” with this"
                   if r["own_limit"] else "add as a new line")
            boxes.append(("C", f"COMMENTS — {how}", [f"No other terms < {nice_bound(r['bound'])}. - {NAME}, {today}"]))
        for f, line, rep in r["extra"]:
            if f in BLOCKS: continue
            how = f"replace the published line beginning “{rep}…” with this" if rep else "add as a new line"
            boxes.append((f, f"{FORM_NAME.get(f, f)} — {how}", [line.split(" ", 2)[2]]))
        if any(n.startswith(("b-file", "the existing")) for n in r["need"]):
            rng = f'{r["offset"]}..{r["offset"] + len(r["ours"]) - 1}'
            link = f'{PLAIN}, <a href="/{k}/b{k[1:]}.txt">Table of n, a(n) for n = {rng}</a>'
            if r["now_b"] is None:                     # the upload writes the LINKS line itself
                notes.append(f"**b-file:** upload `bfiles/b{k[1:]}.txt` (n = {rng}); the upload adds its LINKS line, "
                             f"“{PLAIN}, Table of n, a(n) for n = {rng}”, by itself.")
            else:
                old = next((h for h in re.findall(rf"^%H {k} (.*)$", r["text"], re.M) if "Table of n, a(n)" in h), "")
                old = html.unescape(re.sub(r"<[^>]*>", "", old))
                credit = f' (terms 1..{r["base_n"]} from Lars Blomberg)' if r["blomberg"] else ""
                boxes.append(("H", f"LINKS — upload `bfiles/b{k[1:]}.txt` to replace the b-file, and have this line "
                                   f"in place of “{old}”", [link + credit]))
        for bf in BLOCKS:
            block = [(line.split(" ", 2)[2], rep) for f, line, rep in r["extra"] if f == bf]
            if block:
                rep = block[0][1]
                how = (f"replace “{rep}” with this" if rep else
                       "add below the existing programs" if bf == "o" else "add as new lines")
                lines = [b for b, rep in block]
                boxes.append((bf, f"{FORM_NAME[bf]} — {how}", one_line(lines) if bf == "e" else lines))
        if r["fix_example"] and not any(f == "e" for f, line, rep in r["extra"]):
            ours_e = ours_example(k, today)                       # our example, as it should read
            others = [x for x in r["pub_e"] if not x.startswith(ours_e[0][:20])] if ours_e else []
            where = (f"in the published EXAMPLE, replace the line beginning “{ours_e[0][:24]}…” with this" if others
                     else "replace the published example with this") if ours_e else ""
            if ours_e:
                boxes.append(("e", f"EXAMPLE — {where} ({r['fix_example']})", ours_e))
        onward = re.search(rf"^%E {k} a\((\d+)\) onward from {re.escape(NAME)}", r["text"], re.M)
        if todo and not (onward and int(onward.group(1)) <= first):   # "a(K) onward" already covers them
            ext = f"a({first}) onward" if r["cut"] else f"a({first})" + (f"-a({last})" if last > first else "")
            boxes.append(("E", "EXTENSIONS — add as a new line", [f"{ext} from {NAME}, {today}"]))
        boxes.sort(key=lambda x: FIELD_ORDER.index(x[0]))          # the order of the edit form
        if boxes or notes:
            L += ["The edit, field by field (each box is exactly what goes into that field of the OEIS edit form):", ""]
            L += [x for n in notes for x in (n, "")]
            for f, label, lines in boxes:
                L += [f"**{label}:**", "```"] + lines + ["```", ""]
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
