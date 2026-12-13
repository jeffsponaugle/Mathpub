#!/usr/bin/env python3
"""check_oeis.py -- an independent check of where each of the 96 sequences stands in OEIS, and of the
copy-and-paste boxes in submissions.md.  Run it after ./oeis_status.py --fetch && ./oeis_status.py.

1. Each published entry (data/oeis_now/, from --fetch) against our final lists (bfiles/: every term
   below 10^12) and the proposed edits (edits/), without oeis_status.py's own logic: DATA is a prefix
   of our list; the full list is in OEIS (in DATA when it fits in 270 characters as OEIS shows it,
   else in a b-file equal to ours, index by index); no published term below 10^12 that we did not
   find; a comment states the 10^12 bound and none of ours states an older one; the EXAMPLE is a real
   one and contains ours; a (Python) program is there and matches ours; no "more" once DATA is full;
   "Numbers k" in the name; the new terms are credited (an EXTENSIONS line of ours when DATA gained
   terms, else a b-file of ours); no edit pending in the revision history.
2. The boxes of submissions.md: DATA is a prefix of our list within 260 characters (or the whole list
   within 270, or the published DATA kept as is); EXAMPLE boxes are unsigned; KEYWORD boxes have no
   "more"; NAME boxes say "Numbers k"; COMMENTS boxes state 10^12.
"""
import html, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
NAME = "_Jeff Sponaugle_"
BOUND = 10 ** 12
FAMS = [(29495, "Rk"), (29519, "Ld"), (61931, "Rd"), (61955, "Lk")]
shown = lambda t: len(", ".join(map(str, t)))           # characters as OEIS shows the list
norm = lambda s: re.sub(r"\s+", " ", s).strip()
undate = lambda s: re.sub(r"_Jeff Sponaugle_, \w{3} \d{2} \d{4}", "SIG", s)
path = lambda *p: os.path.join(HERE, *p)


def bterms(p):
    out = []
    for l in open(p):
        l = l.strip()
        if l and not l.startswith("#"):
            n, v = l.split()[:2]
            out.append((int(n), int(v)))
    return out


def field(text, tag, key):
    return [m.group(1) for m in re.finditer(rf"^%{tag} {key} ?(.*)$", text, re.M)]


def data_of(text, key):
    s = "".join(field(text, "S", key) + field(text, "T", key) + field(text, "U", key))
    return [int(x) for x in s.split(",") if x.strip()]


def python_block(olines):
    """the lines of the first (Python) program in a list of %o lines"""
    out, on = [], False
    for l in olines:
        if re.match(r"\((Python|PARI|Magma|Sage|Haskell|Julia|Scheme|GAP|Maxima|Ruby|Perl|C|C\+\+|Java)\)", l):
            if on: break
            on = l.startswith("(Python)")
        if on: out.append(l)
    return out


def check_entry(a):
    key = f"A{a:06d}"
    text = open(path("data", "oeis_now", f"{key}.txt")).read()
    ours_b = bterms(path("bfiles", f"b{a:06d}.txt"))
    ours = [v for _, v in ours_b]
    data = data_of(text, key)
    bp = path("data", "oeis_now", f"b{a:06d}.txt")
    pub_b = bterms(bp) if os.path.exists(bp) else None
    need, info = [], []
    # the terms
    if data != ours[:len(data)]:
        need.append("DATA is not a prefix of our list")
    if shown(ours) > 270:
        if pub_b is None:
            need.append(f"no b-file (our {len(ours)} terms do not fit in DATA)")
        elif pub_b != ours_b:
            miss = [x for x in ours if x not in {v for _, v in pub_b}]
            need.append(f"b-file has {len(pub_b)} entries, ours {len(ours)}" + (f"; lacks {miss[:4]}" if miss else "; entries differ"))
        if shown(data) > 260:
            info.append(f"DATA {shown(data)} characters (> 260)")
    else:
        if data != ours and pub_b != ours_b:
            need.append(f"DATA has {len(data)} of our {len(ours)} terms")
        if pub_b is not None and pub_b != ours_b:
            need.append(f"b-file ({len(pub_b)} entries) differs from our list")
    extra = sorted(x for x in set(data) | {v for _, v in (pub_b or [])} if x < BOUND and x not in set(ours))
    if extra:
        need.append(f"OEIS has terms below 10^12 we did not find: {extra[:4]}")
    # the comment stating the bound
    C = field(text, "C", key)
    if not any("10^12" in c for c in C):
        need.append("no comment states the 10^12 bound")
    old = [c for c in C if NAME in c and re.search(r"< (?:[1-9]\*)?10\^11\b", c)]
    if old:
        need.append(f"our old bound comment is still there: “{old[0][:50]}…”")
    # example and program, against edits/
    ep = path("edits", f"{key}.txt")
    etext = open(ep).read() if os.path.exists(ep) else ""
    E = norm(" ".join(field(text, "e", key)))
    ours_e = norm(" ".join(re.sub(r" ##replaces:.*$", "", l) for l in field(etext, "e", key)))
    if not E or re.fullmatch(r"See A\d{6} for (an )?examples?\.", E):
        need.append("EXAMPLE is missing or only a pointer")
    elif ours_e and ours_e not in E:
        need.append("EXAMPLE does not contain ours")
    if "Sponaugle" in E:
        info.append("EXAMPLE signed")
    O = field(text, "o", key)
    ours_py = python_block(field(etext, "o", key))
    if not python_block(O):
        need.append("no (Python) program")
    elif ours_py:                      # ours, line by line, somewhere among the published %o lines
        want = [undate(norm(l.replace("{NAME}", NAME).replace("{DATE}", "Jan 01 2000"))) for l in ours_py]
        allo = [undate(norm(l)) for l in O]
        if not any(allo[i:i + len(want)] == want for i in range(len(allo))):
            need.append("our Python program is not there as proposed")
    # keyword, name, credit for the new terms
    K = (field(text, "K", key) or [""])[0].split(",")
    if "more" in K and shown(ours) > 260:
        need.append("keyword “more” still there")
    if (field(text, "N", key) or [""])[0].startswith("Numbers n such that"):
        need.append("NAME still says “Numbers n”")
    old_terms = set(data_of(open(path("data", "oeis", f"{key}.txt")).read(), key))
    ob = path("data", "oeis_bfiles", f"b{a:06d}.txt")
    if os.path.exists(ob): old_terms |= {v for _, v in bterms(ob)}
    new = [x for x in ours if x not in old_terms]
    others = set()                     # indices that another contributor's EXTENSIONS line credits
    for e in field(text, "E", key):
        if NAME in e: continue
        for i, j, onward in re.findall(r"a\((\d+)\)(?:-a\((\d+)\)|( onward))?", e):
            others |= set(range(int(i), (len(data) if onward else int(j or i)) + 1))
    new_in_data = [x for i, x in enumerate(data, 1) if x not in old_terms and i not in others]
    ours_E = any(NAME in e for e in field(text, "E", key))
    ours_H = any(h.startswith("Jeff Sponaugle,") and "Table of n" in h for h in field(text, "H", key))
    if new_in_data and not ours_E:
        need.append(f"no EXTENSIONS line of ours ({len(new_in_data)} new terms in DATA)")
    elif new and not ours_E and not ours_H:
        need.append(f"the {len(new)} new terms are not credited (no EXTENSIONS line, no b-file of ours)")
    elif new and not ours_E:
        info.append("new terms only in the b-file, credited by its LINKS line")
    # an edit waiting in review
    I = re.search(rf"^%I {key} #(\d+) (.*)$", text, re.M)
    rev = int(I.group(1)) if I else 0
    hp = path("data", "oeis_now", f"{key}.history.html")
    h = html.unescape(re.sub(r"<[^>]*>", " ", open(hp).read())) if os.path.exists(hp) else ""
    hrevs = [int(x) for x in re.findall(r"#(\d+) by ", h)]
    if hrevs and max(hrevs) > rev:
        need.append(f"revision #{max(hrevs)} pending (published #{rev})")
    return key, len(ours), len(new), (I.group(2)[:11] if I else ""), need, info


def check_boxes():
    text = open(path("submissions.md")).read()
    secs = re.split(r"^## \S+ (A\d{6}) — .*$", text, flags=re.M)
    bad, n = [], {"DATA": 0, "EXAMPLE": 0, "KEYWORD": 0, "NAME": 0, "COMMENTS": 0}
    for key, body in zip(secs[1::2], secs[2::2]):
        ours = [v for _, v in bterms(path("bfiles", f"b{key[1:]}.txt"))]
        pub = data_of(open(path("data", "oeis_now", f"{key}.txt")).read(), key)
        for title, box in re.findall(r"^\*\*([A-Z]+)[^\n]*\*\*\n```\n(.*?)\n```", body, re.M | re.S):
            if title in n: n[title] += 1
            if title == "DATA":
                t = [int(x) for x in box.split(", ")]
                if t != ours[:len(t)]: bad.append(f"{key} DATA box is not a prefix of our list")
                if not (shown(t) <= 260 or (t == ours and shown(t) <= 270) or t == pub):
                    bad.append(f"{key} DATA box has {shown(t)} characters")
            elif title == "EXAMPLE" and "Sponaugle" in box: bad.append(f"{key} EXAMPLE box is signed")
            elif title == "KEYWORD" and "more" in box.split(","): bad.append(f"{key} KEYWORD box has “more”")
            elif title == "NAME" and not box.startswith("Numbers k such that k divides"): bad.append(f"{key} NAME box")
            elif title == "COMMENTS" and "10^12" not in box: bad.append(f"{key} COMMENTS box lacks the bound")
    return n, bad


def main():
    fetched = open(path("data", "oeis_now", "FETCHED")).read().strip()
    rows = [check_entry(first + b - 2) for first, _ in FAMS for b in range(2, 26)]
    print(f"OEIS as fetched {fetched}, against our lists (every term below 10^12)\n")
    for key, n, new, revdate, need, info in rows:
        print(f"{'OK  ' if not need else 'NEED'} {key} {n:3} terms ({new:3} new), rev {revdate:<11} "
              + "; ".join(need) + (("  [" + "; ".join(info) + "]") if info else ""))
    done = sum(1 for r in rows if not r[4])
    print(f"\n{done} of {len(rows)} entries complete; {len(rows) - done} need something")
    n, bad = check_boxes()
    print("submissions.md boxes:", ", ".join(f"{k} {v}" for k, v in n.items()), "—",
          "all check" if not bad else f"{len(bad)} problems:\n" + "\n".join(bad))


if __name__ == "__main__":
    main()
