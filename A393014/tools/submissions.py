#!/usr/bin/env python3
"""Write submissions.md: concrete OEIS edit proposals for every sequence the searches touched.

  submissions.py [--who "Jeff Sponaugle"] [--date "Oct 01 2026"] [--refresh]

Uses results/ (terms, certified bounds from the search log, b-files written by tools/bfile.py),
the OEIS entries and their revision histories (cached in tools/cache/full/, --refresh to re-fetch),
and tools/certify.py for primality certificates of new prime terms.  Edits already made on the OEIS
(published, or pending review) are listed in their own section and not proposed again.  Re-run
after more searching or after OEIS edits; the file is regenerated.
"""
import argparse
import datetime
import html
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import certify  # noqa: E402
import oeis  # noqa: E402
from campaign import roles  # noqa: E402
from campaign import complete_lengths, log_entries  # noqa: E402
from report import bound_for, prime_bound_for  # noqa: E402
from verify import to_str  # noqa: E402

RES = os.path.join(ROOT, "results")
FULL = os.path.join(HERE, "cache", "full")
DATA_LIMIT = 260  # practical length of the OEIS DATA field (%S/%T/%U)


def entry_text(anum, refresh):
    os.makedirs(FULL, exist_ok=True)
    path = os.path.join(FULL, anum + ".txt")
    if refresh or not os.path.exists(path):
        open(path, "w").write(oeis._get(f"https://oeis.org/search?q=id:{anum}&fmt=text"))
        time.sleep(0.4)
    return open(path).read()


def parse(anum, txt):
    lines = [l for l in txt.splitlines() if re.match(r"%\w " + anum + r"\b", l)]
    get = lambda tag: [l[11:] for l in lines if l.startswith("%" + tag)]
    data = "".join(get("S") + get("T") + get("U"))
    rev = re.search(r"#(\d+) (\w{3} \d{2} \d{4})", (get("I") or [""])[0])
    return {
        "name": (get("N") or [""])[0],
        "data": data,
        "terms": [int(x) for x in data.split(",") if x.strip()],
        "keywords": (get("K") or [""])[0],
        "offset": int((get("O") or ["1"])[0].split(",")[0]),
        "bfile": next((h for h in get("H") if "Table of n" in h), None),
        "bound_comments": [c for c in get("C") if re.search(r">|exist", c)],
        "comments": get("C"),
        "ext": get("E"),
        "rev": int(rev.group(1)) if rev else 0,  # published revision
        "revdate": rev.group(2) if rev else "",
    }


def history_html(anum, refresh):
    path = os.path.join(FULL, anum + ".history.html")
    if refresh or not os.path.exists(path):
        open(path, "w").write(oeis._get(f"https://oeis.org/history?seq={anum}"))
        time.sleep(0.4)
    return open(path).read()


def _text(h):
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", h))).strip()


def revisions(page):
    """Revisions on an OEIS history page, newest first: rev, who, date, the changed lines of each
    section (DATA, COMMENTS, ..., STATUS) as (old, new) text pairs, and discussion notes.  The page
    shows word-level diffs (<del>/<ins>), so both versions of a line are rebuilt from its markup."""
    out = []
    for b in page.split('<div class="revbar">')[1:]:
        m = re.search(r'v=(\d+)">#\d+</a>\s*by\s*<a[^>]*>([^<]+)</a>\s*at\s*\w{3} (\w{3} \d{2}) [\d:]+ \w+ (\d{4})', b)
        if not m:
            continue
        secs = {}
        for name, body in re.findall(r"<div class=sectname>(\w+)</div>(.*?)(?=<div class=sectname>|<div class=discussbar>|$)", b, re.S):
            lines = [(_text(re.sub(r"<ins>.*?</ins>", "", p, flags=re.S)), _text(re.sub(r"<del>.*?</del>", "", p, flags=re.S)))
                     for p in re.findall(r'<p class="diffs">(.*?)</p>', body, re.S)]
            secs[name] = [(o, n) for o, n in lines if o != n]
        notes = [(u.strip(), _text(t).lstrip(": ")) for u, t in re.findall(r"<span class=user>([^<]+)</span>(.*?)</pre>", b, re.S)]
        out.append(dict(rev=int(m.group(1)), who=m.group(2).strip(), date=f"{m.group(3)} {m.group(4)}", secs=secs, notes=notes))
    return out


def oeis_state(info, page, who):
    """The entry's edits beyond the published text (pending review), and the edits by `who`."""
    revs = revisions(page)
    # the newest approval in the history: the entry text can lag behind it for hours
    appr = max([r["rev"] for r in revs if any(n == "approved" for o, n in r["secs"].get("STATUS", []))] + [info["rev"]])
    pending = [r for r in revs if r["rev"] > appr]
    new = lambda rs, sec: [n for r in rs for o, n in r["secs"].get(sec, []) if n]
    nums = lambda t: set(re.findall(r"\d+", t))
    status = next((n for r in revs for o, n in reversed(r["secs"].get("STATUS", [])) if n), "approved")
    mine = [r for r in revs if r["who"] == who and set(r["secs"]) - {"STATUS"}]
    return {
        "pending": bool(pending),
        "status": status if pending else "approved",
        "pending_terms": [int(x) for r in pending for o, n in r["secs"].get("DATA", []) for x in nums(n) - nums(o)],
        "pending_comments": new(pending, "COMMENTS"),
        "pending_links": new(pending, "LINKS"),
        "pending_by_sec": {sec: new(pending, sec) for sec in {x for r in pending for x in r["secs"]}},
        "pending_others": [r for r in pending if r["who"] != who and set(r["secs"]) - {"STATUS"}],
        "pending_notes": [(u, t, r["date"]) for r in pending for u, t in r["notes"]],
        "mine": [dict(r, published=r["rev"] <= appr) for r in mine],
        "published_links": [n for r in revs if info["rev"] < r["rev"] <= appr for o, n in r["secs"].get("LINKS", []) if n],
        "notes": [(u, t, r["date"]) for r in revs if r["rev"] > min([x["rev"] for x in mine] or [10**9]) for u, t in r["notes"] if u != who],
    }


def edit_summary(r):
    """Short description of one revision's content: new terms, comments, b-file."""
    s = r["secs"]
    parts = [n.split(" from ")[0] for o, n in s.get("EXTENSIONS", []) if n]
    if not parts:
        k = sum(len(set(re.findall(r"\d+", n)) - set(re.findall(r"\d+", o))) for o, n in s.get("DATA", []))
        parts += [f"{k} new term(s) in the data"] if k else []
    parts += ["comment `" + n.split(" - ")[0] + "`" for o, n in s.get("COMMENTS", []) if n]
    for o, n in s.get("LINKS", []):
        m = re.search(r"Table of n, a\(n\) for n = (\d+\.\.\d+)", n)
        parts.append(f"b-file {m.group(1)}" if m else "link")
    return "; ".join(parts) or ", ".join(sorted(set(s) - {"STATUS"})).lower()


def obsolete(comment, nxt):
    """A bound comment about an index that is now known (e.g. 'a(18) > ...' when a(18) is found)."""
    m = re.match(r"a\((\d+)\)", comment)
    return m and int(m.group(1)) < nxt and f"now obsolete: a({m.group(1)}) is known"


# "Primes that are palindromic in base b", for the intersection lines of the A046472..A046484 family
# (names checked on the OEIS, Oct 2026).
PRIME_PAL = {2: "A016041", 3: "A029971", 4: "A029972", 6: "A029974", 7: "A029975", 8: "A029976", 9: "A029977",
             11: "A029978", 12: "A029979", 13: "A029980", 14: "A029981", 15: "A029982", 16: "A029732"}


DONE, PEND, TODO, OPT = "\U0001F7E2", "\U0001F7E1", "\U0001F534", "\u26AA"  # green, yellow, red, white circles
# The document colours by need: red = needed (a result of ours not yet in the OEIS), yellow = outstanding
# but not needed now (optional, or submitted and awaiting review; the latter always say "submitted").
# OPT stays a separate status while the document is built and is drawn yellow when it is written.
OPT_SHOWN = PEND


def family_edits(fam, states):
    """Lines that most members of the family 'primes palindromic in bases 10 and b' (A046472..A046484)
    share and some lack: anum -> (b, [(label, line, status)]), status OPT (optional: consistency, not a
    result) or PEND (the line is in an edit pending review); lines already published are left out.  Checked: the %Y line listing the
    family, the %Y intersection of A002385 with the primes palindromic in base b, the keyword 'more',
    the full name in De Geest's %H credit (and, for b = 2, a %Y link to A393014)."""
    members = sorted((b[0] if b[1] == 10 else b[1], e["anum"]) for (b, pr), e in fam.items() if pr and 10 in b)
    out = {}
    for b, anum in members:
        lines = [l for l in entry_text(anum, False).splitlines() if re.match(r"%\w " + anum + r"\b", l)]
        Y = " ".join(l[11:] for l in lines if l.startswith("%Y"))
        K = next((l[11:] for l in lines if l.startswith("%K")), "")
        pend = (states.get(anum) or {}).get("pending_by_sec", {})
        pY, pK, pH = (" ".join(pend.get(x, [])) for x in ("CROSSREFS", "KEYWORD", "LINKS"))
        cand = []
        if "palindromic in bases 10 and b" not in Y:
            cand.append(("family list", f"%Y {anum} Primes that are palindromic in bases 10 and b: "
                         + ", ".join(f"{a} (b={c})" for c, a in members if a != anum) + ".",
                         "palindromic in bases 10 and b" in pY))
        if "Intersection" not in Y and b in PRIME_PAL:
            cand.append(("intersection", f"%Y {anum} Intersection of A002385 and {PRIME_PAL[b]}.", "Intersection" in pY))
        if b == 2 and "A393014" not in Y:
            cand.append(("Cf. A393014", f"%Y {anum} Cf. A393014 (primes palindromic in bases 2 and 9).", "A393014" in pY))
        kw = [k for k in K.split(",") if k and k != "changed"]  # 'changed' is set by the OEIS itself
        if "more" not in kw:
            cand.append(("keyword more", f"%K {anum} {','.join(kw + ['more'])}", bool(re.search(r"\bmore\b", pK))))
        old = f"%H {anum} P. De Geest,"
        cand += [("De Geest credit", f"%H {anum} Patrick De Geest," + l[len(old):], "Patrick De Geest" in pH)
                 for l in lines if l.startswith(old)]
        if cand:
            out[anum] = (b, [(lab, line, PEND if p else OPT) for lab, line, p in cand])
    return out


def parity_bound(P, Q, L, primes):
    """The bound a search of every base-P length <= L actually proves.  An even-length palindrome in
    base b is a multiple of b+1: no prime is, and no double palindrome is when the other base divides
    b+1 (it would end in 0 there).  Lengths ruled out that way are skipped, in both bases, from P^L on.
    Returns (N, base, exponent, reasons) with N = base^exponent the smallest number a term can reach."""
    def ndig(n, b):
        d = 0
        while n:
            n //= b
            d += 1
        return d

    def ok(l, b, other):
        return l % 2 == 1 or (not primes and (b + 1) % other != 0)

    def reason(l, b, other):
        tail = "so not prime" if primes else f"so it would end in 0 in base {other}"
        return f"no term has {l} digits in base {b} (an even-length base-{b} palindrome is a multiple of {b + 1}, {tail})"

    N, base, k, why = P ** L, P, L, []
    while True:
        lp, lq = ndig(N, P), ndig(N, Q)
        if not ok(lp, P, Q):
            why.append(reason(lp, P, Q))
            N, base, k = P ** lp, P, lp
        elif not ok(lq, Q, P):
            why.append(reason(lq, Q, P))
            N, base, k = Q ** lq, Q, lq
        else:
            return N, base, k, why


def sci(n):
    m, e = f"{float(n):.2e}".split("e")
    return f"{m}*10^{int(e)}"


def searched_text(it):
    """How the search covers everything below P^L: every length, or (prime sequences) every length but
    some even ones, which cannot hold a prime."""
    P, L, sk = it["P"], it["L"], it.get("skipped") or []
    if not sk:
        return f"all numbers below {nice_bound(P, L)[0]} searched"
    ls = ", ".join(str(l) for l in sk)
    return (f"every base-{P} length up to {L} searched except {ls} (an even-length base-{P} palindrome is a "
            f"multiple of {P + 1}, so not prime)")


def odd_length_comment(it):
    """(text, done) for the digit-count parity of the terms, or None.  A palindrome with an even number
    of digits in base k is a multiple of k + 1: in a prime sequence only k + 1 itself can be such a term,
    and in any sequence whose other base divides k + 1 none can (it would end in 0 there)."""
    def ndig(n, b):
        d = 1
        while n >= b:
            n //= b
            d += 1
        return d
    b1, b2, primes = it["b1"], it["b2"], it["primes"]
    bases = [(b, o) for b, o in ((b1, b2), (b2, b1)) if primes or (b + 1) % o == 0]
    if not bases:
        return None
    exc = {b: [n for n in it["mine"] if ndig(n, b) % 2 == 0] for b, o in bases}
    if any(len(v) > 1 for v in exc.values()):
        return None  # (cannot happen; keep silent rather than state something false)
    names = " and ".join(f"base {b}" for b, o in bases)
    if len(bases) == 2:
        names = f"both base {bases[0][0]} and base {bases[1][0]}"
    if primes:
        why = "a palindrome with an even number of digits in base k is a multiple of k + 1"
    else:
        why = "; ".join(f"a palindrome with an even number of digits in base {b} is a multiple of {b + 1}, "
                        f"so it would end in 0 in base {o}" for b, o in bases)
    ex = [f"{v[0]} ({ndig(v[0], b)} digits in base {b})" for b, v in exc.items() if v]
    head = (f"Except for {' and '.join(ex)}, all terms" if ex else "All terms")
    text = f"{head} have an odd number of digits in {names}, since {why}."
    lines = [l for l in it["info"].get("comments", [])]
    done = any(re.search(r"odd number of (decimal )?digits|even number of (decimal )?digits", l) for l in lines)
    return text, done


def stated_bound(comment, n):
    """The bound a comment states for a(n) ("a(n) > B^E" or "a(n) > 10^E"), as an integer, else None."""
    m = re.search(r"a\(" + str(n) + r"\)\s*>\s*(\d+)\s*\^\s*(\d+)", comment)
    return int(m.group(1)) ** int(m.group(2)) if m else None


def beyond_bound(b1, b2, L):
    """(text, hours): the lengths searched beyond the all-terms bound P^L, i.e. complete lengths above L
    and partly searched split lengths ('51 (56/64 parts)'; one-part timing slices, split > 64, are left
    out), and the GPU hours of every logged search of the pair."""
    rs = [r for r in log_entries() if sorted(r.get("bases") or ()) == sorted([b1, b2]) and r.get("status") in ("part", "done")]
    hours = sum(r.get("seconds", 0) + r.get("tableSeconds", 0) for r in rs) / 3600
    full = complete_lengths(rs)
    groups = {}
    for r in rs:
        if r["status"] == "part" and "plan" in r and r["L"] not in full:
            i, n = map(int, r["part"].split("/"))
            if n <= 64:
                groups.setdefault((r["L"], n, r["plan"]), set()).add(i)
    best = {}
    for (l, n, plan), got in groups.items():
        if l not in best or len(got) / n > best[l][0] / best[l][1]:
            best[l] = (len(got), n)
    txt = [f"complete: {', '.join(str(l) for l in sorted(x for x in full if x > L))}"] if any(x > L for x in full) else []
    txt += [f"partly: {l} ({k}/{n} parts)" for l, (k, n) in sorted(best.items()) if l > L]
    return "; ".join(txt) or "—", hours


def nice_bound(P, L):
    """P^L as text, plus a round power of 10 not above it."""
    lim = P ** L
    k = len(str(lim)) - 1
    return f"{P}^{L}" if P != 10 else f"10^{L}", f"10^{k}", lim


def _top_level(text):
    """Split text into its top-level parenthesized groups and the free text between them.  A '('
    opens a group only after a space or punctuation, so 'a(88)' in running text stays text, and
    parentheses inside a group, as in '(terms a(11)..a(15) ...)', stay in the group."""
    parts, cur, depth, inline, prev = [], "", 0, 0, " "
    for ch in text:
        if ch == "(" and depth == 0 and inline == 0 and (prev.isspace() or prev in ",;"):
            parts.append(cur)
            cur, depth = "", 1
        elif ch == ")" and depth == 1:
            parts.append(cur)
            cur, depth = "", 0
        else:
            cur += ch
            if ch == "(":
                depth, inline = (depth + 1, inline) if depth else (depth, inline + 1)
            elif ch == ")":
                depth, inline = (depth - 1, inline) if depth > 1 else (depth, max(0, inline - 1))
        prev = ch
    parts.append(cur)
    return [t for t in (re.sub(r"^[\s.,;]+|[\s.,;]+$", "", p) for p in parts) if t]


def bfile_on_disk(anum):
    """The b-file in results/bfiles/ as written (it may go beyond our own search, e.g. with terms from
    World!Of Numbers): its last index, its 'complete for all terms < X' bound and its '# credit:' lines."""
    p = os.path.join(RES, "bfiles", "b" + anum[1:] + ".txt")
    if not os.path.exists(p):
        return None
    last, bound, credits = None, None, []
    for line in open(p):
        if line.startswith("#"):
            m = re.search(r"complete for all terms < ([0-9^]+)", line)
            if m and not bound:
                bound = m.group(1)
            if line.startswith("# credit:"):
                credits.append(line[len("# credit:"):].strip())
        elif line.strip():
            last = int(line.split()[0])
    return {"last": last, "bound": bound, "credits": credits} if last is not None else None


def _split_notes(text):
    """Split text at the ';' that are not inside parentheses, dropping unmatched ')' (typos such as
    '(all terms < 14^47); terms 1..63 ...)' in a published line)."""
    out, cur, depth = [], "", 0
    for ch in text:
        if ch == ")" and depth == 0:
            continue
        if ch == ";" and depth == 0:
            out.append(cur)
            cur = ""
            continue
        depth += (ch == "(") - (ch == ")")
        cur += ch
    out.append(cur)
    return [t.strip() for t in out if t.strip()]


def credit_suffix(old_bfile_line, n_old, me=None):
    """Previous contributors of a b-file, for the '(terms 1..m from ...)' part of the new %H line.
    The old line's own notes are kept, flattened into a ';'-separated list; a b-file of `me` (an
    earlier extension of yours) is not credited to you again, only its notes are kept, except its
    'all terms < X' bound, which the new b-file's bound replaces."""
    if not old_bfile_line:
        return ""
    who = old_bfile_line.split(",")[0].strip()
    notes = []
    for g in _top_level(old_bfile_line.split("</a>", 1)[1] if "</a>" in old_bfile_line else ""):
        for t in _split_notes(g):
            if who == me and re.fullmatch(r"all terms < \S+", t):
                continue
            w0 = t.split()[0]
            if w0 in ("Terms", "Term", "First", "Computed", "Some", "All"):  # sentence starts inside our list
                t = w0.lower() + t[len(w0):]
            notes.append(t)
    head = [] if who == me else [f"terms 1..{n_old} from {who}"]
    m = re.fullmatch(r"terms < (\S+)", notes[0]) if notes and head else None
    if m:  # e.g. "(terms < 10^18)": fold into the range
        head = [f"terms 1..{n_old} (those < {m.group(1)}) from {who}"]
        notes.pop(0)
    return "; ".join(head + notes)


MANUAL_HELP = """Hand edits for submissions.md.  tools/submissions.py writes the generated document to
submissions_auto.md and then merges this file into it, giving submissions.md (hand content is marked).
A directive line starts with "@@"; the block after it (up to the next directive) is applied to the first
line of the generated document that matches:
  @@ replace-line <prefix>    replace the line that starts with <prefix>
  @@ replace-re <regex>       replace the line that matches <regex> (re.search)
  @@ insert-after <prefix>    insert the block after the line that starts with <prefix>
  @@ insert-before <prefix>   insert the block before the line that starts with <prefix>
A directive whose line is not found is reported and its block is kept at the end, under "Unplaced hand edits".
Lines before the first directive (like these) are comments."""


def merge_manual():
    """submissions.md = submissions_auto.md + the directives of submissions_manual.md (see MANUAL_HELP)."""
    auto = open(os.path.join(ROOT, "submissions_auto.md")).read().splitlines()
    mpath = os.path.join(ROOT, "submissions_manual.md")
    blocks = []
    if os.path.exists(mpath):
        cur = None
        for line in open(mpath).read().splitlines():
            m = re.match(r"@@ (replace-line|replace-re|insert-after|insert-before) (.+)$", line)
            if m:
                cur = [m.group(1), m.group(2), []]
                blocks.append(cur)
            elif cur is not None:
                cur[2].append(line)
    for b in blocks:  # trailing blank lines of a block belong to the separation, not the content
        while b[2] and not b[2][-1].strip():
            b[2].pop()
    out, unplaced = list(auto), []
    for kind, key, body in blocks:
        if kind == "replace-re":
            idx = next((i for i, l in enumerate(out) if re.search(key, l)), None)
        else:
            idx = next((i for i, l in enumerate(out) if l.startswith(key)), None)
        if idx is None:
            print(f"merge: no line for '@@ {kind} {key}' -- block kept under 'Unplaced hand edits'")
            unplaced.append((kind, key, body))
            continue
        if kind in ("replace-line", "replace-re"):
            out[idx:idx + 1] = body
        elif kind == "insert-after":
            out[idx + 1:idx + 1] = body
        else:
            out[idx:idx] = body
    if unplaced:
        out += ["", "## Unplaced hand edits", ""]
        for kind, key, body in unplaced:
            out += [f"(was: {kind} {key})", ""] + body + [""]
    head = [l for l in out[:1]]
    note = ["", "*Merged from `submissions_auto.md` (generated by `tools/submissions.py`) and `submissions_manual.md`",
            "(hand edits, marked \u270b).  Edit the manual file, not this one; rerun the tool to merge again.*"] if blocks else []
    out = head + note + out[1:]
    path = os.path.join(ROOT, "submissions.md")
    open(path, "w").write("\n".join(out) + "\n")
    print(path, f"({len(blocks)} hand edits, {len(unplaced)} unplaced)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--who", default="Jeff Sponaugle")
    ap.add_argument("--date", default=datetime.date.today().strftime("%b %d %Y"))
    ap.add_argument("--refresh", action="store_true")
    ap.add_argument("--merge-only", action="store_true", help="only merge submissions_manual.md into submissions_auto.md")
    a = ap.parse_args()
    if a.merge_only:
        merge_manual()
        return
    who, date = a.who, a.date
    sig = f"_{who}_, {date}"

    fam = oeis.family()
    items = []  # one per OEIS sequence touched
    newseq = []
    for fn in sorted(os.listdir(RES)):
        if not (fn.startswith("b") and fn.endswith(".tsv")):
            continue
        b1, b2 = map(int, fn[1:-4].split("_"))
        bd = bound_for(b1, b2)
        if not bd or bd[1] == 0:
            continue
        # the prime sequence's bound may go further: even lengths cannot hold primes (prime_bound_for)
        bdp = prime_bound_for(b1, b2) or bd + ([],)
        allterms = {}
        for line in open(os.path.join(RES, fn)):
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2 and p[0].isdigit():
                allterms[int(p[0])] = p[1] == "1"
        for primes in (False, True):
            P, L, lim, hours = bdp[:4] if primes else bd
            skipped = bdp[4] if primes else []
            terms = {n: isp for n, isp in allterms.items() if n < lim}
            e = fam.get(((b1, b2), primes))
            mine = sorted(n for n, isp in terms.items() if isp or not primes)
            if not e:
                if primes and len([x for x in mine if x > max(b1, b2)]) >= 2:
                    newseq.append((b1, b2, P, L, mine))
                continue
            if a.refresh:  # terms and b-file as published now
                e = oeis.entry(e["anum"], refresh=True)
            info = parse(e["anum"], entry_text(e["anum"], a.refresh))
            state = oeis_state(info, history_html(e["anum"], a.refresh), who)
            newer = [l for l in state["published_links"] if "Table of n" in l]
            if newer:  # approved since the entry text was built: the newest b-file line (newest first)
                info["bfile"] = newer[0]
            # terms in a pending edit count as known: they are submitted already
            published = set(oeis.all_terms(e))
            known = sorted(published | set(state["pending_terms"]))
            kset = set(known)
            new = [n for n in mine if n not in kset]
            pending_new = [n for n in mine if n in kset and n not in published]
            missing = [n for n in known if n < lim and n not in set(mine)]
            items.append(dict(anum=e["anum"], b1=b1, b2=b2, P=P, L=L, lim=lim, hours=hours, primes=primes,
                              info=info, state=state, known=known, mine=mine, new=new, missing=missing,
                              pending_new=pending_new, skipped=skipped))

    out = []
    w = out.append
    w("# OEIS submission candidates")
    w("")
    w(f"Generated {date} by `tools/submissions.py` from the dbpal results (`results/`), the search log")
    w("(`results/search_log.jsonl`, which certifies each bound length by length) and the live OEIS entries")
    w("and revision histories. Proposed lines are in OEIS internal format (`%C` comment, `%Y` cross-reference,")
    w(f"`%H` link, `%K` keywords), ready to paste into the edit form; attribution uses _{who}_.")
    w("")
    w(f"**Legend:** {DONE} done (published in the OEIS) · {TODO} needed: a result of ours that is not in the OEIS yet · "
      f"{PEND} not needed now: optional, or submitted and awaiting review (those say \"submitted\")")
    w("")

    # ---------------------------------------------------------------- bound comments vs the OEIS
    for it in items:
        inf, st = it["info"], it["state"]
        bexact, bround, lim = nice_bound(it["P"], it["L"])
        nxt = inf["offset"] + len(it["known"])
        btxt = bexact if it["P"] == 10 else f"{bexact} (about {sci(lim)})"
        it["core"] = f"a({nxt}) > {btxt}, if it exists."
        existing = inf["bound_comments"] + st["pending_comments"]
        it["bound_done"] = any(c.startswith(it["core"]) for c in existing)
        # an existing comment that already states an equal or stronger bound for the same term
        # (e.g. from searches the log cannot certify, like A060792's length 119) also counts
        it["stated_pub"] = max([b for b in (stated_bound(c, nxt) for c in inf["bound_comments"]) if b] or [0])
        it["stated_pend"] = max([b for b in (stated_bound(c, nxt) for c in st["pending_comments"]) if b] or [0])
        if max(it["stated_pub"], it["stated_pend"]) >= it["lim"]:
            it["bound_done"] = True
        it["own_bound"] = next((c for c in existing if who in c and not c.startswith(it["core"])), None)
        it["nxt"] = nxt
        # sparse sequences get a bound comment: prime sequences, and any entry that already has one
        it["sparse"] = it["primes"] or bool(existing) or len(it["known"]) <= 20

    tier1 = [it for it in items if it["new"] and it["sparse"]]
    tier2 = [it for it in items if it["sparse"] and not it["new"] and not it["bound_done"]]
    tier3 = [it for it in items if not it["primes"] and it["new"] and it not in tier1]
    done = [it for it in items if it["state"]["mine"]]
    consist = family_edits(fam, {it["anum"]: it["state"] for it in items})
    fam_members = {e["anum"] for (b, pr), e in fam.items() if pr and 10 in b}

    # ---------------------------------------------------------------- status of every proposed edit
    def short(c):  # a bound comment without its "if it exists" tail, signature and approximation
        return re.split(r",? if it exists| \(about|\. - | - _", c)[0].rstrip(".")

    for it in items:
        inf, st, anum = it["info"], it["state"], it["anum"]
        n_new = inf["offset"] + len(it["mine"]) - 1
        disk = bfile_on_disk(it["anum"]) if not it["primes"] else None
        if disk and disk["last"] > n_new:  # the b-file goes beyond our search (terms from other sources)
            n_new = disk["last"]
        it["n_new"], it["disk"] = n_new, (disk if disk and disk["last"] == n_new else None)
        pub = re.search(r"for n = (\d+)\.\.(\d+)", inf["bfile"] or "")
        it["pub_last"] = int(pub.group(2)) if pub else None  # last index of the published b-file
        it["n_add"] = n_new - (it["pub_last"] if pub else inf["offset"] + len(it["known"]) - 1)
        m = re.search(r"for n = (\d+)\.\.(\d+)", inf["bfile"] or "")
        mine_bfile = bool(m) and (inf["bfile"] or "").startswith(who)
        # new terms (published ones are read from the entry: extensions and a b-file of yours)
        if it in tier1:
            it["c_terms"] = f"{TODO} {len(it['new'])} new term(s)"
        elif it["pending_new"]:
            it["c_terms"] = f"{PEND} {len(it['pending_new'])} term(s) submitted"
        else:
            parts = [e.split(" from ")[0] for e in inf["ext"] if who in e]
            # your b-file's terms: those after the last index it credits to others (else after the data)
            tail = (inf["bfile"] or "").split("</a>", 1)[-1]
            credited = [int(x) for x in re.findall(r"a\((\d+)\)|\d+\.\.(\d+)", tail) for x in x if x]
            first = max(credited, default=inf["offset"] + len(inf["terms"]) - 1) + 1
            if mine_bfile and it["sparse"] and int(m.group(2)) >= first:
                parts.append(f"a({first})-a({m.group(2)}) in the b-file")
            it["c_terms"] = (f"{DONE} " + ", ".join(parts)) if parts else "—"
        # bound comment
        if not it["sparse"]:
            it["c_bound"] = "—"
        elif not it["bound_done"]:
            it["c_bound"] = f"{TODO} {short(it['core'])}" + (" (edit your older one)" if it["own_bound"] else "")
        elif any(c.startswith(it["core"]) for c in inf["bound_comments"]) or it["stated_pub"] >= it["lim"]:
            it["c_bound"] = f"{DONE} {short(it['core'])}" if any(c.startswith(it["core"]) for c in inf["bound_comments"]) \
                else f"{DONE} " + short(next(c for c in inf["bound_comments"] if stated_bound(c, it["nxt"]) == it["stated_pub"]))
        else:
            it["c_bound"] = f"{PEND} {short(it['core'])} (submitted)"
        # the stronger bound the same search proves once impossible lengths are skipped
        it["pcore"] = None
        if it["sparse"]:
            Q = it["b1"] + it["b2"] - it["P"]
            N, base, k, why = parity_bound(it["P"], Q, it["L"], it["primes"])
            if N > it["lim"]:
                ptxt = f"{base}^{k}" + (f" (about {sci(N)})" if base != 10 else "")
                it["pcore"], it["pwhy"] = f"a({it['nxt']}) > {ptxt}, if it exists.", why
                pend_by = sorted({r["who"] for r in st["pending_others"]
                                  if any(f"{base}^{k}" in n for o, n in r["secs"].get("COMMENTS", []))})
                if any(f"{base}^{k}" in c for c in inf["bound_comments"]) or it["stated_pub"] >= N:
                    it["pstatus"] = DONE
                elif any(f"{base}^{k}" in c for c in st["pending_comments"]) or it["stated_pend"] >= N:
                    it["pstatus"] = PEND
                else:
                    it["pstatus"] = OPT
                it["c_bound"] += f"<br>{it['pstatus']} {short(it['pcore'])} by parity" + (
                    ("" if it["pstatus"] != PEND else " (in a pending edit by others)" if pend_by else " (submitted)"))
        # family cross-references / keyword
        if anum in consist:
            lines = consist[anum][1]
            it["c_family"] = " ".join(f"{s} " + ("submitted: " if s == PEND else "") + ", ".join(lab for lab, l, x in lines if x == s)
                                      for s in (OPT, PEND) if any(x == s for lab, l, x in lines))
        else:
            it["c_family"] = f"{DONE} complete" if anum in fam_members else "—"
        # b-file
        if it in tier3 and it["pub_last"] is not None and it["pub_last"] >= n_new:
            it["c_bfile"] = f"{DONE} {inf['offset']}..{it['pub_last']}"  # already uploaded and approved
        elif it in tier3:
            pend = any(f"for n = {inf['offset']}..{n_new}" in t for t in st["pending_links"])
            more = " beyond the approved " + f"{inf['offset']}..{it['pub_last']}" if mine_bfile else ""
            it["c_bfile"] = f"{PEND if pend else TODO} {inf['offset']}..{n_new} (+{it['n_add']} terms{more})" + (" submitted" if pend else "")
        elif mine_bfile:
            it["c_bfile"] = f"{DONE} {m.group(1)}..{m.group(2)}"
        else:
            it["c_bfile"] = f"{DONE} nothing new" if not it["new"] else "—"
        # optional tidy-up: older bound comments by others that the new bound makes obsolete or superseded
        opt = []
        for c in inf["bound_comments"]:
            if who in c:
                continue
            if obsolete(c, it["nxt"]):
                opt.append(f"{OPT} \"{short(c)}\" is obsolete")
            elif c.startswith(f"a({it['nxt']})"):
                opt.append(f"{OPT} \"{short(c)}\" is superseded")
        it["c_opt"] = "<br>".join(opt) or "—"

    names = lambda its: ", ".join(sorted(x["anum"] for x in its))
    has = lambda it, s: any(s in it[k] for k in ("c_terms", "c_bound", "c_family", "c_bfile"))
    todo_bound = [it for it in items if it["c_bound"].startswith(TODO)]
    opt_fam = [it for it in items if OPT in it["c_family"]]
    todo_bf = [it for it in items if it["c_bfile"].startswith(TODO)]
    pend_any = [it for it in items if has(it, PEND) or it["state"]["pending_others"]]
    parity_opt = [it for it in items if it.get("pcore") and it["pstatus"] == OPT]
    digits_opt = [it for it in items if (odd_length_comment(it) or (None, True))[1] is False]
    done_terms = [it for it in items if it["c_terms"].startswith(DONE)]
    done_bound = [it for it in items if it["c_bound"].startswith(DONE)]
    opt_clean = [it for it in items if it["c_opt"] != "—"]

    w("## Status at a glance")
    w("")
    todo_parts = []
    if tier1:
        todo_parts.append(f"new terms for {names(tier1)} (section 1)")
    if todo_bound:
        todo_parts.append(f"{len(todo_bound)} bound comment(s) for {names(todo_bound)} (section 2)")
    if todo_bf:
        todo_parts.append(f"{len(todo_bf)} b-files (section 3)")
    w(f"* {TODO} **Needed:** " + ("; ".join(todo_parts) if todo_parts else "nothing") + ".")
    others = [it for it in items if it["state"]["pending_others"]]
    def pend_label(it):
        by = sorted({r["who"] for r in it["state"]["pending_others"]})
        return it["anum"] + (f" (edit by {' and '.join(by)}; see *Edits by others awaiting review* below)" if by else "")
    w(f"* {PEND} **Submitted, awaiting review:** " + ("; ".join(pend_label(it) for it in sorted(pend_any, key=lambda x: x["anum"]))
                                                    if pend_any else "nothing") + ".")
    w(f"* {OPT} **Optional:** stronger bounds by parity for {len(parity_opt)} sequences (section 2c, recommended)"
      + (f"; family cross-references / keyword for {names(opt_fam)} (section 2b)" if opt_fam else "")
      + (f"; digit-count comments for {len(digits_opt)} sequences (section 2d)" if digits_opt else "")
      + f"; {len(newseq)} possible new sequences (section 4)"
      + (f"; tidying older bound comments in {names(opt_clean)} (ask the editors)" if opt_clean else "") + ".")
    w(f"* {DONE} **Done (published):** new terms in {names(done_terms) or 'none'}; {len(done_bound)} bound comments"
      + "; your b-files: " + (names([it for it in items if it["c_bfile"].startswith(DONE) and it["c_bfile"] != f"{DONE} nothing new"]) or "none") + ".")
    w("")
    w("### Prime sequences, A060792 and A393014")
    w("")
    w("| Sequence | Bases | New terms | Bound comment | Family lines | Optional |")
    w("|---|---|---|---|---|---|")
    for it in sorted((x for x in items if x["sparse"]), key=lambda x: x["anum"]):
        w(f"| {it['anum']} | {it['b1']}, {it['b2']} | {it['c_terms']} | {it['c_bound']} | {it['c_family']} | {it['c_opt']} |")
    w("")
    w("### b-files (numbers palindromic in two bases)")
    w("")
    w("| Sequence | Bases | b-file in the OEIS | Proposed b-file |")
    w("|---|---|---|---|")
    for it in sorted((x for x in items if not x["sparse"]), key=lambda x: x["anum"]):
        m = re.search(r"for n = (\d+\.\.\d+)", it["info"]["bfile"] or "")
        w(f"| {it['anum']} | {it['b1']}, {it['b2']} | {m.group(1) if m else '—'} | {it['c_bfile']} |")
    w("")
    if others:
        w("### Edits by others awaiting review")
        w("")
        for it in sorted(others, key=lambda x: x["anum"]):
            st = it["state"]
            last = st["pending_others"][0]
            w(f"**{PEND} {it['anum']}** — status *{st['status']}* (latest revision #{last['rev']}, {last['date']}):")
            w("")
            # the draft as it stands: the newest text of every line the pending revisions changed
            latest = {}
            for r in reversed(st["pending_others"]):  # oldest first, so newer text wins
                for sec, ln in r["secs"].items():
                    for o, n in ln:
                        if sec != "STATUS" and n:
                            latest[(sec, o or n)] = n
            current = {}
            for (sec, key), n in latest.items():
                current.setdefault(sec, [])
                if n not in current[sec]:
                    current[sec].append(n)
            for sec, texts in current.items():
                w(f"* proposed {sec.lower()}: \"{texts[-1]}\"")
            for u, t, d in st["pending_notes"]:
                w(f"* discussion, {u} ({d}): {t}")
            w("")
    w("Re-run `python3 tools/submissions.py --refresh` after OEIS edits or more searching: it re-reads every")
    w("entry and its revision history, so the colours above always reflect the OEIS at generation time.")
    w("")

    # ---------------------------------------------------------------- reference notes
    w("## Notes for every submission")
    w("")
    w("* **Completeness.** Every bound below means *all* numbers under it were searched: each length")
    w("  (in the enumerated base) is logged as done only after the whole length finished. Lengths split")
    w("  across two machines count only when all parts used an identical, fingerprinted search plan.")
    w("  For a prime sequence, an even length that was not searched can still lie below its bound: an")
    w("  even-length palindrome in base b is a multiple of b+1, so it holds no prime (noted in section 2c).")
    w("* **Verification.** Every reported number was re-checked independently (GMP and a separate")
    w("  pure-Python checker: palindromic in both bases, Baillie-PSW for primality). For each sequence,")
    w("  every term already in the OEIS below the bound was re-found (none missing). The engines are")
    w("  cross-checked against brute force and against 14 full OEIS b-files (`make test`).")
    w("* **Method** (for a comment or a program link, if wanted): exhaustive meet-in-the-middle search.")
    w("  Fix the outer digits of a palindrome in one base; that fixes the leading digits in the other")
    w("  base and hence (palindrome) its trailing digits; matching middles are found by table lookup,")
    w("  ~N^(1/4) work for coprime bases. GPU (Apple Metal and NVIDIA CUDA) + CPU implementation, 'dbpal'.")
    w("* **b-files** are in `results/bfiles/` (format `n a(n)`, with `#` header lines that you may delete).")
    w("")
    w("How to submit (one edit per sequence; editors review each):")
    w("")
    w("1. Sign in at oeis.org, open the sequence, choose **Edit**.")
    w("2. For a b-file: upload it first (the b-file link on the edit page), then change the `%H` line.")
    w("3. Paste the lines below; put a short note in the edit summary, e.g. \"exhaustive search to X with")
    w("   a GPU meet-in-the-middle program; new term(s) verified, primality proven (Pocklington)\".")
    w("4. Keep each edit self-contained; several sequences of one family can be submitted the same day.")
    w("5. If you publish the program (e.g. on GitHub), a `%H` link to it can be added to A393014 and the")
    w("   entries whose terms it found, e.g. `%H A393014 " + who + ", <a href=\"https://...\">dbpal</a>, GPU")
    w("   search for numbers palindromic in two bases.`")
    w("")

    # ---------------------------------------------------------------- new terms
    w("## 1. New terms")
    w("")
    if not tier1:
        w(f"{DONE} Nothing left: every new term found so far is in the OEIS (published or pending review).")
        w("")
    for it in tier1:
        inf, anum = it["info"], it["anum"]
        P, L = it["P"], it["L"]
        bexact, bround, lim = nice_bound(P, L)
        n_old = len(it["known"])
        w(f"### {TODO} {anum} — {inf['name']}")
        w("")
        w(f"Currently {n_old} terms (largest {it['known'][-1]}); keywords `{inf['keywords']}`.")
        for c in inf["bound_comments"]:
            w(f"Existing bound comment: \"{c}\"" + (f" ({obsolete(c, it['nxt'])})" if obsolete(c, it["nxt"]) else ""))
        w("")
        idx0 = inf["offset"] + n_old
        newtxt = ",".join(str(n) for n in it["new"])
        fits = len(inf["data"]) + 1 + len(newtxt) <= DATA_LIMIT
        w("Proposed edits:")
        w("")
        w("```")
        if fits:
            w(f"%S {anum} {inf['data']},{newtxt}")
            w(f"   (append to the data; the field stays within ~{DATA_LIMIT} characters)")
        else:
            w(f"   DATA is already {len(inf['data'])} characters: the new term(s) go in the b-file only")
        rng = f"a({idx0})" if len(it["new"]) == 1 else f"a({idx0})-a({idx0 + len(it['new']) - 1})"
        w(f"%E {anum} {rng} from {sig}")
        nxt = idx0 + len(it["new"])
        w(f"%C {anum} a({nxt}) > {bexact}" + (f" (about {sci(lim)})" if P != 10 else "") + f", if it exists. - {sig}")
        if inf["bfile"] or not fits:
            n_new = inf["offset"] + len(it["mine"]) - 1
            cred = credit_suffix(inf["bfile"], n_old, who) if inf["bfile"] else ""
            cred = "; ".join(p for p in (cred, f"all terms < {bexact}") if p)
            w(f"%H {anum} {who}, <a href=\"/{anum}/b{anum[1:]}.txt\">Table of n, a(n) for n = {inf['offset']}..{n_new}</a>"
              + (f" ({cred})" if cred else ""))
            w(f"   (upload results/bfiles/b{anum[1:]}.txt)")
        w("```")
        w("")
        for n in it["new"]:
            w(f"* {n}")
            w(f"  * base {it['b1']}: `{to_str(n, it['b1'])}`")
            w(f"  * base {it['b2']}: `{to_str(n, it['b2'])}`")
            if it["primes"]:
                c = certify.certify(n)
                w(f"  * prime: " + ("proven (Pocklington certificate, Appendix B)" if c else "probable prime (BPSW)"))
        if inf["bound_comments"]:
            w("")
            w("The existing bound comment(s) are superseded by the new term; editors may delete or keep them.")
        if not it["primes"] and anum == "A060792":
            w("")
            w("Notable: first new term of A060792 since 2014 (a(18) > 3^93 was the last published progress, 2016).")
        if it["primes"] and "more" not in inf["keywords"]:
            w("")
            w("Keyword: consider adding `more` (further terms would be welcome; the sequence is not known to be finite).")
        w("")

    # ---------------------------------------------------------------- bounds
    w("## 2. Bound comments (no new term)")
    w("")
    if not tier2:
        w(f"{DONE} Nothing left: every bound comment is in the OEIS (published or pending; see the status table).")
        w("")
    else:
        w("Each line is a proposed `%C` comment; where an older bound comment exists it can be replaced.")
        w("\"(yours)\" marks your own earlier comment: edit it in place rather than adding a second one.")
        w("If you also take the parity step for the same entry (section 2c), submit that stronger bound instead:")
        w("it includes this one.")
        w("")
        w("| | Sequence | Bases | Terms | Existing bound | Proposed comment |")
        w("|---|---|---|---|---|---|")
        for it in sorted(tier2, key=lambda x: x["anum"]):
            inf = it["info"]
            old = "; ".join(c.split(" - ")[0] + (" (yours)" if who in c else "")
                            + (f" ({obsolete(c, it['nxt'])})" if obsolete(c, it["nxt"]) else "")
                            for c in inf["bound_comments"] + it["state"]["pending_comments"]) or "—"
            w(f"| {TODO} | {it['anum']} | {it['b1']}, {it['b2']} | {len(it['known'])} | {old} | `{it['core']} - {sig}` |")
        w("")
        a3 = next((it for it in tier2 if it["anum"] == "A393014"), None)
        if a3:
            bexact = nice_bound(a3["P"], a3["L"])[0]
            w(f"Note on A393014: the largest known term is a({len(a3['known'])}) = {a3['known'][-1]} (about {sci(a3['known'][-1])}).")
            w(f"The search covered all numbers below {bexact}: every odd base-9 length up to {a3['L']}. Even base-9 lengths")
            w("cannot contain terms: an even-length base-9 palindrome is a multiple of 10, hence even, while a")
            w("binary palindrome is odd.")
            w("")

    # ---------------------------------------------------------------- family consistency
    w("## 2b. Family consistency edits (optional; primes palindromic in bases 10 and b)")
    w("")
    w("Most members of A046472-A046484 list the whole family in a `%Y` line, give the intersection of")
    w("A002385 (palindromic primes) with the primes palindromic in base b, carry the keyword `more`, and")
    w("credit Patrick De Geest by full name. The entries below lack some of that (checked against the")
    bundle = any(it["anum"] in consist for it in tier2)
    w("live entries). Make each block one edit together with the same entry's bound update (section"
      + (" 2 or" if bundle else "") + " 2c), so each sequence")
    w("is edited once. Existing `%Y` lines stay; a `%K` line replaces the current keywords, and a `%H` line")
    w("replaces the one that credits \"P. De Geest\".")
    w("")
    if not consist:
        w(f"{DONE} Nothing left: every member of the family has these lines.")
        w("")
    for anum, (b, lines) in sorted(consist.items()):
        todo = [l for lab, l, x in lines if x == OPT]
        pend = [lab for lab, l, x in lines if x == PEND]
        w(f"### {OPT if todo else PEND} {anum} (bases 10 and {b})")
        w("")
        if todo:
            w("```")
            for l in todo:
                w(l)
            w("```")
            w("")
        if pend:
            w(f"{PEND} Submitted, awaiting review: {', '.join(pend)}.")
            w("")

    # ---------------------------------------------------------------- stronger bounds from parity
    w("## 2c. Stronger bounds from parity (optional, recommended)")
    w("")
    w("The searches prove more than the published comments say. An even-length palindrome in base b is a")
    w("multiple of b+1, so no prime (and, for some base pairs, no double palindrome) has an even number of")
    w("digits in either base. Skipping those lengths after the searched bound gives the bounds below.")
    w("Edit your published comment in place; the reason fits in the edit summary.")
    w("")
    rows = [it for it in items if it.get("pcore") and it["pstatus"] != DONE]
    if not rows:
        w(f"{DONE} Nothing left: every published bound already includes the parity step.")
        w("")
    else:
        w("| | Sequence | Published | Proposed comment | Why |")
        w("|---|---|---|---|---|")
        for it in sorted(rows, key=lambda x: x["anum"]):
            pub = next((short(c) for c in it["info"]["bound_comments"] if who in c), "—")
            why = searched_text(it) + "; " + "; ".join(it["pwhy"])
            w(f"| {it['pstatus']} | {it['anum']} | {pub} | `{it['pcore']} - {sig}` | {why} |")
        w("")
        if any(it["pstatus"] == PEND for it in rows):
            w(f"{PEND} rows are already in someone's pending edit: leave those entries alone until it is resolved")
            w("(the OEIS keeps one open draft per sequence).")
            w("")

    # ---------------------------------------------------------------- digit-count parity comments
    w("## 2d. Digit counts of the terms (optional comments)")
    w("")
    w("The parity rule behind section 2c also says something about every term, which most of these entries do")
    w("not state. Each line below is a proposed `%C` comment (exceptions are taken from the actual terms).")
    w("")
    prows = []
    for it in sorted(items, key=lambda x: x["anum"]):
        oc = odd_length_comment(it)
        if oc:
            prows.append((it, oc[0], oc[1]))
    w("| | Sequence | Bases | Proposed comment |")
    w("|---|---|---|---|")
    for it, text, stated in prows:  # (not 'done': that name holds the items with edits of yours, section 5)
        st = DONE if stated else OPT
        w(f"| {st} | {it['anum']} | {it['b1']}, {it['b2']} | " + ("already stated in the entry" if stated else f"`{text} - {sig}`") + " |")
    w("")

    # ---------------------------------------------------------------- b-files
    w("## 3. Extended b-files (numbers palindromic in two bases)")
    w("")
    if not tier3:
        w(f"{DONE} Nothing left: every b-file extension is in the OEIS.")
        w("")
    w("Each b-file is complete up to the stated bound and starts with the existing terms (checked equal).")
    w("Upload the file from `results/bfiles/` and replace the `%H` b-file line with the one given.")
    w("")
    w("| | Sequence | Bases | Existing b-file | New b-file | New terms |")
    w("|---|---|---|---|---|---|")
    for it in sorted(tier3, key=lambda x: x["anum"]):
        inf = it["info"]
        bexact, bround, lim = nice_bound(it["P"], it["L"])
        n_new = it["n_new"]
        bnd = it["disk"]["bound"] if it["disk"] and it["disk"]["bound"] else bexact
        src = " incl. other sources, see the %H credits" if it["disk"] and it["disk"]["credits"] else ""
        old = re.search(r"for n = (\d+\.\.\d+)", inf["bfile"] or "")
        w(f"| {it['c_bfile'].split()[0]} | {it['anum']} | {it['b1']}, {it['b2']} | {old.group(1) if old else '—'} | {inf['offset']}..{n_new} (all terms < {bnd}{src}) | {it['n_add']} |")
    w("")
    w(f"Proposed `%H` lines (the {TODO} ones):")
    w("")
    w("```")
    for it in sorted((x for x in tier3 if x["c_bfile"].startswith(TODO)), key=lambda x: x["anum"]):
        inf, anum = it["info"], it["anum"]
        bexact, bround, lim = nice_bound(it["P"], it["L"])
        n_old = len(it["known"])
        n_new = it["n_new"]
        cred = credit_suffix(inf["bfile"], n_old, who)
        extra = it["disk"]["credits"] if it["disk"] else []
        bnd = it["disk"]["bound"] if it["disk"] and it["disk"]["bound"] else bexact
        parts = [p for p in (cred, *extra, f"all terms < {bnd}") if p]
        w(f"%H {anum} {who}, <a href=\"/{anum}/b{anum[1:]}.txt\">Table of n, a(n) for n = {inf['offset']}..{n_new}</a> ({'; '.join(parts)})")
    w("```")
    w("")
    w("Where the data section is short of the limit, a few more terms could also be appended to `%S`;")
    w("usually the b-file is enough.")
    w("")

    # ---------------------------------------------------------------- unchanged
    same = [it for it in items if not it["primes"] and not it["new"]]
    if same:
        w("Searched, nothing beyond the OEIS data: " +
          ", ".join(f"{it['anum']} ({it['b1']},{it['b2']}; all terms < {nice_bound(it['P'], it['L'])[0]} confirmed)"
                    for it in same) + ".")
        w("")

    # ---------------------------------------------------------------- new sequences
    w("## 4. Possible new sequences (optional)")
    w("")
    w("Primes that are palindromic in two bases where the OEIS has no such sequence. An OEIS search for")
    w("the first terms of each list returned no match (last checked Oct 31 2026). The (10, b) ones would continue the")
    w("family A046472-A046484 (which stops at b = 16); the others are the primes in an existing")
    w("\"palindromic in bases b1 and b2\" sequence (cross-reference it). Editors may consider some of these")
    w("too sparse or too arbitrary; submit only the ones you find worthwhile.")
    w("")
    for b1, b2, P, L, pr in newseq:
        allseq = fam.get(((b1, b2), False))
        bexact, bround, lim = nice_bound(P, L)
        w(f"* {OPT} **Primes that are palindromic in bases {b1} and {b2}** "
          + (f"(primes in {allseq['anum']}); " if allseq else "; ")
          + f"complete below {bexact}" + (f" (about {sci(lim)})" if P != 10 else "") + f": {', '.join(map(str, pr))}")
    w("")

    # ---------------------------------------------------------------- history
    w("## 5. Your edits in the OEIS revision histories")
    w("")
    if not done:
        w(f"No revision by {who} in the (latest page of the) revision histories of these sequences.")
    else:
        fetched = min(os.path.getmtime(os.path.join(FULL, it["anum"] + ".history.html")) for it in done)
        w(f"From the latest page of each revision history (fetched {time.strftime('%b %d %Y %H:%M', time.localtime(fetched))});")
        w("older edits drop off that page, so the status tables above read the published entries instead.")
        w("")
        w("| Sequence | Your edits | OEIS status |")
        w("|---|---|---|")
        for it in sorted(done, key=lambda x: x["anum"]):
            st, inf = it["state"], it["info"]
            edits = "<br>".join(f"{edit_summary(r)} ({r['date']})" for r in reversed(st["mine"]))
            # a b-file edit of yours that a later edit of yours undid (the published range is the old one)
            rng = lambda t: (re.search(r"for n = (\d+\.\.\d+)", t or "") or [None, None])[1]
            bf = [(o, n) for r in st["mine"] for o, n in r["secs"].get("LINKS", []) if "Table of n" in o + n]  # newest first
            # (not when the published b-file is yours: an upload, a revert and a re-upload end there too)
            withdrawn = (not (inf["bfile"] or "").startswith(who) and len(bf) >= 2 and rng(bf[0][1]) == rng(inf["bfile"])
                         and any(rng(n) != rng(inf["bfile"]) for o, n in bf[1:]))
            if st["pending"]:
                status = PEND + " " + {"proposed": "proposed, awaiting review", "reviewed": "reviewed, awaiting approval",
                                      "editing": "draft (status editing): not yet submitted"}.get(st["status"], st["status"])
            elif withdrawn:
                status = f"{TODO} b-file edit withdrawn (reverted by you; the entry, #{inf['rev']}, keeps b-file {rng(inf['bfile'])})"
            else:
                status = f"{DONE} published {inf['revdate']} (#{inf['rev']})"
            w(f"| {it['anum']} | {edits} | {status} |")
        notes = [(it["anum"], u, t, d) for it in done for u, t, d in it["state"]["notes"]]
        if notes:
            w("")
            w("Editor notes:")
            w("")
            for anum, u, t, d in notes:
                w(f"* {anum}, {u} ({d}): {t}")
    w("")

    # ---------------------------------------------------------------- appendix A
    w("## Appendix A. Certified bounds per base pair")
    w("")
    w("\"Searched below\" is the bound for all terms (every length up to it searched). \"Also searched\" lists the")
    w("lengths of the enumerated base searched beyond it: complete ones count for the prime sequence where the")
    w("lengths between them are even (section 2c), and partly searched ones (finished parts of a split length)")
    w("count for nothing until the rest is searched with the same plan. GPU hours cover every logged search of the pair.")
    w("")
    w("| Bases | Searched below | Also searched | GPU hours logged |")
    w("|---|---|---|---|")
    seen = set()
    for it in sorted(items, key=lambda x: (x["b1"], x["b2"])):
        k = (it["b1"], it["b2"])
        if k in seen:
            continue
        seen.add(k)
        bexact, bround, lim = nice_bound(it["P"], it["L"])
        also, hours = beyond_bound(it["b1"], it["b2"], it["L"])
        w(f"| {it['b1']}, {it['b2']} | {bexact} (about {sci(lim)}) | {also} | {hours:.2f} |")
    w("")

    # ---------------------------------------------------------------- appendix B
    w("## Appendix B. Primality certificates of the new prime terms")
    w("")
    if not any(it["primes"] and (it["new"] or it["pending_new"]) for it in items):
        w("None needed: every new prime term found so far is published in the OEIS.")
        w("")
    w("Pocklington's theorem: if N-1 = F*R with F > sqrt(N), and for every prime q dividing F some base a")
    w("satisfies a^(N-1) = 1 (mod N) and gcd(a^((N-1)/q) - 1, N) = 1, then N is prime. Here N-1 is factored")
    w("completely; prime factors above 10^12 are certified the same way (recursively), smaller ones by")
    w("trial division. Regenerate with `python3 tools/certify.py N`.")
    w("")
    for it in sorted(items, key=lambda x: (x not in tier1, x["anum"])):
        if not it["primes"]:
            continue
        for n in it["new"] + it["pending_new"]:
            c = certify.certify(n)
            w(f"### {it['anum']}: {n}" + (" (submitted, pending review)" if n in it["pending_new"] else ""))
            w("")
            w("```")
            lines = []

            def emit(cc, ind=0):
                pad = "  " * ind
                if cc["method"] == "trial division":
                    lines.append(f"{pad}{cc['N']} prime (trial division)")
                    return
                lines.append(f"{pad}N = {cc['N']}: N-1 fully factored, witnesses:")
                for f in cc["factors"]:
                    lines.append(f"{pad}  q = {f['q']}" + (f"^{f['e']}" if f["e"] > 1 else "") + f"  a = {f['a']}")
                    if f["cert"]["method"] != "trial division":
                        emit(f["cert"], ind + 2)

            if c:
                emit(c)
            else:
                lines.append("no certificate produced (probable prime by BPSW)")
            for l in lines:
                w(l)
            w("```")
            w("")
    auto = os.path.join(ROOT, "submissions_auto.md")
    open(auto, "w").write("\n".join(out).replace(OPT, OPT_SHOWN) + "\n")
    print(auto)
    merge_manual()


if __name__ == "__main__":
    main()
