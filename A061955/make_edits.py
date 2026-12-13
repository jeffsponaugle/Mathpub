#!/usr/bin/env python3
"""make_edits.py -- write the EXAMPLE (%e) and PROG (%o) blocks of edits/<A>.txt for the 96
reversed-digit sequences (bases 2..25: Rk A029495+, Ld A029519+, Rd A061931+, Lk A061955+).

    ./make_edits.py          write the missing blocks, then check every one against bfiles/:
                             run each program and compare its list, recompute each example
    ./make_edits.py --force  rewrite the blocks that are there too

The example uses the smallest term n >= base, so that the words show the reversal and the
zeros, preferring one whose concatenation has at most 60 digits; it is not signed (OEIS
examples usually are not).  It replaces a published
"See Axxxxxx for example."; after a published real example it is added, with a term that
example does not use.  The program is a generator like A029496's, listing the terms below
LIMIT; it is left out where OEIS already has a Python program.  Other lines of edits/<A>.txt
are kept, and the blocks of the hand-written files (HAND) are left alone.  Afterwards run
./oeis_status.py to fold them into submissions.md.
"""
import os, re, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
FAMS = [(29495, "Rk"), (29519, "Ld"), (61931, "Rd"), (61955, "Lk")]
DIG = "0123456789ABCDEFGHIJKLMNOP"
HAND = {"A029496"}                     # blocks written by hand
LIMIT = 30000                          # each program lists the terms below this (about a second)
HEADER = """# Hand-written additions/replacements, folded into submissions.md by oeis_status.py.
# One OEIS line per entry; {NAME} and {DATE} are filled in; "##replaces: TEXT" marks a line
# that replaces the published one beginning with TEXT.  Delete a line to drop it.
# The %e lines are one example and the %o lines one program (from make_edits.py): each is
# shown in the proposed edit, and again as plain text for its box (EXAMPLE, PROG) of the
# OEIS edit form.
"""


def rep(k, b):                         # k in base b
    s = ""
    while k:
        k, r = divmod(k, b)
        s = DIG[r] + s
    return s


def word(k, b, drop):                  # the same, most significant digit on the right
    w = rep(k, b)[::-1]
    return w.lstrip("0") if drop else w


def wrap(text, width=80):
    lines, cur = [], ""
    for w in text.split(" "):
        if cur and len(cur) + 1 + len(w) > width:
            lines.append(cur)
            cur = w
        else:
            cur = f"{cur} {w}" if cur else w
    return lines + [cur]


def concat(n, b, left, drop):
    ws = [word(k, b, drop) for k in range(1, n + 1)]
    return ws, "".join(reversed(ws) if left else ws)


def residue(cat_words, b, n):          # the concatenation mod n, word by word
    r = 0
    for w in cat_words:
        r = (r * b ** len(w) + int(w, b)) % n
    return r


def pick(terms, b, left, drop, avoid):
    cands = [(i, n) for i, n in enumerate(terms, 1) if n >= b and n not in avoid]
    for i, n in cands:
        if n > 1000: break
        if len(concat(n, b, left, drop)[1]) <= 60: return i, n
    return cands[0]


def short_list(ws, b, n):              # 1, 2, ..., w(b-1), w(b), w(b+1), ..., w(n)
    m = min(n, b - 1)
    out = ws[:m] if m <= 4 else [ws[0], ws[1], "...", ws[m - 1]]
    if n >= b:
        out += ws[b - 1:min(n, b + 1)]
        if n > b + 2: out.append("...")
        if n > b + 1: out.append(ws[n - 1])
    return ", ".join(out)


def example(tag, b, i, n):
    left, drop = tag[0] == "L", tag[1] == "d"
    zeros = "least significant zeros dropped" if drop else "zeros kept"
    ws, cat = concat(n, b, left, drop)
    assert residue(reversed(ws) if left else ws, b, n) == 0, (tag, b, n)
    L = len(cat)
    if L <= 60:
        val = int(cat, b)
        q = val // n
        assert val == n * q
        value = f"{val} = {n}*{q}" if len(str(val)) <= 45 else f"divisible by {n}"
    else:
        val, value = None, f"divisible by {n}"
    shown = f"{cat[:20]}...{cat[-12:]}" if L > 60 else cat
    if n <= 12 and L <= 60:
        reps = ", ".join(rep(k, b) for k in range(1, n + 1))
        note = " (digits A = 10, B = 11, ...)" if re.search("[A-Z]", reps + cat) else ""
        s = (f"a({i}) = {n}: 1..{n} in base {b}{note} are {reps}. Written with the most significant "
             f"digit on the right, {zeros}, they are {', '.join(ws)}")
        s += (f"; concatenated from {n} down to 1 they give {cat} in base {b}, which is {value}."
              if left else f", and their concatenation {cat} in base {b} is {value}.")
    else:
        lst = short_list(ws, b, n)
        note = " (digits A = 10, B = 11, ...)" if re.search("[A-Z]", lst + shown) else ""
        s = f"a({i}) = {n}: written in base {b}{note} with the most significant digit on the right, {zeros}, 1..{n} are {lst}"
        if L > 60:
            s += (f"; concatenated from {n} down to 1 they give {shown} in base {b}, which has {L} digits "
                  f"and is divisible by {n}." if left else
                  f"; their concatenation {shown} in base {b} has {L} digits and is divisible by {n}.")
        else:
            s += (f"; concatenated from {n} down to 1 they give {cat} in base {b}, which is {value}."
                  if left else f"; their concatenation {cat} in base {b} is {value}.")
    return wrap(s)                     # unsigned: "Examples are usually not signed" (OEIS editor, A029497)


def program(key, tag, b, cnt):
    left, drop = tag[0] == "L", tag[1] == "d"
    g = f"{key}_gen"
    P = ["(Python)", "from itertools import count, islice", f"def {g}(): # generator of terms",
         f"    c, p = 0, 1 # p = {b}**(digits so far)" if left else "    c = 0",
         "    for n in count(1):", "        v, k, l = 0, n, 0"]
    if drop:
        P += [f"        while k % {b} == 0:", f"            k //= {b} # drop the least significant zeros"]
    P += ["        while k:", f"            k, r = divmod(k, {b})",
          f"            v, l = {b}*v+r, l+1 # n in base {b} backwards: value v, l digits",
          f"        c, p = c+v*p, p*{b}**l # put it on the left" if left else
          f"        c = c*{b}**l+v # append it on the right",
          "        if c % n == 0:", "            yield n",
          f"{key}_list = list(islice({g}(), {cnt})) # {{NAME}}, {{DATE}}"]
    return P


def main():
    problems, report = [], []
    for first, tag in FAMS:
        for b in range(2, 26):
            key = f"A{first + b - 2:06d}"
            terms = [int(l.split()[1]) for l in open(os.path.join(HERE, "bfiles", f"b{key[1:]}.txt"))
                     if l.strip() and not l.startswith("#")]
            now = open(os.path.join(HERE, "data", "oeis_now", f"{key}.txt")).read()
            pub_e = re.findall(rf"^%e {key} (.*)$", now, re.M)
            pointer = len(pub_e) == 1 and re.fullmatch(r"See A\d{6} for (an )?examples?\.", pub_e[0].strip())
            has_py = re.search(rf"^%o {key} \(Python\)", now, re.M)
            path = os.path.join(HERE, "edits", f"{key}.txt")
            old = open(path).read().splitlines() if os.path.exists(path) else []
            if key in HAND:
                report.append(f"{key} {tag}:{b:<2} hand-written, left alone")
                continue
            avoid = set() if pointer else {int(x) for x in re.findall(r"\d+", " ".join(pub_e))} & set(terms)
            i, n = pick(terms, b, tag[0] == "L", tag[1] == "d", avoid)
            ex = example(tag, b, i, n)
            if pointer: ex[0] += f" ##replaces: {pub_e[0].strip()}"
            cnt = max(1, sum(1 for x in terms if x < LIMIT))
            prog = [] if has_py else program(key, tag, b, cnt)
            if prog:                                   # run it and compare with the b-file
                src = "\n".join(prog[1:]).replace("{NAME}", "N").replace("{DATE}", "D")
                env, t = {}, time.time()
                exec(src, env)
                got, dt = env[f"{key}_list"], time.time() - t
                if got != terms[:cnt]: problems.append(f"{key}: program gives {got[:8]}, b-file {terms[:8]}")
            else:
                dt = 0
            if "--force" not in sys.argv:            # keep blocks already written (some are published)
                if any(l.startswith(f"%e {key} ") for l in old): ex = None
                if any(l.startswith(f"%o {key} ") for l in old): prog = None
            keep = "eo".replace("e" if ex is not None else "", "").replace("o" if prog is not None else "", "")
            kept = [l for l in old if not re.match(rf"%[eo] {key} ", l) or l[1] in keep]
            if not any(l.startswith("#") for l in kept): kept = HEADER.rstrip("\n").split("\n") + kept
            with open(path, "w") as fh:
                fh.write("\n".join(kept + [f"%e {key} {l}" for l in ex or []] + [f"%o {key} {l}" for l in prog or []]) + "\n")
            report.append(f"{key} {tag}:{b:<2} example a({i}) = {n}{' (replaces pointer)' if pointer else ' (added)'}; "
                          + (f"program lists {cnt} terms in {dt:.1f} s" if prog else "program: OEIS has Python already"))
    print("\n".join(report))
    print("\n".join(f"PROBLEM {p}" for p in problems) or "all programs reproduce the b-file terms; all examples check")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
