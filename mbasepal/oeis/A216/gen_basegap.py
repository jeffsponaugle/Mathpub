#!/usr/bin/env python3
"""Generate the per-sequence OEIS edit sections for A216902-A216910 (and the
length-16 DATA line) from the b-files and the live OEIS JSON, then splice them
into SUBMISSIONS.md between its BEGIN/END BASEGAP and L16DATA markers.

usage: gen_basegap.py JSON_DIR BFILE_DIR SUBMISSIONS.md ["Mon DD YYYY"]
JSON_DIR holds A216902.json ... A216910.json, each fetched from
https://oeis.org/search?q=id:A216902&fmt=json. Safe to re-run."""
import json, re, sys

JS = sys.argv[1]          # dir with A2169xx.json (live OEIS)
BF = sys.argv[2]          # oeis/A216/bfiles/
MD = sys.argv[3]          # SUBMISSIONS.md to splice into
DATE = sys.argv[4] if len(sys.argv) > 4 else 'Oct 19 2026'
LIMIT = 260
LEN = {216902: 8, 216903: 9, 216904: 10, 216905: 11, 216906: 12,
       216907: 13, 216908: 14, 216909: 15, 216910: 17}
# chosen example term n and its smaller base (verified separately)
EX = {216903: 11, 216905: 16, 216906: 9, 216907: 13, 216908: 6,
      216909: 6, 216910: 6}
DIG = '0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ'


def iroot(v, k):
    x = int(round(v ** (1.0 / k)))
    while x ** k > v: x -= 1
    while (x + 1) ** k <= v: x += 1
    return x


def digs(v, b):
    d = []
    while v: d.append(v % b); v //= b
    return d[::-1]


def pairs(v, L, g):
    out = []
    for B in range(max(2, iroot(v, L) - 1), iroot(v, L - 1) + 2):
        d, e = digs(v, B), digs(v, B + g)
        if len(d) == L and d == d[::-1] and len(e) == L and e == e[::-1]:
            out.append(B)
    return out


def rep(v, b):
    d = digs(v, b)
    if b <= 36 or max(d) < 10:
        return ''.join(DIG[x] for x in d), b <= 36 and max(d) >= 10
    return '[' + ', '.join(map(str, d)) + ']', False


def load(f):
    rows = [l.split() for l in open(f) if l.strip() and not l.startswith('#')]
    return [int(a) for a, b in rows], [b for a, b in rows]


def maxdata(vals):
    k = 0
    for j in range(1, len(vals) + 1):
        if len(','.join(vals[:j])) <= LIMIT: k = j
        else: break
    return k


def wrap(text, first=0, width=76, indent='  '):
    """Wrap a list item's text. `first` is the width already used on the
    first line. A continuation line must never start with "-" (Markdown would
    read "  - Jeff Sponaugle" as a nested bullet), so "-" sticks to the next
    word."""
    words, lines, cur, used = [], [], '', first
    for w in text.split(' '):
        if words and words[-1] == '-':
            words[-1] += ' ' + w
        else:
            words.append(w)
    for w in words:
        if cur and used + len(cur) + 1 + len(w) > width:
            lines.append(cur); cur = w; used = len(indent)
        else:
            cur = w if not cur else cur + ' ' + w
    lines.append(cur)
    return ('\n' + indent).join(lines).replace(' ', ' ')


def item(label, text):
    head = f'- **{label}**: '
    return head + wrap(text, first=len(head))


out = []
summary = []
for A, L in LEN.items():
    d = json.load(open(f'{JS}/A{A}.json'))
    r = d[0] if isinstance(d, list) else d['results'][0]
    live = r['data'].split(',')
    n, v = load(f'{BF}/b{A}.txt')
    assert v[:len(live)] == live, A
    n0, nl = n[0], n[len(live) - 1]
    k = maxdata(v)
    grow = k > len(live)
    kk = max(k, len(live))
    bases = []
    for j in range(kk):
        p = pairs(int(v[j]), L, n[j])
        assert len(p) == 1, (A, n[j], p)
        bases.append(p[0])
    cm = ' '.join(r.get('comment', []))
    m = re.search(r'((?:Smaller|Smallest)[^.]*? are) ([0-9, ]+?)\.', cm)
    phrase, lst = m.group(1), [int(x) for x in m.group(2).split(',')]
    blk = [f'#### A{A} (length {L})']
    blk.append(item('LINKS', f'"Jeff Sponaugle, Table of n, a(n) for n = '
                    f'{n0}..{n[-1]}", uploading `A216/bfiles/b{A}.txt`.'))
    if grow:
        nxt = len(','.join(v[:k + 1]))
        blk.append(item('DATA', f'a({n0})-a({n[k-1]}), '
                        f'{len(",".join(v[:k]))} characters (adding '
                        f'a({n[k]}) would make {nxt}). It now holds '
                        f'a({n0})-a({nl}).'))
        blk.append('  ```')
        blk.append('  ' + ','.join(v[:k]))
        blk.append('  ```')
        blk.append(item('EXTENSIONS', f'"a({n[len(live)]}) onward from '
                        f'_Jeff Sponaugle_, {DATE}"'))
        ext = f'a({n[len(live)]}) onward'
    else:
        blk.append(item('DATA', f'no change. It already holds '
                        f'a({n0})-a({nl}) in {len(r["data"])} characters, '
                        f'over the limit.'))
        blk.append(item('EXTENSIONS', 'none (no new DATA terms).'))
        ext = 'none'
    if lst == bases[:len(lst)]:
        add = bases[len(lst):kk]
        lo, hi = n[len(lst)], n[kk - 1]
        blk.append(item('COMMENTS',
            f'in "{phrase} {", ".join(map(str, lst))}", append '
            f'{", ".join(map(str, add))} (the smaller bases for '
            f'a({lo})-a({hi})).'))
    else:
        # A216907: the list skips a(9); give the corrected full list
        j9 = [j for j in range(len(bases)) if bases[j] not in lst][0]
        blk.append(item('COMMENTS',
            f'the list "{phrase} {", ".join(map(str, lst))}" leaves out '
            f'a({n[j9]}) = {v[j9]}, which is a {L}-digit palindrome in bases '
            f'{bases[j9]} and {bases[j9] + n[j9]}: {lst[j9 - 1]} belongs to '
            f'a({n[j9 - 1]}) and {lst[j9]} to a({n[j9 + 1]}). Replace it with '
            f'{", ".join(map(str, bases[:kk]))} (a({n0})-a({n[kk - 1]})), and '
            f'say why in the edit\'s discussion note.'))
    if A == 216902:
        blk.append(item('EXAMPLE',
            '"a(20) = 1178104962402 is RL7AA7LR in base 33 (R = 27, L = 21, '
            'A = 10) and 10866801 in base 53 = 33 + 20, that is, 53^7 + '
            '8*53^5 + 6*53^4 + 6*53^3 + 8*53^2 + 1. No smaller number is an '
            '8-digit palindrome in two bases differing by 20. - Jeff '
            'Sponaugle"'))
    elif A in EX:
        t = EX[A]; j = n.index(t); val = int(v[j]); B = bases[j]
        r1, l1 = rep(val, B); r2, l2 = rep(val, B + t)
        key = ' (A = 10, B = 11, ...)'
        # put the letter key right after the one representation using
        # letters, or at the end when both do
        k1 = key if l1 and not l2 else ''
        k2 = key if l2 or (l1 and l2) else ''
        blk.append(item('EXAMPLE',
            f'"a({t}) = {val} is {r1} in base {B}{k1} and {r2} in base '
            f'{B + t}{k2}. - Jeff Sponaugle"'))
    if A == 216910:
        blk.append(item('CROSSREFS',
            'its comment says no length-16 sequence exists. Once the new one '
            '(below) has its A-number, add it here.'))
    out.append('\n'.join(blk))
    summary.append((A, L, f'n = {n0}..{n[-1]}',
                    f'a({n0})-a({nl}) → a({n0})-a({n[k-1]})' if grow
                    else f'a({n0})-a({nl}), already over the limit: no change',
                    ext))

tbl = ['| Sequence | Length | b-file | DATA (now → after) | EXTENSIONS |',
       '|---|---|---|---|---|']
for A, L, b, dd, e in summary:
    tbl.append(f'| A{A} | {L} | {b} | {dd} | {e} |')
section = '\n'.join(tbl) + '\n\n' + '\n\n'.join(out)

# length-16 DATA line
n16, v16 = load(f'{BF}/b_new_L16.txt')
k16 = maxdata(v16)
l16 = (f'- **Data** (n = {n16[0]}..{n16[k16-1]}, {len(",".join(v16[:k16]))} '
       f'characters; adding a({n16[k16]}) would make '
       f'{len(",".join(v16[:k16+1]))}):\n  ```\n  {",".join(v16[:k16])}\n  ```')


def splice(md, name, body):
    b = re.search(rf'<!-- BEGIN {name}[^>]*-->\n', md)
    e = md.index(f'<!-- END {name} -->')
    return md[:b.end()] + body + '\n' + md[e:]


md = open(MD).read()
md = splice(splice(md, 'BASEGAP', section), 'L16DATA', l16)
open(MD, 'w').write(md)
print(f'spliced {len(summary)} sequences and the length-16 DATA line into {MD}')
