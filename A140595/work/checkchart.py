import re, sys
from a140595 import second_nondivisor as s, Tree
f = lambda n: n + s(n)
lines = open(sys.argv[1]).read().split('\n')
lines = [l for l in lines if l]
tok = {}   # (line, startpos) -> number
for i, l in enumerate(lines):
    for m in re.finditer(r'\d+', l): tok[(i, m.start())] = int(m.group())
starts = sorted({p for (_, p) in tok})
col = {p: c for c, p in enumerate(starts)}
errors = []
for (i, p), n in tok.items():
    l = lines[i]; q = p + len(str(n))
    while q < len(l) and l[q] == '-': q += 1
    if q < len(l) and l[q].isdigit():
        target = tok[(i, q)]
    elif q < len(l) and l[q] == '+':
        r = i - 1
        while r >= 0 and q < len(lines[r]) and lines[r][q] in '|+': r -= 1
        target = tok.get((r, q))
    else:
        target = None   # trails off the right edge
    if target is not None and target != f(n):
        errors.append(f"{n} -> drawn {target}, but f({n}) = {f(n)}")
print("columns used:", {p: col[p] for p in starts})
print("column == floor(n/4) for all:", all(col[p] == n // 4 for (i, p), n in tok.items()))
print("edge errors:", errors if errors else "none")
read = [n for c in range(len(starts)) for (i, p), n in sorted(tok.items()) if col[p] == c]
print("read by columns:", read)
T = Tree(200, 'pred')
order = {v: k for k, v in enumerate(T.terms(200))}
print("consistent with depth-first ('pred') order:", read == sorted(read, key=lambda n: order[n]))
