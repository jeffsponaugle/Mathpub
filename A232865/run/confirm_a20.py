#!/usr/bin/env python3
"""Final verdict on the candidate a(20) of A232865, from three independent pieces of evidence:
  1. Lucy_Hedgehog (multi-modular, no sieving) at x = p and x = p-1:
       pi(p) = m, pi(p) - pi(p-1) = 1 (p prime), and m | S(p) = sum_{q<=p} q^7.
  2. The production search (GPU arithmetic) reported its first hit above a(19) at (m, p).
  3. An independent re-scan of (a(19), p] (GPU sieve + CPU arithmetic for every divisibility test):
       exactly one hit, at (m, p), and its final exact state equals Lucy's state at p.
Usage: python3 run/confirm_a20.py   (from the project directory)

Inputs (paths relative to the project directory):
  data/lucy_hit_<P>.txt   lucy7 output at x = P (all 10 tasks) and x = P-1 (task c)
  run/studio_A_hits.txt   hits reported by the production run that found P (copied from the studio)
  run/verify/state.txt    final state of the independent re-scan (a232865 --cpuarith ... --end P)
  run/verify/hits.txt     hits reported by the re-scan
Output: one [PASS]/[FAIL] line per check and a final VERDICT line. Exit status 1 only if the Lucy data
is missing; a missing re-scan state file raises (it is required evidence).
"""
import sys, os
sys.path.insert(0, 'src')
from crt import combine

A19, M19 = 47008163075851819, 1258223430425543
M, P = 1276685852889135, 47717057359853137
ok_all = True
def check(name, cond, detail=''):
    """Print one [PASS]/[FAIL] line and fold the result into the overall verdict (ok_all)."""
    global ok_all
    ok_all &= bool(cond)
    print(f"[{'PASS' if cond else 'FAIL'}] {name}{(': ' + detail) if detail else ''}")

# 1. Lucy: independent of all sieving code. combine() reconstructs S(p) from the 8 residues by CRT and
#    reports the bound and mod-2^64 consistency checks.
F = f'data/lucy_hit_{P}.txt'
if not os.path.exists(F):
    print(f"missing {F} (Lucy not finished / not copied yet)"); sys.exit(1)
res = combine(open(F).read().splitlines())
pi, S, okb, okw, n = res[P]
pim1 = res[P - 1][0]
check("Lucy: CRT consistency (8 moduli, bound, mod 2^64 cross-check)", okb and okw and n == 8)
check("Lucy: pi(p) equals claimed m", pi == M, f"pi(p)={pi}")
check("Lucy: p is prime (pi(p) - pi(p-1) = 1)", pi - pim1 == 1, f"pi(p-1)={pim1}")
check("Lucy: m divides S(p)", S % M == 0, f"S(p) mod m = {S % M}")

# 2. production hit list (studio stage A); the local stretch (a19, 47679208766178859] had no hits
prod = 'run/studio_A_hits.txt'
if os.path.exists(prod):
    hits = [tuple(map(int, l.split())) for l in open(prod) if l.strip()]
    check("production: first hit above a(19) is (m, p)", hits and min(hits) == (M, P), str(hits[:3]))

# 3. independent re-scan: every divisibility test of (a(19), p] redone with CPU arithmetic; its exact
#    final state must equal Lucy's at p (all 512 bits of S), and it must report exactly one hit.
st = dict(l.split() for l in open('run/verify/state.txt') if l.strip())
check("re-scan: reached x = p", int(st['x']) == P, st['x'])
check("re-scan: final m equals Lucy pi(p)", int(st['m']) == pi, st['m'])
check("re-scan: final exact S equals Lucy S(p) (all 512 bits)", int(st['S'], 16) == S)
vh = [tuple(map(int, l.split())) for l in open('run/verify/hits.txt')] if os.path.exists('run/verify/hits.txt') else []
check("re-scan: exactly one hit in (a(19), p], and it is (m, p)", vh == [(M, P)], str(vh))
print()
print("VERDICT:", f"a(20) = {P} (A125826: a(20) = {M})" if ok_all else "NOT CONFIRMED")
