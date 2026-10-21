#!/usr/bin/env python3
"""crt.py -- turn lucy7 output into exact values of pi(x) and S7(x) = sum_{p<=x} p^7.

lucy7 prints one line per task:
    RES <x> <task> <modulus> <value>   # <seconds>
with task 'c' (exact prime count, modulus 0), 'w' (S7 mod 2^64, modulus 1) and '0'..'7'
(S7 mod the eight largest primes below 2^62). This module reconstructs S7(x) from the residues mod
the eight primes by the Chinese Remainder Theorem (product ~2^496, comfortably above S7 < 2^460 for
x < 2.5e18). It then runs two independent consistency checks:
  * bound_ok     : the reconstruction is < x^8. A wrong residue gives an essentially random number
                   below the modulus product (~2^496), so this catches ~45 bits' worth of errors.
  * mod2^64_ok   : the reconstruction mod 2^64 equals the separately computed 'w' task.
Both must be True before a state is trusted.

Usage (command line):  python3 src/crt.py lucy_output.txt   (or read stdin)
prints, for every x found:  x=.. pi=.. moduli=.. bound_ok=.. mod2^64_ok=..,  S7=<dec>,  S7hex=<hex>,
and "S7 mod pi" (0 when x is itself a term of A232865).
Used as a module by run/confirm_a20.py: combine(lines) -> {x: (pi, S, bound_ok, mod64_ok, n_moduli)}.
"""
import sys, math
def crt(res):
    """Chinese remaindering.
    Input : res = [(q_i, a_i)] with pairwise coprime moduli q_i (here distinct primes) and residues a_i.
    Output: (X, M) with M = prod q_i and 0 <= X < M, X == a_i (mod q_i) for all i.
    Method: incremental (Garner-style): X <- X + M * ((a - X) * M^-1 mod q), M <- M*q.
    Failure: pow(M, -1, q) raises ValueError if the moduli are not coprime. An empty list gives (0, 1)."""
    M=1; X=0
    for q,a in res:
        # X' = X mod M, = a mod q
        t=((a-X)*pow(M,-1,q))%q
        X+=M*t; M*=q
    return X,M
def combine(lines):
    """Parse lucy7 RES lines (other lines are ignored) and reconstruct, for every x present:
        pi       : exact prime count from task 'c' (None if that task is missing)
        S        : S7(x) from all numeric tasks by CRT (0 if there are none)
        ok_bound : S < x^8 (a crude upper bound; S7(x) is about x^8 / (8 ln x))
        ok_w     : S mod 2^64 equals task 'w' (True if 'w' is missing)
        n        : number of moduli used (must be 8 for a full-precision result)
    Returns {x: (pi, S, ok_bound, ok_w, n)}. Later lines for the same (x, task) overwrite earlier ones."""
    out={}
    for L in lines:
        if not L.startswith('RES'): continue
        f=L.split()
        x=int(f[1]); task=f[2]; mod=int(f[3]); val=int(f[4])
        out.setdefault(x,{})[task]=(mod,val)
    results={}
    for x,d in out.items():
        pi=d['c'][1] if 'c' in d else None
        res=[(m,v) for t,(m,v) in d.items() if t not in ('c','w')]
        S,M=crt(res)
        bound = x**8  # crude upper bound on sum_{p<=x} p^7
        ok_bound = S < bound
        ok_w = ('w' not in d) or (S % 2**64 == d['w'][1])
        results[x]=(pi,S,ok_bound,ok_w,len(res))
    return results
if __name__=='__main__':
    # Command-line use: read the file named in argv[1] (or stdin) and print one block per x.
    lines=open(sys.argv[1]).read().splitlines() if len(sys.argv)>1 else sys.stdin.read().splitlines()
    for x,(pi,S,okb,okw,n) in sorted(combine(lines).items()):
        print(f"x={x} pi={pi} moduli={n} bound_ok={okb} mod2^64_ok={okw}")
        print(f"S7={S}")
        print(f"S7hex={S:x}")
        if pi: print(f"S7 mod pi = {S%pi}")
