#!/usr/bin/env python3
"""
Local extender and verifier for OEIS A400935 (and A116294).

A400935: Numbers whose digits are concatenations of two consecutive numbers
         (a and a+1) and products of two other consecutive numbers (b*(b+1)).
A116294: Numbers b such that b*(b+1) is the concatenation of a and a+1.
Relation: A400935(n) = A116294(n) * (A116294(n) + 1).

Mathematical formulation:
If a+1 has d decimal digits (10^(d-1) <= a+1 < 10^d, with a >= 1), then
concatenating a and a+1 gives
    N = a * 10^d + (a + 1) = a * (10^d + 1) + 1.
Setting N = b*(b+1) yields
    b^2 + b - 1 = a * (10^d + 1)  <=>  (2b + 1)^2 == 5 (mod 10^d + 1).

Since 10^d + 1 is odd and not divisible by 5, solutions exist iff every prime
p | (10^d + 1) satisfies (5/p) = +1, i.e., p == 1 or 4 (mod 5).
Every valid b satisfies 1 <= b <= 10^d - 2 < 10^d + 1, so each valid solution
corresponds uniquely to a root mod (10^d + 1), and the intervals of N for
distinct d are strictly disjoint and increasing in d.

Optimizations used:
1. Cyclotomic decomposition: for d = 2^k * m (m odd),
       10^d + 1 = prod_{r | m} Phi_{2^(k+1) * r}(10).
2. Early rejection:
   - Check smaller divisors r | m first; a single bad prime p == 2, 3 (mod 5)
     eliminates d and all odd multiples of d with the same 2-adic valuation.
   - Trial-divide up to 2*10^6 before invoking full factorization.
3. Aurifeuillean factorization: for n == 20 (mod 40), Phi_n(10) divides
   Phi_20(10^m) = (P - Q)(P + Q), splitting Phi_n(10) algebraically in half.
4. Parallel PARI/GP factoring with APR-CL/ECPP deterministic primality proof
   (isprime) and a persistent verifiable JSON factorization cache.
5. Independent exact verification in Python: checks prod(p^e) == 10^d + 1,
   b*(b+1) == a*10^d + (a+1), and str(N) == f"{a}{a+1}".
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import math
import os
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

# Allow converting large integers to decimal strings (e.g. d > 2000).
sys.set_int_max_str_digits(100_000)

DEFAULT_CACHE_PATH = Path(__file__).resolve().parent / "factor_cache.json"


# ---------------------------------------------------------------------------
# Number-theoretic helpers (pure Python, arbitrary precision)
# ---------------------------------------------------------------------------

def odd_divisors(m: int) -> list[int]:
    """Return sorted positive divisors of m."""
    divs = []
    r = 1
    while r * r <= m:
        if m % r == 0:
            divs.append(r)
            if r * r != m:
                divs.append(m // r)
        r += 1
    divs.sort()
    return divs


def cyclotomic_indices_for_d(d: int) -> list[int]:
    """
    For d = 2^k * m (m odd), return [2^(k+1) * r for r in divisors(m)]
    sorted ascending, so smaller cyclotomic factors are checked first.
    """
    k = (d & -d).bit_length() - 1
    m = d >> k
    scale = 1 << (k + 1)
    return [scale * r for r in odd_divisors(m)]


def tonelli_shanks(n: int, p: int) -> int:
    """Return r with r^2 == n (mod p) for odd prime p with (n/p) = 1."""
    n %= p
    if n == 0:
        return 0
    if p % 4 == 3:
        r = pow(n, (p + 1) // 4, p)
        assert (r * r - n) % p == 0
        return r
    # Write p - 1 = q * 2^s with q odd
    q = p - 1
    s = 0
    while (q & 1) == 0:
        q >>= 1
        s += 1
    # Find quadratic non-residue z
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(n, q, p)
    r = pow(n, (q + 1) // 2, p)
    while t != 1:
        # Find least i (0 < i < m) with t^(2^i) == 1 (mod p)
        i = 1
        t2i = (t * t) % p
        while t2i != 1:
            t2i = (t2i * t2i) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    assert (r * r - n) % p == 0
    return r


def sqrt_mod_prime_power(n: int, p: int, e: int) -> int:
    """Return r with r^2 == n (mod p^e) for odd prime p not dividing n."""
    r = tonelli_shanks(n, p)
    if e == 1:
        return r
    # Hensel lifting (quadratic doubling)
    cur_e = 1
    mod = p
    while cur_e < e:
        next_e = min(e, cur_e * 2)
        next_mod = p ** next_e
        inv_2r = pow(2 * r, -1, next_mod)
        r = (r - (r * r - n) * inv_2r) % next_mod
        cur_e = next_e
        mod = next_mod
    assert (r * r - n) % (p ** e) == 0
    return r


def roots_b2_plus_b_minus_1(M: int, prime_powers: list[tuple[int, int]]) -> list[int]:
    """
    Enumerate all solutions b in [0, M - 1] to b^2 + b - 1 == 0 (mod M),
    given the complete prime-power factorization of odd M with all p == +-1 (mod 5).
    """
    # Compute the two roots mod each q_i = p_i^e_i and CRT basis weights.
    terms_u: list[int] = []
    terms_v: list[int] = []
    for p, e in prime_powers:
        q = p ** e
        r = sqrt_mod_prime_power(5, p, e)
        inv2 = (q + 1) // 2  # q is odd
        b0 = ((r - 1) * inv2) % q
        b1 = ((-r - 1) * inv2) % q
        assert b0 != b1
        assert (b0 * b0 + b0 - 1) % q == 0
        assert (b1 * b1 + b1 - 1) % q == 0

        Mi = M // q
        ci = (Mi * pow(Mi, -1, q)) % M
        terms_u.append((b0 * ci) % M)
        terms_v.append((b1 * ci) % M)

    # Combine 2^omega roots via iterative doubling
    roots = [0]
    for u, v in zip(terms_u, terms_v):
        next_roots = [(x + u) % M for x in roots]
        next_roots.extend((x + v) % M for x in roots)
        roots = next_roots

    return roots


# ---------------------------------------------------------------------------
# PARI/GP interface for cyclotomic factoring & primality proving
# ---------------------------------------------------------------------------

GP_QUICK_FILTER_TEMPLATE = r"""
has_bad(p) = (p % 5 == 2 || p % 5 == 3);
aurifeuillean_split(n, v) = {
  if(n % 40 != 20, return([v]));
  my(m = n / 20);
  my(x = 10^m, y = 10^((m + 1) / 2));
  my(P = x^4 + 5*x^3 + 7*x^2 + 5*x + 1);
  my(Q = y * (x^3 + 2*x^2 + 2*x + 1));
  my(g1 = gcd(v, P - Q));
  my(g2 = v / g1);
  my(out = List());
  if(g1 > 1, listput(out, g1));
  if(g2 > 1, listput(out, g2));
  return(Vec(out));
};
quick_check(n, lim) = {
  my(v = polcyclo(n, 10));
  my(pieces = aurifeuillean_split(n, v));
  my(good_primes = List(), composites = List());
  for(k = 1, #pieces,
    my(w = pieces[k]);
    my(f = factor(w, lim));
    for(i = 1, matsize(f)[1],
      my(p = f[i, 1], e = f[i, 2]);
      if(i < matsize(f)[1] || ispseudoprime(p),
        if(has_bad(p),
          if(isprime(p), printf("BAD %d %d\n", n, p); return());
        );
        if(!isprime(p),
          listput(composites, [p, e]);
        ,
          listput(good_primes, [p, e]);
        );
      ,
        listput(composites, [p, e]);
      );
    );
  );
  if(#composites == 0,
    printf("GOOD %d", n);
    for(i = 1, #good_primes,
      printf(" %d^%d", good_primes[i][1], good_primes[i][2]);
    );
    printf("\n");
  ,
    my(maxd = 0);
    for(i = 1, #composites, maxd = max(maxd, #digits(composites[i][1])));
    printf("NEED %d %d\n", n, maxd);
  );
};
"""

GP_FULL_FACTOR_TEMPLATE = r"""
has_bad(p) = (p % 5 == 2 || p % 5 == 3);
aurifeuillean_split(n, v) = {
  if(n % 40 != 20, return([v]));
  my(m = n / 20);
  my(x = 10^m, y = 10^((m + 1) / 2));
  my(P = x^4 + 5*x^3 + 7*x^2 + 5*x + 1);
  my(Q = y * (x^3 + 2*x^2 + 2*x + 1));
  my(g1 = gcd(v, P - Q));
  my(g2 = v / g1);
  my(out = List());
  if(g1 > 1, listput(out, g1));
  if(g2 > 1, listput(out, g2));
  return(Vec(out));
};
\\ Process one factoring stage (factorint with given flag, or factor(c, lim) when flag < 0).
\\ Returns [bad_witness, good_list, rem_list].
run_stage(items, flag, lim) = {
  my(goods = List(), rems = List());
  for(k = 1, #items,
    my(c = items[k][1], ce = items[k][2]);
    my(f = if(flag < 0, factor(c, lim), factorint(c, flag)));
    for(i = 1, matsize(f)[1],
      my(p = f[i, 1], e = f[i, 2] * ce);
      if(ispseudoprime(p),
        if(has_bad(p) && isprime(p),
          return([p, Vec(goods), Vec(rems)]);
        );
        if(isprime(p),
          listput(goods, [p, e]);
        ,
          listput(rems, [p, e]);
        );
      ,
        listput(rems, [p, e]);
      );
    );
  );
  return([0, Vec(goods), Vec(rems)]);
};
full_check(n, lim) = {
  my(v = polcyclo(n, 10));
  my(pieces = aurifeuillean_split(n, v));
  my(rem = vector(#pieces, i, [pieces[i], 1]));
  rem = vecsort(rem, 1);
  my(all_factors = List());

  \\ Stage 1: fast trial division up to lim
  \\ Stage 2: Pollard-Rho + SQUFOF + first-stage ECM (flag=9: no MPQS, no final ECM)
  \\ Stage 3: full ECM without MPQS (flag=1)
  \\ Stage 4: full factor() including MPQS (flag=0)
  my(stages = [-1, 9, 1, 0]);
  for(s = 1, #stages,
    if(#rem == 0, break);
    rem = vecsort(rem, 1);
    my(res = run_stage(rem, stages[s], lim));
    if(res[1] != 0,
      printf("BAD %d %d\n", n, res[1]);
      return();
    );
    for(i = 1, #res[2], listput(all_factors, res[2][i]));
    rem = res[3];
  );
  if(#rem != 0, error("Unfactored composite remained after full factor()"));
  printf("GOOD %d", n);
  for(i = 1, #all_factors,
    printf(" %d^%d", all_factors[i][1], all_factors[i][2]);
  );
  printf("\n");
};
"""


def run_gp(script: str, parisizemax: str = "2G", timeout: float | None = None) -> str:
    """Execute a GP script and return stdout."""
    proc = subprocess.run(
        ["gp", "-q", "-f", "-D", f"parisizemax={parisizemax}"],
        input=script,
        text=True,
        capture_output=True,
        timeout=timeout,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"PARI/GP failed (exit {proc.returncode}):\n{proc.stderr}\n{proc.stdout}")
    return proc.stdout


def parse_gp_result_line(line: str) -> tuple[str, int, object]:
    """Parse one output line from quick_check or full_check."""
    parts = line.strip().split()
    kind = parts[0]
    n = int(parts[1])
    if kind == "BAD":
        return ("bad", n, int(parts[2]))
    if kind == "GOOD":
        exps: dict[int, int] = defaultdict(int)
        for tok in parts[2:]:
            p_s, e_s = tok.split("^")
            exps[int(p_s)] += int(e_s)
        factors = sorted(exps.items())
        return ("good", n, factors)
    if kind == "NEED":
        return ("need", n, int(parts[2]))
    raise ValueError(f"Unexpected GP output line: {line!r}")


def gp_quick_batch(ns: list[int], trial_limit: int = 2_000_000) -> dict[int, tuple[str, object]]:
    """Run fast trial-division + Aurifeuillean check on a batch of cyclotomic indices."""
    if not ns:
        return {}
    calls = "\n".join(f"quick_check({n}, {trial_limit});" for n in ns)
    script = GP_QUICK_FILTER_TEMPLATE + "\n{\n" + calls + "\n}\nquit\n"
    out = run_gp(script)
    results: dict[int, tuple[str, object]] = {}
    for line in out.splitlines():
        line = line.strip()
        if not line:
            continue
        kind, n, payload = parse_gp_result_line(line)
        results[n] = (kind, payload)
    return results


def gp_full_single(n: int, trial_limit: int = 2_000_000, parisizemax: str = "2G") -> tuple[int, str, object, float]:
    """Run full proved factorization on a single cyclotomic index n."""
    t0 = time.perf_counter()
    script = GP_FULL_FACTOR_TEMPLATE + f"\nfull_check({n}, {trial_limit});\nquit\n"
    out = run_gp(script, parisizemax=parisizemax)
    dt = time.perf_counter() - t0
    for line in out.splitlines():
        line = line.strip()
        if not line:
            continue
        kind, parsed_n, payload = parse_gp_result_line(line)
        assert parsed_n == n
        return (n, kind, payload, dt)
    raise RuntimeError(f"No output from PARI/GP for Phi_{n}(10): {out!r}")


# ---------------------------------------------------------------------------
# Persistent verifiable factorization cache
# ---------------------------------------------------------------------------

def load_cache(path: Path) -> dict[int, dict]:
    if not path.exists():
        return {}
    raw = json.loads(path.read_text(encoding="utf-8"))
    return {int(k): v for k, v in raw.items()}


def save_cache(path: Path, cache: dict[int, dict]) -> None:
    tmp = path.with_suffix(".json.tmp")
    ordered = {str(k): cache[k] for k in sorted(cache)}
    tmp.write_text(json.dumps(ordered, indent=2) + "\n", encoding="utf-8")
    tmp.replace(path)


def store_cache_entry(cache: dict[int, dict], n: int, kind: str, payload: object) -> None:
    if kind == "bad":
        cache[n] = {"status": "bad", "witness": str(payload)}
    elif kind == "good":
        factors = payload  # list[tuple[int, int]]
        cache[n] = {"status": "good", "factors": [[str(p), e] for p, e in factors]}
    else:
        raise ValueError(f"Cannot cache status {kind!r}")


# ---------------------------------------------------------------------------
# Solving a single digit length d and verifying every term
# ---------------------------------------------------------------------------

def solve_for_d(d: int, cache: dict[int, dict]) -> list[tuple[int, int, int]]:
    """
    Return sorted list of (N, b, a) for all solutions where a+1 has d digits.
    Returns [] if any cyclotomic factor of 10^d + 1 has a prime == 2, 3 (mod 5).
    """
    indices = cyclotomic_indices_for_d(d)
    exps: dict[int, int] = defaultdict(int)
    for n in indices:
        entry = cache[n]
        if entry["status"] == "bad":
            return []
        for p_s, e in entry["factors"]:
            p = int(p_s)
            assert p % 5 in (1, 4), f"Unexpected prime mod 5: {p}"
            exps[p] += int(e)

    M = 10 ** d + 1
    prime_powers = sorted(exps.items())

    # Exact factorization verification: prod(p^e) == 10^d + 1
    prod = 1
    for p, e in prime_powers:
        prod *= p ** e
    assert prod == M, f"Factorization mismatch for d={d}: product != 10^{d} + 1"

    roots = roots_b2_plus_b_minus_1(M, prime_powers)
    assert len(roots) == (1 << len(prime_powers))

    a_min = 1 if d == 1 else (10 ** (d - 1) - 1)
    a_max = 10 ** d - 2
    ten_d = 10 ** d

    valid: list[tuple[int, int, int]] = []
    for b in roots:
        if b <= 0:
            continue
        num = b * b + b - 1
        a, rem = divmod(num, M)
        assert rem == 0, f"Root verification failed for d={d}, b={b}"
        if a_min <= a <= a_max:
            N = b * (b + 1)
            # Independent algebraic + decimal concatenation verification
            assert N == a * ten_d + (a + 1), f"Algebraic mismatch for d={d}, b={b}"
            assert str(N) == f"{a}{a + 1}", f"Concatenation mismatch for d={d}, b={b}"
            valid.append((N, b, a))

    valid.sort(key=lambda t: t[0])
    # Verify strict ordering in b matches N
    for i in range(1, len(valid)):
        assert valid[i - 1][0] < valid[i][0]
        assert valid[i - 1][1] < valid[i][1]
    return valid


# ---------------------------------------------------------------------------
# High-level orchestration
# ---------------------------------------------------------------------------

def ensure_factors_up_to(
    max_d: int,
    cache: dict[int, dict],
    cache_path: Path,
    workers: int,
    trial_limit: int,
    parisizemax: str,
    verbose: bool = True,
) -> None:
    """
    Ensure every cyclotomic factor needed to decide d = 1..max_d is resolved
    in `cache`, skipping any Phi_{2d}(10) already eliminated by a proper divisor.
    """
    # Step 1: Collect uncached indices only for d not already eliminated by a
    # cached bad divisor, so repeat runs do zero redundant trial division.
    needed_all: set[int] = set()
    for d in range(1, max_d + 1):
        idxs = cyclotomic_indices_for_d(d)
        if any(n in cache and cache[n]["status"] == "bad" for n in idxs):
            continue
        for n in idxs:
            if n not in cache:
                needed_all.add(n)

    if needed_all:
        if verbose:
            print(f"[phase 1] Fast trial-division & Aurifeuillean pass on {len(needed_all)} uncached Phi_n(10)...")
        t0 = time.perf_counter()
        quick = gp_quick_batch(sorted(needed_all), trial_limit=trial_limit)
        resolved = 0
        for n, (kind, payload) in quick.items():
            if kind in ("bad", "good"):
                store_cache_entry(cache, n, kind, payload)
                resolved += 1
        if resolved:
            save_cache(cache_path, cache)
        if verbose:
            print(
                f"[phase 1] Resolved {resolved}/{len(needed_all)} instantly "
                f"in {time.perf_counter() - t0:.2f}s."
            )
    else:
        quick = {}

    # Step 2: Determine which still-unresolved indices are actually reachable
    # (i.e., needed by some d <= max_d that has NO bad divisor already).
    # We proceed in increasing order of composite cofactor size / n,
    # re-pruning whenever a new bad divisor is found.
    while True:
        reachable: dict[int, int] = {}
        for d in range(1, max_d + 1):
            idxs = cyclotomic_indices_for_d(d)
            if any(n in cache and cache[n]["status"] == "bad" for n in idxs):
                continue
            for n in idxs:
                if n not in cache:
                    est_digits = quick[n][1] if (n in quick and quick[n][0] == "need") else n
                    if n not in reachable or est_digits < reachable[n]:
                        reachable[n] = est_digits

        if not reachable:
            break

        # Order by estimated cofactor digit size (easiest first)
        todo = sorted(reachable.keys(), key=lambda n: (reachable[n], n))
        if verbose:
            preview = ", ".join(f"Phi_{n} (~{reachable[n]}d)" for n in todo[:10])
            more = f" ... (+{len(todo) - 10} more)" if len(todo) > 10 else ""
            print(f"[phase 2] Factoring {len(todo)} remaining cyclotomic factors with {workers} worker(s): {preview}{more}")

        # Factor in parallel; save cache after each completion.
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
            fut_map = {
                pool.submit(gp_full_single, n, trial_limit, parisizemax): n
                for n in todo
            }
            for fut in concurrent.futures.as_completed(fut_map):
                n, kind, payload, dt = fut.result()
                store_cache_entry(cache, n, kind, payload)
                save_cache(cache_path, cache)
                if verbose:
                    if kind == "bad":
                        print(f"  [done] Phi_{n}(10): BAD (witness p={payload}) in {dt:.2f}s")
                    else:
                        nprimes = len(payload)
                        print(f"  [done] Phi_{n}(10): GOOD ({nprimes} prime(s)) in {dt:.2f}s")
        # Loop again in case any newly discovered BAD factor pruned further work
        break


def write_bfile(path: Path, values: list[int], limit: int | None = None) -> int:
    """Write standard OEIS b-file ('n a(n)') starting at offset 1."""
    count = len(values) if limit is None else min(len(values), limit)
    with path.open("w", encoding="utf-8") as f:
        for i in range(count):
            f.write(f"{i + 1} {values[i]}\n")
    return count


def verify_against_file(label: str, computed: list[int], ref_path: Path) -> None:
    """Compare computed terms against an OEIS b-file."""
    ref_terms: list[tuple[int, int]] = []
    for line in ref_path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        idx_s, val_s = line.split()[:2]
        ref_terms.append((int(idx_s), int(val_s)))

    checked = 0
    for idx, val in ref_terms:
        if idx > len(computed):
            break
        if computed[idx - 1] != val:
            raise AssertionError(
                f"{label} mismatch at n={idx}: computed={computed[idx - 1]} vs reference={val}"
            )
        checked += 1
    print(f"[verify] {label}: ALL {checked}/{len(ref_terms)} reference terms match 100%!")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Compute and extend OEIS A400935 (and A116294) locally with proved completeness."
    )
    parser.add_argument(
        "--max-d",
        type=int,
        default=90,
        help="Maximum digit length d of (a+1) to exhaustively solve (default: 90; ~3,700 terms in <10s).",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=min(8, os.cpu_count() or 1),
        help="Number of parallel PARI/GP factoring workers (default: min(8, cpu_count)).",
    )
    parser.add_argument(
        "--trial-limit",
        type=int,
        default=2_000_000,
        help="Trial division bound in PARI/GP before full factoring (default: 2000000).",
    )
    parser.add_argument(
        "--parisizemax",
        type=str,
        default="2G",
        help="PARI/GP parisizemax setting per worker (default: 2G).",
    )
    parser.add_argument(
        "--cache",
        type=Path,
        default=DEFAULT_CACHE_PATH,
        help=f"Path to persistent factorization cache JSON (default: {DEFAULT_CACHE_PATH.name}).",
    )
    parser.add_argument(
        "--out-a400935",
        type=Path,
        default=Path("b400935.txt"),
        help="Output OEIS b-file path for A400935 (default: b400935.txt).",
    )
    parser.add_argument(
        "--out-a116294",
        type=Path,
        default=Path("b116294.txt"),
        help="Output OEIS b-file path for A116294 (default: b116294.txt).",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Optional cap on number of terms written to b-files (default: write all found).",
    )
    parser.add_argument(
        "--verify-a400935",
        type=Path,
        default=None,
        help="Optional reference b400935.txt file to verify computed terms against.",
    )
    parser.add_argument(
        "--verify-a116294",
        type=Path,
        default=None,
        help="Optional reference b116294.txt file to verify computed terms against.",
    )
    parser.add_argument(
        "--quiet",
        action="store_true",
        help="Suppress per-d progress output.",
    )
    args = parser.parse_args()

    if shutil.which("gp") is None:
        print("Error: PARI/GP ('gp') not found on PATH. Install with e.g. 'brew install pari'.", file=sys.stderr)
        return 1

    t_start = time.perf_counter()
    cache = load_cache(args.cache)

    ensure_factors_up_to(
        max_d=args.max_d,
        cache=cache,
        cache_path=args.cache,
        workers=max(1, args.workers),
        trial_limit=args.trial_limit,
        parisizemax=args.parisizemax,
        verbose=not args.quiet,
    )

    all_N: list[int] = []
    all_b: list[int] = []
    surviving_d: list[tuple[int, int]] = []

    t_solve = time.perf_counter()
    for d in range(1, args.max_d + 1):
        sols = solve_for_d(d, cache)
        if sols:
            # Verify strict monotonicity across consecutive d
            if all_N:
                assert all_N[-1] < sols[0][0], f"Ordering violation between d<{d} and d={d}"
            for N, b, _a in sols:
                all_N.append(N)
                all_b.append(b)
            surviving_d.append((d, len(sols)))
            if not args.quiet:
                print(f"  d={d:3d}: {len(sols):5d} term(s)  (cumulative: {len(all_N):5d})")

    solve_dt = time.perf_counter() - t_solve
    total_dt = time.perf_counter() - t_start

    print(
        f"\n[summary] Exhaustively solved d = 1..{args.max_d}: "
        f"{len(all_N)} terms across {len(surviving_d)} active digit lengths "
        f"(CRT+verify: {solve_dt:.2f}s, total: {total_dt:.2f}s)."
    )

    # Built-in sanity check against the 19 published OEIS A400935 terms
    published_a400935 = [
        12, 56, 6162, 6547965480, 8428984290, 106609106610, 225649225650,
        275599275600, 453589453590, 18695051869506, 22725552272556,
        27382912738292, 32219513221952, 16678330211667833022,
        24750627492475062750, 25250622492525062250, 35000107393500010740,
        90325265119032526512, 92255072119225507212,
    ]
    n_check = min(len(all_N), len(published_a400935))
    assert all_N[:n_check] == published_a400935[:n_check], "Mismatch against published OEIS A400935 terms!"
    print(f"[verify] Built-in check: ALL {n_check}/19 published OEIS A400935 terms match 100%!")

    if args.verify_a400935 is not None:
        verify_against_file("A400935", all_N, args.verify_a400935)
    if args.verify_a116294 is not None:
        verify_against_file("A116294", all_b, args.verify_a116294)

    if args.out_a400935 is not None:
        n_written = write_bfile(args.out_a400935, all_N, limit=args.limit)
        print(f"[output] Wrote {n_written} terms to {args.out_a400935}")
    if args.out_a116294 is not None:
        n_written = write_bfile(args.out_a116294, all_b, limit=args.limit)
        print(f"[output] Wrote {n_written} terms to {args.out_a116294}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
