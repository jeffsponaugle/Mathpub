# powgap

Search for chains of primes whose gaps are successive powers of two:

```
p,  p+2,  p+6,  p+14,  p+30,  p+62,  p+126,  p+254, ...
```

The gap sequence is 2, 4, 8, 16, 32, ..., so the k-th member sits at offset
`2^(k+1) - 2` from the starting prime `p`. This repository holds `powgap`
(the multithreaded searcher), `powcheck` (an independent single-chain
verifier), and the analysis that located new terms of OEIS
[A090807](https://oeis.org/A090807) — including a(9), found with this
program and now published.

## The problem

Call a *doubling-gap chain of length n* a sequence of n primes

```
p,  p + 2,  p + 6,  p + 14,  ...,  p + 2^n - 2
```

whose successive gaps are exactly 2¹, 2², ..., 2^(n−1). Two variants matter:

- **Pattern chains**: the n members are prime; other primes may fall in
  between. These follow a Hardy–Littlewood law — about `S_n / ln^n x` of
  the integers near x start one.
- **Consecutive-prime chains**: additionally, *no other prime* falls
  strictly between any two members. This is what OEIS
  [A090807](https://oeis.org/A090807) catalogues ("First prime in the
  earliest chain of n consecutive primes with gaps 2^1, 2^2, ...,
  2^(n-1)"), and what `powgap -c` searches.
  [A079014](https://oeis.org/A079014) is the same sequence under different
  indexing.

The consecutiveness requirement is what makes the sequence brutally hard:
each new term adds a gap twice as wide as the last, which must contain *no*
prime, an event whose probability decays like `exp(-gap/ln x)`. The terms
therefore grow super-geometrically — each is three to six orders of
magnitude beyond its predecessor — and A090807 is tagged `hard, more`.

## The technique

A naive search would primality-test every odd number. powgap layers three
filters, each far cheaper per candidate than the next:

**1. Wheel of admissible residues.** For a small prime `q`, the chain
survives mod `q` only if `p` avoids the residues `-offset mod q` for every
offset in the pattern. The offsets `2^(k+1) - 2 = 2(2^k - 1)` take at most
`ord_q(2)` distinct values mod `q` (the multiplicative order of 2), so even
long patterns forbid few residues and the pattern is admissible for every
length — but the allowed fraction is tiny: 1 residue of 2 survives mod 2,
1 of 3 mod 3, 1 of 5 mod 5 (once the length is at least 4), and so on.
powgap multiplies small primes into a wheel modulus `W` (by default at most
8192 surviving residues; see `--wheel`) and only ever looks at numbers
congruent to a surviving residue mod `W`. For the length-10 pattern the
wheel alone passes 1 integer in ~10,000.

**2. Constellation sieve.** Wheel survivors are indexed as
`c = base + RES[i] + W·j`. For every sieving prime `q` up to `--bound`
(beyond the wheel primes), the `j` for which *some* chain member is
divisible by `q` form a handful of arithmetic progressions mod `q` — at
most `ord_q(2)` distinct ones, because the offsets collapse mod `q`. Those
bits are marked in a per-residue-class bitmap. Two precomputed tables
(`W⁻¹ mod q` and `RES[i]·W⁻¹ mod q`) reduce each (residue, prime) pair's
starting position to a single subtraction, and rows are sieved as the
outer loop so each stays hot in cache.

**3. Verification.** Whatever survives is checked member by member with a
deterministic 7-base Miller–Rabin test — a proof, not a probability, for
every n < 2⁶⁴. Chains are extended to their true full length (not just to
`--len`), and in `-c` mode every in-gap odd number is tested to measure the
consecutive-prime prefix.

The range is cut into blocks of `W × JLEN` integers handed to worker
threads via an atomic counter; output is reassembled in ascending order
regardless of which thread finishes first, and statistics are counted at
emit time so a checkpoint (`-C`) always agrees exactly with the output
produced so far — interrupted runs resume without duplicating or losing
chains. Numbers below the sieve bound are handled by brute force, since a
chain member there could equal a sieving prime. The startup header prints
a Hardy–Littlewood estimate (singular series × ∫ dx/ln^L x) of how many
chains to expect; it is usually within a factor of ~2.

Every function in [powgap.c](powgap.c) carries a header comment describing
its inputs, outputs, failure modes, and threading constraints.

## Solutions found

All published terms of A090807 have been confirmed by exhaustive search
with this program, and a(9) was discovered with it:

| n | a(n) | found by | verification command |
|---|---|---|---|
| 2 | 3 | J. L. Pe, 2004 | `./powgap -l 2 -c 1 100` |
| 3 | 5 | J. L. Pe, 2004 | `./powgap -l 3 -c 1 100` |
| 4 | 1,997 | J. L. Pe, 2004 | `./powgap -l 4 -c 1 3000` |
| 5 | 2,237 | J. L. Pe, 2004 | `./powgap -l 5 -c 1 10000` |
| 6 | 6,824,897 | J. L. Pe, 2004 | `./powgap -l 6 -c 1 7e6` |
| 7 | 1,356,705,137 | D. Johnson, 2013 | `./powgap -l 7 -c 1 1.4e9` |
| 8 | 3,637,803,390,827 | D. Johnson, 2013 | `./powgap -l 8 -c 1 3.65e12` (~25 s) |
| 9 | **14,014,732,040,120,297** | **this program** (J. Sponaugle, 2026) | `./powgap -l 9 -c -b 4096 3.6e12 1.5e16` (~32 min) |

Times are on an Apple M4 Max (14 cores). Each verification sweeps from the
bottom of the possible range, so it re-proves the term is the *earliest*.

**a(9)** is published in A090807 ("a(9) from Jeff Sponaugle, Aug 19 2026";
the same value extends A079014). The discovery sweep shows it is the only
chain of 9 consecutive primes in [a(8), 1.40148 × 10¹⁶] — and starting at
a(8) is rigorous, because a 9-chain's first 8 members form an 8-consecutive
chain, which cannot exist below a(8). The chain:

```
14014732040120297 +2 14014732040120299 +4 14014732040120303 +8 14014732040120311
+16 14014732040120327 +32 14014732040120359 +64 14014732040120423
+128 14014732040120551 +256 14014732040120807
```

The would-be 10th member, 14,014,732,040,121,319 (gap 512), is divisible
by 13.

**a(10)** is the open term. Sweeps with this program have so far
established **a(10) > 4.1 × 10¹⁸** (October 2026). The calibrated estimate
below puts its median near 10²², far beyond this program's 2⁶⁴ ceiling (the
chance it fits is roughly 1 in 3,000, and the remaining 64-bit range is a
few GPU- or CPU-days of sweeping). Going further needs 128-bit arithmetic —
mechanically straightforward, since only block setup and primality tests
touch numbers beyond 2⁶⁴ (deterministic Miller–Rabin with the first 13
prime bases stays exact to 3.3 × 10²⁴), and a measured Metal prototype of
the sieve kernel runs ~15× faster than the CPU on this machine's GPU — but
~10²² of range is of the order of a GPU-year even then.

## Building

```bash
gcc -O3 -march=native -o powgap powgap.c -lpthread -lm
gcc -O3 -march=native -o powcheck powcheck.c
```

```bash
clang -O3 -mcpu=native -o powgap powgap.c -lpthread -lm    # Apple silicon
clang -O3 -mcpu=native -o powcheck powcheck.c
```

No dependencies beyond pthreads and libm. Requires a compiler with
`__uint128_t` (gcc or clang on any 64-bit target).

## Usage

```
powgap [options] <start> <end>
```

`start` and `end` accept `K M B/G T P E` suffixes, decimals, scientific
notation, and digit separators: `250B`, `1.5T`, `3e15`, `1_000_000`.

```bash
# length >= 6 chains up to 100 billion
./powgap -l 6 0 100B
```

```bash
# long-running search with checkpointing; ctrl-c stops cleanly, rerunning resumes
./powgap -l 10 -c -b 2048 -C a10.ckpt 1.4e16 1e19
```

### Options

| option | meaning |
|---|---|
| `-l, --len N` | Minimum chain length to report (default 6, max 24). Chains longer than N are still reported at their full length. |
| `-t, --threads N` | Worker threads (default: all online CPUs). |
| `-c, --consecutive` | Require the members to be *consecutive* primes (the A090807 condition). Each report shows both the full length and the consecutive-prefix length. |
| `-b, --bound N` | Small-prime sieve bound (default: auto by `--len`). See *Performance* — long patterns want a much smaller bound than the default. |
| `-m, --mem N` | Sieve bitmap bytes per thread (default 4M). |
| `-w, --wheel N` | Maximum wheel residues (default 8192). Larger values fold more primes into the wheel: fewer candidates, more memory (see *Memory vs speed*). |
| `-C, --checkpoint F` | Save progress to `F` every 10 s; if `F` exists and matches the parameters, resume where it left off. |
| `--brute` | Naive mode: primality-test everything, no wheel or sieve. For validation. |
| `-q, --quiet` | Suppress the header and progress lines (final statistics still print). |
| `-h, --help` | Usage summary. |

Search results go to **stdout**; the header, progress line, and statistics
go to **stderr**, so `./powgap ... > chains.txt` keeps them separate.

### Progress, interruption, and statistics

While running, a status line on stderr updates once per second:

```
# 28/56 blocks  50.0%  14,748 chains  2s elapsed, ~2s left
```

Pressing **ctrl-c** (or sending SIGTERM) stops cleanly: workers finish
their current block, a checkpoint is saved if `-C` was given, and a
histogram of every chain length found prints:

```
# finished -- 42,760 chains found, 318,450 candidates confirmed, 12s elapsed
# chains by length:
#   len  6 : 38,753
#   len  7 : 3,691
#   len  8 : 295
#   len  9 : 21
```

With `-c` a second histogram of consecutive-prefix lengths is printed.
Exit codes: 0 = range completed, 130 = interrupted (resumable), 1 = error.

### Checkpointing details

The checkpoint is a small human-readable text file recording the search
parameters, the first number not yet searched, cumulative statistics, and
elapsed time. It is written atomically (temp file + rename) every 10
seconds and deleted when the range completes. Statistics are counted only
for blocks whose output has been emitted, so a resumed run's combined
output is byte-identical to an uninterrupted run — no duplicates, no gaps.
Resume points are absolute numbers, so you may resume with different `-t`,
`-b`, `-m`, or `-w` (even on a different machine); changing the range,
`--len`, or `-c` is rejected. The `resume` line in the file doubles as a
progress indicator for long detached runs.

## Predicting where the next term lies

The a(9) search was guided by an estimate calibrated from measured runs,
made *before* the term was found; it predicted a median first occurrence of
2 × 10¹⁶ with an 80% window of [4 × 10¹⁵, 7 × 10¹⁶], and a(9) turned up at
1.4 × 10¹⁶. The method, kept for the a(10)-and-beyond record:

**Density of pattern chains** follows `A_L / ln^L x`; calibrating `A₉`
from two windows four orders of magnitude apart agrees within 7%:

| window | length ≥ 9 chains | implied A₉ |
|---|---|---|
| `powgap -l 9 1e12 2e12` | 185 | 1943 |
| `powgap -l 9 1e16 1.005e16` | 726 | 1817 |

**The consecutiveness penalty** per gap of size g is modelled as
`exp(−α(g−2)/ln x)` and α measured from the fraction of chains that are
fully consecutive:

| chain length | top gap | consecutive fraction | implied α per gap |
|---|---|---|---|
| 6 | 32 | 22.2% (1804 / 8129 at 10¹²) | — |
| 7 | 64 | 2.38% (416 / 17464 at 10¹²) | 1.014 |
| 8 | 128 | 0.049% (16 / 32344 at ~10¹³) | 0.993 |

α sits flat at ≈ 1.0 for the largest measurable gaps, so it extrapolates
to the next gap with some confidence; as a cross-check, the model
retrodicts a(8) (predicted ~10–16 consecutive-8 chains in
[4 × 10¹², 4 × 10¹³]; measured 16). Integrating
`A_L/ln^L x · exp(−C/ln x)` until the expected count crosses the Poisson
thresholds gave the a(9) window above, and for a(10) (C ≈ 990 with the
512-gap included, A₁₀ ≈ 3300) gives a median near 10²² with an 80% window
of roughly [2 × 10²¹, 2.4 × 10²²].

## Performance

Measured on an Apple M4 Max (14 cores, defaults unless noted). Throughput
is interval width over wall time; it is nearly height-independent because
sieve cost per block is constant and only the rare survivors pay for
primality tests. Longer patterns are *faster* per integer — each extra
member tightens the wheel.

| search | interval width | time | throughput |
|---|---|---|---|
| `-l 6` near 10¹² | 100 × 10⁹ | 4 s | ~25 × 10⁹/s |
| `-l 6` near 10¹⁵–10¹⁸ | 10¹² | 12 s | ~83 × 10⁹/s |
| `-l 8` near 10¹² | 10¹² | 7 s | ~140 × 10⁹/s |
| `-l 9 -b 4096` near 10¹⁶ | 2 × 10¹³ | 3 s | ~6.7 × 10¹²/s |
| `-l 10 -b 2048` near 10¹⁷ | — | — | ~25 × 10¹²/s |

**Sieve bound**: the auto-bound is tuned for short patterns. For length 9+
the wheel is so dense that deep sieving costs more than the Miller–Rabin
tests it saves — `-b 2048`–`8192` runs 4–6× faster than the default, with
byte-identical output (a useful correctness check: every `-b` must agree).

**Memory vs speed**: the sieve's bit-marking runs at ~2 cycles per mark
(hardware-bound) and verification is a few percent of the run, so the one
lever that trades memory for speed is the wheel. Each prime folded in
shrinks the bitmap every sieve prime must process by the fraction of
residues it admits, while multiplying the residue count — for length 10,
prime 23 admits 13/23 (13× residues), 29 admits 19/29 (19×):

| setting | wheel | residues | bitmap/thread | measured gain (`-l 10`) |
|---|---|---|---|---|
| default | primes ≤ 19 | 972 | 4 MB | — |
| `-w 16K -m 16M` | ≤ 23 | 12,636 | 16 MB | ~15–20% |
| `-w 300K -m 64M` | ≤ 29 | 240,084 | 64 MB + 288 MB shared | none measured |

Gains fall short of the raw density reduction because per-(residue, prime)
overhead grows with the residue count. All settings produce identical
output and compatible checkpoints, so benchmark a short slice on the
target machine and switch mid-sweep freely.

**Memory use** is roughly `-m` bytes per thread plus the shared
`RES[i]·W⁻¹` table (printed in the header). Consult the header's
expected-chain estimate before committing to a large range.

## powcheck: verifying a result

`powcheck` is a standalone verifier: given a starting number, it walks the
pattern member by member, printing each value, its primality, the gap it
must satisfy, and any intervening primes that break consecutiveness, until
the chain ends.

```bash
./powcheck 1997
```

```
p = 1,997
   1:                  1,997                   prime
   2:                  1,999   gap   2 = 2^1   prime
   3:                  2,003   gap   4 = 2^2   prime
   4:                  2,011   gap   8 = 2^3   prime
   5:                  2,027   gap  16 = 2^4   prime   [intervening prime: 2,017]
   6:                  2,059   gap  32 = 2^5   composite (29 x 71) -- chain ends
  -> chain length 5 (consecutive-prime prefix 4)  [powgap: len 5 (consec 4)]
```

The summary matches powgap's own `len/consec` format, so the two are
directly comparable. Composite members show a small factor when trial
division to 10⁶ finds one. Numbers accept commas, underscores, and
suffixes, so powgap output pastes in verbatim; multiple arguments are
checked in one invocation. The exit code is nonzero only on a parse error.

## Notes and limits

- Maximum pattern length is 24 (`MAXLEN`); offsets then reach 2²⁵ − 2.
- `end` must stay below 2⁶⁴ minus the largest offset (~1.8446 × 10¹⁹).
- All arithmetic is exact 64-bit; primality is deterministic Miller–Rabin
  with the 7-base set valid for all n < 2⁶⁴ — no probabilistic results.
- `--consecutive` decides consecutiveness by testing every odd number in
  the gaps; it only runs on chains that already passed the length filter,
  so its cost is negligible.
- `--brute` exists to validate the sieve: `powgap -l 5 1 3e7 -q` and
  `powgap -l 5 1 3e7 -q --brute` produce identical output, as must every
  `-b`/`-w`/`-m`/`-t` combination.
