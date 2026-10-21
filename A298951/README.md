# A298951 and its CROSSREFS: Wieferich primes to bases 2–30

**Status (2026-10-20, 12:00):**
* Phase 1, [2×10¹⁴, 2⁵⁰ ≈ 1.126×10¹⁵]: complete on Oct 15. All 92,590 units are logged, and
  their 27,212,954,952,092 primes equal π(2⁵⁰ − 1) − π(2×10¹⁴ − 1). **No new Wieferich prime
  for any of the 18 bases**; the only hit is the known A306256 term 303632117562967.
* Verification of phase 1, part 1 (phase 3): **complete** on Oct 18 at 07:36. Every one of
  the 70,787 units computed by the GPUs was recomputed on the M5 Pro and the Studio (CPU
  float path), and **all 70,787 pairs of U lines are identical**: 0 disagreements
  (`verify_phase1.py`, read from the worker logs). The other 21,803 units were computed by
  CPUs. Part 2 (phase 4) reruns them on the Sparks, queued behind phase 2.
* Phase 2, [2⁵⁰, 10¹⁶], on both Sparks: **paused** on Oct 20 at 12:00, at the user's request,
  68.6% done (contiguous to 7.172×10¹⁵, prime counts verified to 7.154×10¹⁵). The workers
  are stopped and `runs/gq.txt.PAUSE` on each Spark keeps the coordinator from restarting
  them. Their queues, phase 2 and the rechecks 4 and 6, are intact. To resume:
  `ssh jbs@10.1.30.36 rm A298951/runs/gq.txt.PAUSE` (and .37). The coordinator restarts the
  workers within a poll, and they continue from their logs. About 50 h of work is left.
* Phase 5, the backfill [0, 2×10¹⁴] on the M5 Pro and the Studio: **complete** on Oct 19 at
  04:56. All 20,000 units are logged, and their 6,270,424,651,315 primes equal
  π(2×10¹⁴ − 1). It re-found exactly the 68 known terms below 2×10¹⁴ and nothing else, so
  every bound now rests on this search alone. Phase 6, its cross-engine check, was dealt to
  the Sparks at 04:57 (200 blocks, 6.27×10¹² primes) behind phases 2 and 4. On a Spark the
  primes below 2⁴⁰ use the CPU integer (Montgomery) path and the rest use the GPU kernel.
  Both are independent of the Macs' float path. ETA about Oct 22–23.
* The M5 Pro and the Studio are idle now; nothing else in the plan needs them.
* Oct 19, 01:55: a network reset hit between the coordinator's two ssh calls to spark2g
  (read the log, then check the worker). The second call failed, and the coordinator then
  discarded the lines it had just read. Its phase 2 frontier stuck at 5.2625×10¹⁵ until 07:40,
  although the Sparks' logs were complete (no missing unit, no hit lost). Fixed by reading the
  log last; the restart re-read all logs and re-verified the prime count to 5.598×10¹⁵.
  `watch.py` now also reports a frontier that has not moved for an hour while work is done.
* The M4 Max laptop only runs the coordinator.
* Oct 18, 07:36: a network blip killed the coordinator's shared ssh connections
  (ControlMaster), and it could not re-create them, so all hosts looked DOWN for about 50
  minutes. The workers were unaffected. The coordinator now opens a fresh connection per call
  and logs poll errors to `coord.out`.
* Oct 18, 12:45–20:18: the laptop was off the network. The Sparks kept working through their
  queued phase 2 work. The M5 and the Studio finished their queued backfill around 16:30 and
  sat idle until the laptop came back. On reconnecting, the coordinator read the outage's
  backlog of results as a speed of ~870M/s per Mac. It then handed out the rest of the
  backfill 2:1 to the M5, because its tail rule also halved the remainder at each step.
  Both are fixed: an outage and the backlog read after it no longer count toward a host's
  speed, and the tail is split so all queues run out together. The backfill was rebalanced
  by hand at 20:28 (1,964 units moved from the M5 to the Studio; backups `*.bak-rebal5`).

Live state: `status.txt`. Any Wieferich prime found goes to `hits.txt`, with a macOS
notification.

---

## 1. The problem

A prime p is a *Wieferich prime to base b* if p² | b^(p−1) − 1. OEIS has one sequence per
base; [A298951](https://oeis.org/A298951) is b = 22 and its CROSSREFS list 17 more:

| b | OEIS | known terms | searched to (best source) |
|---|---|---|---|
| 2 | A001220 | 1093, 3511 | 2⁶⁴ (PrimeGrid, 2022) |
| 3 | A014127 | 11, 1006003 | 1.2×10¹⁵ (Fischer) |
| 5 | A123692 | 2, 20771, 40487, 53471161, 1645333507, 6692367337, 188748146801 | 1.2×10¹⁵ (Fischer) |
| 7 | A123693 | 5, 491531 | 1.2×10¹⁵ (Fischer) |
| 6, 10, 12, 13, 14, 15, 17, 18, 19, 20, 22, 23, 26 | A212583, A045616, A111027, A128667, A234810, A242741, A128668, A244260, A090968, A242982, **A298951**, A128669, A306255 | (see the entries) | 2.0×10¹⁴ (Fischer) |
| 30 | A306256 | 7, 160541, 94727075783, 303632117562967 | 3.04×10¹⁴ (J. Sponaugle, Oct 2026) |

The OEIS comments are older than the searches: A298951 still says "larger than 8.72×10¹³",
others say 3.1×10¹³–1.2×10¹⁴. Richard Fischer's table
(<http://www.fermatquotient.com/FermatQuotienten/FermQ_Sort.txt>, 01.09.2025) has every base
≤ 1052 whose largest prime factor is ≤ 149 searched to 2.00×10¹⁴, and bases 3, 5, 7 beyond
1.2×10¹⁵. His largest find for any base ≤ 1052 is 194092950328757 (base 770).

## 2. How reasonable is extending them?

Heuristically q_p(b) mod p is uniform, so a base has about ln ln y − ln ln x terms in
(x, y). Summed over the 17 bases (base 2 is out of reach), starting from the limits above:

| search to | expected new terms | P(at least one) | primes to test (from 2×10¹⁴) | time on this fleet |
|---|---|---|---|---|
| 2⁵⁰ = 1.126×10¹⁵ | 0.70 | 51% | 2.72×10¹³ | running now, done ~22:30 Oct 15 |
| 2×10¹⁵ | 0.98 | 62% | 5.2×10¹³ | then ~15 h more (above 2⁵⁰: GPUs) |
| 10¹⁶ | 1.74 | 82% | 2.73×10¹⁴ | ~6½ days more on the two GPUs (tuned kernel) |
| 2⁵⁶ = 7.2×10¹⁶ | 2.62 | 93% | 1.9×10¹⁵ | months — not reasonable yet |

So: **every one of these sequences except A001220 (base 2) can have its search bound
raised several-fold this week**, and there is an even chance that 2⁵⁰ already turns up a
new term somewhere among the 17. Bases 3, 5 and 7 only gain from phase 2 (above 1.2×10¹⁵).
Base 2 is not reasonable: it is done to 2⁶⁴ ≈ 1.8×10¹⁹, and even reaching 2⁶⁵ means ~4×10¹⁷
primes (15,000× phase 1) with p² > 2¹²⁸.

## 3. The technique

### 3.1 Nine exponentiations per prime cover all 18 bases

For p ∤ ab the Fermat quotient q_p(b) = (b^(p−1) − 1)/p is a logarithm:
q_p(ab) ≡ q_p(a) + q_p(b) (mod p), because (1 + p q_p(a))(1 + p q_p(b)) ≡ 1 + p(q_p(a) +
q_p(b)) (mod p²). All 18 bases are 23-smooth, so per prime p > 23 the programs compute
q_p(ℓ) for ℓ ∈ {2, 3, 5, 7, 11, 13, 17, 19, 23} (as ℓ^((p−1)/2) mod p², one exponentiation
each), and q_p(b) for each target b by modular additions along a tree (q_p(22) = q_p(2) +
q_p(11), q_p(30) = q_p(15) + q_p(2), …). p is reported when q_p(b) ≡ 0; *near misses*
b^(p−1) ≡ 1 + A·p (mod p²) with 0 < |A| ≤ 100 are logged too (p ≥ 2³²).

### 3.2 CPU: arithmetic mod p² in doubles (`wief.c`)

A residue is two integer-valued doubles x ≡ x₀ + x₁·p with |x₀| ≤ 0.7p, |x₁| ≤ 2.1p.
A squaring is 13 flops: exact products via FMA (h = fl(ab), ab − h = fma(a, b, −h)),
quotients by p as rint(h·(1/p)), and

    x₀' = x₀² − c₁p,   x₁' = 2x₀x₁ + c₁ − q₂p   (c₁ ≈ x₀²/p, q₂ ≈ 2x₀x₁/p)

The error analysis in the source shows every operation is exact while p ≤ 2⁵⁰, which is
where this path stops. The two lanes of a NEON register hold two primes; the 9 bases are
9 registers in flight. 3-bit windows of the exponent (constants ℓ^d < 2³²). At the end x₀
must be exactly ±1 (Euler's criterion) and q_p(ℓ) = 2x₀x₁ mod p.
~250 ns per prime for all 9 bases on one M4 core; integer Montgomery is 4× slower.

### 3.3 Integer path (`wief.c`) and GPU (`wief_gpu.cu`)

2-limb Montgomery mod N = p², R = 2¹²⁸, residues kept lazily below 46N (valid for p < 2⁵⁶).
In `wief.c` this is the independent cross-check: every 4096th prime is recomputed and
compared, plus the Legendre symbol of every low digit. It was also the first GPU kernel
(`wief_gpu -k 0`, 139 M primes/s on a GB10), kept for cross-checks.

The GPU now uses its own kernel (`-k 3`, the default), built around what the GB10 can do
fast. Measured there: 32-bit IMAD 64/clk/SM, but the wide (32×32→64) and high-half
multiplies only 32/clk/SM, and adds 128/clk/SM, so the count of wide products decides.
A residue is two *base-p digits* x = x₀ + x₁p, each two 32-bit limbs, and

    x² ≡ x₀² + 2x₀x₁·p:   x₀² = c₁p + c₀,   x₀' = c₀,   x₁' = (2x₀x₁ + c₁) mod p

Division by p is Barrett with a 64-bit reciprocal and only three partial products (the
quotient is then low by at most 2). The digits are kept *lazily* in [0, 3p): no remainder
is ever corrected, since x₀² = c₁p + c₀ stays exact with the uncorrected quotient, and the
bounds (proved in the source) hold for all p < 2⁵⁶. Every multiply-add is arranged so its
64-bit sum cannot overflow, so no carry is tested. A squaring is 15 wide products against
36 for the Montgomery kernel. The exponent is processed in 2-bit windows; the multiplication
by ℓ^d < 2¹⁴ takes its quotients from a float estimate that is provably low by at most one.
Three bases are interleaved per thread (64 registers).

The SASS of the window loop is 168 instructions and 168 multiply-pipe cycles per base and
2 exponent bits, against 312 cycles for the Montgomery kernel. One more thing mattered:
the Grace cores and the GPU share one power budget, and the 8 host threads spinning in
`cudaStreamSynchronize` held the GPU at ~2.09 GHz. With blocking sync it runs at 2.27–2.38 GHz.

| GB10 kernel | primes/s, kernel only (5×10¹⁴ / 9×10¹⁵) | in production |
|---|---|---|
| 0: 2-limb Montgomery (u128) | 139 M / 129 M | 121–126 M |
| 3: lazy base-p digits, 32-bit limbs | 248 M / 229 M | 231–238 M (with blocking sync) |

Each worker uses 8 primesieve threads on the Grace cores. The GPU checks ℓ^((p−1)/2) ≡ ±1
(mod p) for every prime, and every 4096th prime's 9 quotients are recomputed on the CPU.

### 3.4 Units, logs, checksums

Unit k = [k·10¹⁰, (k+1)·10¹⁰). Both programs write the same log lines:

    U k lo hi nprimes psum chk secs     unit done (psum = Σp mod 2⁶⁴, chk = Σ H(p, q_p(2..23)) mod 2⁶⁴)
    H b p                               Wieferich prime
    N b p A                             near miss
    E message                           self-check failed (the worker stops)

`chk` depends only on the mathematical values, so the CPU (floating point) and GPU
(integer Montgomery) results for a unit must be identical — a unit computed on both is
double-checked.

### 3.5 Coordination (`coord.py`)

The coordinator runs here and makes outbound ssh connections only, following the same
pattern as A263541's `coord2.py`. Each host runs one long-lived worker in queue mode
(`wief -q runs/queue.txt` / `wief_gpu -q runs/gq.txt`). The coordinator appends ranges to
the queues and reads the logs. A unit reported twice must agree exactly. Whenever a phase's
contiguous done frontier moves by its step, the primes counted below it are checked
against primecount.

The work is split into *phases*: `coord.py 2e14 2^50 then 2^50 1e16 gpu bulk`.

* A host takes work from the first phase that admits its kind and still has something to
  hand out.
* A normal phase (phase 1) is handed out in increasing order. Each host is kept `lead`
  seconds ahead at its measured rate, and the tail is split by rate, so the finished
  region stays contiguous.
* A *bulk* phase (phase 2) is assigned all at once, the first time a host needs work from
  it: 10¹² blocks dealt alternately to the two Sparks, written straight into their queues
  (4437 blocks each). The Sparks then keep going for the whole week even if this laptop
  sleeps. While the coordinator is down only the checks, notifications and status pause.
  The coordinator deals only when both Sparks are reachable (or one has been down for 30
  minutes). Blocks missing from `master.log` after a crash are delivered again on restart;
  workers skip units already in their logs.

A host listed in `retired.txt` (read every poll) gets no more work and is never restarted.
The coordinator stops its worker, reads the rest of its log, and hands its unfinished units
to the other hosts ahead of new work (tested on the toy setup: no units lost, none done
twice).

A *recheck* phase (`then recheck 2e14 2^50 cpu gpu`) reruns, on hosts of the first kind,
every unit of the range so far computed only by the second kind. It is dealt in one go,
each block to the host that would finish soonest, as soon as the range is complete. The
coordinator tracks for every unit which engine kinds have reported it with identical
results, and raises an alert on any mismatch. Tested on the toy setup: all units were
cross-computed, and a deliberately corrupted result was flagged.

State: `master.log` (assignments, replayed on restart), `status.txt`, `hits.txt`. The
phase hand-off and the restart were tested end to end on three local workers with 10⁷
units (`COORD_TEST_DIR=dir coord.py 1e9 2e9 then 2e9 3e9 gpu bulk`).

## 4. Validation so far

| check | result |
|---|---|
| FP path vs integer path, 3.4 M primes in 7 blocks from 29 to 2⁵⁰, and GMP on every 16th pair (`wief -T`) | identical |
| all 69 known terms of the 18 sequences, through the search pipeline | 69/69, no other hits |
| full run p < 10¹¹ (`runs/val_0_1e11.log`) | exactly the 63 known terms below 10¹¹; 4118054813 primes = π(10¹¹) |
| `make test` on all 5 machines (p < 10¹⁰) | 61 terms, 455052511 primes = π(10¹⁰) |
| GPU vs CPU integer path, every prime of 8 blocks from 2⁴⁰ to 2⁵⁶ (`wief_gpu -T`) | identical, both Sparks |
| GPU re-run of CPU units 20000–20003 | identical U lines |
| kernel 3: CPU emulation of the same code vs Montgomery, 14.2 M primes × 9 bases, all bit lengths 41–56 | identical |
| kernel 3 on the GPU vs CPU, every prime of 8 blocks 2⁴⁰…2⁵⁶; kernels 0, 1, 3, 9 give equal checksums | identical |
| production units 31801–31802 (GPU kernel 3) re-run with the CPU FP path | identical U lines |

## 5. Machines

| host | engine | primes/s near 5×10¹⁴ |
|---|---|---|
| M4 Max (this laptop) | `wief`, 14 threads — retired 2026-10-15 17:31, runs only the coordinator | 40 M |
| M5 Pro | `wief`, 18 threads | 53 M |
| M2 Ultra (Studio) | `wief`, 24 threads | 48 M |
| DGX Spark ×2 (GB10) | `wief_gpu` (kernel 3) | 231–238 M each (was 139 M with kernel 0) |
| (DGX Spark CPUs, 20 cores) | `wief` | 41 M each — not used, they feed the GPUs |

## 6. Running it

    make && make test                 # CPU program; self-test + p < 1e10 run
    make gpu                          # on a Spark: ./wief_gpu, then ./wief_gpu -T
    ./wief -o runs/x.log 1e14 2e14    # a plain range (resumable from its log)
    ./deploy.sh HOST...               # copy + build on other machines (TEST=1 BENCH=1)
    nohup caffeinate -i python3 coord.py 2e14 2^50 then 2^50 1e16 gpu bulk \
        then recheck 2e14 2^50 cpu gpu then recheck 2e14 2^50 gpu cpu \
        then 0 2e14 cpu then recheck 0 2e14 gpu cpu > coord.out 2>&1 &

Stop: `pkill -f coord.py` (workers keep their queues), then on each host
`pkill -f '[.]/wief'`. Restarting the coordinator replays `master.log`; restarting a worker
resumes from its log. `ONLY=local,m5 python3 coord.py …` restricts the hosts, and
`touch runs/gq.txt.PAUSE` (or `runs/queue.txt.PAUSE`) on a host keeps its worker stopped
until the file is removed.

## 7. Next

1. Finish [2×10¹⁴, 2⁵⁰] (phase 1).
2. Verification pass: phases 3 and 4 (see the status at the top); the backfill [0, 2×10¹⁴]
   is phase 5, and its check is phase 6.
3. Phase 2, [2⁵⁰, 10¹⁶] on the GPUs: queued, about 6½ days. After phase 1 the CPUs are
   idle and could take item 2.
4. OEIS: new bound comments for the 17 sequences (and any new terms), citing this search.
