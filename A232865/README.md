# Extending OEIS A232865 — the 7th-power prime-average sequence

**Result: a(20) = 47717057359853137**, so A125826(20) = 1276685852889135.
Found on 2026-10-11 and independently confirmed on 2026-10-12. Both OEIS entries now include it
(A232865 revision #53 and A125826 revision #67, Oct 12 2026).
The search then continued without finding another term up to 50769746973296171, so
**a(21) > 50769746973296171** (≈ 5.08·10¹⁶). It is paused; see [Status and resuming](#4-status-and-resuming).

---

## 1. The problem

[A232865](https://oeis.org/A232865) lists the primes p = prime(m) for which the average of the 7th
powers of the first m primes is an integer:

    m  |  S(m) = prime(1)^7 + prime(2)^7 + ... + prime(m)^7

[A125826](https://oeis.org/A125826) lists the corresponding indices m. Before this project the
sequence ended at a(19) = 47008163075851819 (m = 1258223430425543), found by Paul W. Dyson in
January 2024. The terms from a(10) on came from Bruce Garner and Paul W. Dyson, 2021–2024. No search
bound beyond a(19) had been published.

What makes it hard:

* **No shortcut.** S(m) mod m behaves like a random residue, so the only way to find terms is to
  visit every prime in order, keep S exactly, and test m | S(m) for each m.
* **Big numbers.** Near 10¹⁷, S(m) is about 2⁴⁵⁰, a 512-bit integer. It changes with every prime,
  and so does the modulus m.
* **Rare terms.** Even m never works. S(m) = 2⁷ + (m−1 odd terms) ≡ m−1 (mod 2), which is odd for
  even m. For odd m a term occurs with probability about 1/m, so the expected number of terms with
  index in (m₁, m₂] is about ½·ln(m₂/m₁). The 18 known terms with m > 1 fit this well
  (18 ≈ 0.57 · ln(1.26·10¹⁵/25)).
* **The scale.** Going from a(19) to 10¹⁷ means about 1.4·10¹⁵ primes: sieving 5.3·10¹⁶ numbers and
  doing a 512-bit modular test for every odd index. With a(20) now known, the heuristic gives
  P(a(21) < 10¹⁷) ≈ 30% and P(a(21) < 2·10¹⁷) ≈ 50%.

## 2. How it was solved

### 2.1 Exact starting points without re-sieving: Lucy_Hedgehog + CRT (`src/lucy7.cpp`, `src/crt.py`)

To start searching at a(19) we need the exact S at that point, i.e. the sum of p⁷ over all
1.26·10¹⁵ primes below 4.7·10¹⁶. Re-sieving would repeat years of earlier work. Instead, the
Lucy_Hedgehog prime-sum algorithm computes Σ_{p≤x} pᵏ in O(x^¾) time and O(√x) memory per task.
It keeps F(v) for the ≈2√x values v = ⌊x/n⌋, and for each prime p ≤ √x updates
F(v) −= pᵏ·(F(⌊v/p⌋) − F(p−1)).

* S(x) has ~450 bits, so it is computed modulo the 8 largest primes below 2⁶², using Montgomery
  arithmetic. CRT combines them (product ≈ 2⁴⁹⁶). Two extra tasks compute π(x) exactly and S(x)
  mod 2⁶⁴ as a cross-check.
* Validation: it matches brute force at x = 4.5·10¹⁰. S(x) ≡ 0 (mod π(x)) holds at a(13), a(16) and
  a(19), which is also an independent confirmation of those terms.
* Cost: about 25 minutes and 35 GB on the M2 Ultra at 4.7·10¹⁶; about 50 GB near 10¹⁷ (run in two
  rounds of 5 tasks).

The same tool provides the **boundary states** that split the search across machines. It also gives
the **independent confirmation** of any hit, using no sieving code at all.

### 2.2 The search engine (`src/a232865.mm` for Apple Silicon / Metal; `src/a232865_cuda.cu` for NVIDIA)

The state is (x, m = π(x), S exact). The interval is processed in **chunks** of 2²⁷ numbers held in a
**ring buffer** in unified memory. Producers fill the ring and a consumer processes it in order:

* **CPU producers** use primesieve. Each claims a segment of 16 consecutive chunks and sieves it
  with a single iterator, so start-up (~20 ms) is paid once per segment. Primes are stored as u16 gaps
  plus **group** descriptors (512 primes per group, each with an anchor value).
* **GPU producers** run a segmented sieve on the GPU and write the same gap/group format, so the
  consumer cannot tell who sieved a chunk.
  * The bitmap is odd-only, 8 MB per chunk, sized to stay in the GPU's last-level cache.
  * Primes 3…23 come from two periodic patterns. Primes up to 2²¹ are sieved in 32 KB threadgroup
    tiles, using precomputed work items of ≤64 marks for primes below 2048 so all threads get
    similar work. Larger primes mark the device bitmap with atomic ORs; each GPU thread handles 32
    primes, and each prime carries its next multiple from chunk to chunk.
  * The bitmap is compacted on the GPU (count, scan, emit, gaps, groups).
* **Consumer**, per batch of 64 chunks:
  1. **Pass 1** (GPU): the exact Σp⁷ of every group. It uses power sums of offsets: with p = A + d,
     Σp⁷ = Σₖ C(7,k)·A⁷⁻ᵏ·Σdᵏ, which needs only ~24 small multiplies per prime instead of 72.
  2. **CPU**: exact 512-bit prefix sums give the S before each group.
  3. **Pass 2** (GPU): every group is walked again with a directly computed p⁷, keeping the exact
     running S. For every odd m, the test m | S uses an exact-division ("Hensel", GMP modexact) test:
     two multiplies per 64-bit limb, no division.
  4. **Checks** (below), hits, then the state advances. The state is saved atomically every ~10 s, so
     any run can be killed and resumed exactly.

Apple GPUs have no 64-bit integer hardware, so all big-number code uses 32-bit limbs. Plain schoolbook
loops measured faster than "optimised" squaring routines on this hardware.

**Throughput history** (numbers/s; M4 Max unless noted):

| step | rate |
|---|---|
| primesieve alone, counting, 14 threads (upper bound for CPU sieving) | 3.4·10¹⁰ |
| CPU sieve + GPU arithmetic, batch pipeline | 2.0–2.7·10¹⁰ |
| continuous ring pipeline (no batch barriers) | 3.0·10¹⁰ (M2 Ultra 4.45·10¹⁰) |
| + first GPU sieve | ≈5.2·10¹⁰ |
| + load-balanced small-prime tiles, power-sum pass 1 | ≈5.4·10¹⁰ (GPU sieve alone on M2 Ultra 2.85 → 6.0·10¹⁰) |
| + 32 primes/thread, several GPU producers, 2²⁷ chunks | 6.27·10¹⁰ |
| + thread QoS (GPU-feeding threads ahead of CPU sieve threads), 12 CPU + 6 GPU producers | **6.54·10¹⁰** |
| M2 Ultra final (20 CPU + 8 GPU producers) | **≈7.2·10¹⁰** |
| Jetson Orin Nano (6 CPU + 2 GPU producers, CUDA build) | ≈5·10⁹ |

### 2.3 Layers of verification

1. **Every batch**: pass 2's final S for each group must equal pass 1's prefix for the next group, so
   the two independently coded arithmetic paths agree on every group. Random groups are also
   recomputed on the CPU (spot checks). Any mismatch stops the run without advancing the state.
2. **Every range boundary**: the final (x, π, S) of a range must equal the Lucy state computed
   independently at that boundary (bit-exact 512-bit comparison).
3. **Production checkpoints** are recorded every 10¹³ numbers and can be checked against Lucy at any
   time. One (x = 65190000763240447, studio) was checked and matched exactly.
4. **Known terms**: all three builds rediscover a(1)…a(9) from scratch. Starting from a Lucy state they
   find a(15) and end exactly on the Lucy state beyond it, with CPU sieving, GPU sieving and CPU
   arithmetic.
5. **Hits** are confirmed by Lucy at x = p (π(p), π(p−1), S(p) mod m) and by an independent re-scan of
   the interval before them.

## 3. Results

### a(20) = 47717057359853137 (A125826: 1276685852889135)

Found 2026-10-11 20:19 PDT by the studio's search, at only 1.5% above a(19). The heuristic chance of a
term that close was ≈0.7%. The verdict script (`run/confirm_a20.py` → `run/a20_verdict.txt`) shows
all nine checks passing:

| check | evidence |
|---|---|
| Lucy CRT consistency | 8 moduli, size bound, mod-2⁶⁴ cross-check |
| π(p) = 1276685852889135 = m | Lucy, no sieving |
| p prime: π(p) − π(p−1) = 1 | Lucy (also PARI `isprime(p)` = 1) |
| m divides S(p) | Lucy: S(p) mod m = 0 |
| first production hit above a(19) | laptop (a19, 47679208766178859] had none; studio found (m, p) |
| re-scan reached x = p | GPU sieve + **CPU arithmetic** for every test, 4.5 h on the M4 Max |
| re-scan final m = Lucy π(p) | exact |
| re-scan final S = Lucy S(p) | all 512 bits |
| exactly one hit in (a(19), p] | the re-scan reported only (m, p) |

The integer average is
S(p)/m = 68747756933871369973884471275845771301684443778802641755841156962440157914854953876860486497855858648435481028504554.

### Searched ranges (no other terms)

| range | machine | status |
|---|---|---|
| (47008163075851819, 47679208766178859] | M4 Max laptop | done |
| (47679208766178859, 50769746973296171] | M2 Ultra studio (stage A) | paused here |
| (64999999999999999, 65650730495016959] | studio (stage B) | paused here |
| (97999999999999999, 98190030828011519] | Orin | paused here |

The contiguous part gives **a(21) > 50769746973296171** (A125826: a(21) > 1356109793403159). The two
upper slices count toward a bound only once the gaps below them are searched.

### OEIS status (checked 2026-10-12)

* **A232865** (rev. #53): data ends …,47008163075851819,**47717057359853137**. It has
  %C "a(21) > 4.93×10^16. - _Jeff Sponaugle_, Oct 12 2026" and
  %E "a(20) from _Jeff Sponaugle_, Oct 12 2026".
* **A125826** (rev. #67): data ends …,1258223430425543,**1276685852889135**, with
  %E "a(20) from _Jeff Sponaugle_, Oct 12 2026". It has no a(21) bound yet.
* Possible follow-ups: raise the A232865 bound to a(21) > 50769746973296171 (5.07·10¹⁶; OEIS style
  usually writes `5.07*10^16`), and add the index bound a(21) > 1356109793403159 to A125826.

## 4. Status and resuming

Paused on 2026-10-12 at 08:10 by request; nothing is running. Every run resumes exactly from its
state file:

| run | state file | position | range end | time left at last speed |
|---|---|---|---|---|
| studio stage A | `~/A232865/run/A/state.txt` | 50769746973296171 | 64999999999999999 | ~2.3 days |
| studio stage B | `~/A232865/run/studio/state.txt` | 65650730495016959 | 97999999999999999 | ~5.2 days |
| Orin | `~/A232865/run/orin/state.txt` | 98190030828011519 | 99999999999999999 | ~4.2 days |

* Resume: run `~/A232865/run/restart_studio.sh` on the studio. It restarts `studio_chain.sh`, which
  finishes stage A and then stage B, checking each boundary. On the Orin, run
  `~/A232865/run/restart_orin.sh`.
* Monitor from the laptop: `run/status.sh` shows position, %, ETA, hits, errors and boundary checks.
  `run/rates.sh [seconds]` shows current speeds.
* A hit appears as `HIT m=… p=…` in the run's `log.txt` and in `hits.txt`. Confirm it with
  `run/verify_hit.sh m p` (Lucy on the studio). Then re-scan the interval since the previous term with
  `--cpuarith` (see `run/confirm_a20.py` for the full checklist).
* While Lucy runs on a machine that is also searching, pause the search (`pkill -STOP`, later
  `pkill -CONT`). The search's raised thread priorities otherwise starve Lucy about tenfold.

## 5. Building and running

```
# Apple Silicon (macOS, Homebrew primesieve); Metal shaders compile at run time
clang++ -O3 -mcpu=native -std=c++17 -fobjc-arc -I/opt/homebrew/include -L/opt/homebrew/lib \
        src/a232865.mm -lprimesieve -framework Metal -framework Foundation -o bin/a232865
clang++ -O3 -mcpu=native -std=c++17 -I/opt/homebrew/include -L/opt/homebrew/lib src/lucy7.cpp -lprimesieve -o bin/lucy7
clang++ -O3 -mcpu=native -std=c++17 -I/opt/homebrew/include -L/opt/homebrew/lib src/brute.cpp -lprimesieve -o bin/brute
# Jetson / NVIDIA (CUDA 13, sm_87 for Orin)
nvcc -O3 -arch=sm_87 -std=c++17 -Xcompiler -O3,-mcpu=native src/a232865_cuda.cu -lprimesieve -o bin/a232865_cuda
```

Typical use:

```
bin/lucy7 64999999999999999 10 > data/lucy_X.txt            # exact state at a boundary (~35-50 GB)
python3 src/crt.py data/lucy_X.txt                             # -> pi, S7 (hex) + consistency checks
bin/a232865 --state run/R/state.txt --end E --threads 20 --gpu 8 \
            --log run/R/log.txt --hits run/R/hits.txt --checkpoints run/R/checkpoints.txt
bin/a232865 ... --threads 0 --gpu 6 --cpuarith 14 --cpupass1 0   # independent re-scan mode
bin/a232865 ... --gpubench 24                                    # GPU sieve stage timings
```

A state file contains three lines: `x <decimal>`, `m <decimal>`, `S <hex>`. Every option, exit code
and limit is documented in the header of `src/a232865.mm`.

## 6. File layout

| path | contents |
|---|---|
| `src/a232865.mm` | main search program (CPU + Metal GPU); fully documented |
| `src/a232865_cuda.cu` | CUDA port (Jetson Orin) |
| `src/lucy7.cpp`, `src/crt.py` | exact π(x), Σp⁷ (multi-modular Lucy_Hedgehog) and CRT reconstruction |
| `src/brute.cpp` | brute-force reference (validation) |
| `src/bench/` | design benchmarks (per-prime cost, primesieve modes, threaded sieving, first GPU sieve) |
| `src/attic/` | superseded program versions (kept for reference) |
| `run/status.sh`, `run/rates.sh` | monitoring (from the laptop, over ssh) |
| `run/verify_hit.sh`, `run/confirm_a20.py`, `run/a20_verdict.txt` | hit confirmation and the a(20) verdict |
| `run/remote/` | copies of the scripts that live on the studio (`studio_chain.sh`, `restart_studio.sh`, `verify_ckpt_local.sh`) and the Orin (`restart_orin.sh`) |
| `run/m4/`, `run/verify/` | laptop production run (a19 → 4.768·10¹⁶) and the independent re-scan (a19 → p): logs, states, checkpoints |
| `run/attic/` | one-off orchestration scripts used during the Oct 11 runs (range hand-offs, watchers) |
| `data/` | Lucy outputs (`lucy_*.txt`), CRT results and boundary states (`state_*.txt`) |
| `OEIS_update_draft.md` | the update text drafted for OEIS (since accepted) |

## 7. Machines used

| machine | CPU | GPU | memory |
|---|---|---|---|
| MacBook Pro (M4 Max) | 10 P + 4 E cores | 32-core Apple GPU (Metal 4) | 36 GB |
| Mac Studio (M2 Ultra) | 16 P + 8 E cores | 60-core Apple GPU | 64 GB |
| Jetson Orin Nano Super | 6 × Cortex-A78AE (25 W mode) | 1024-core Ampere (sm_87), CUDA 13.2 | 8 GB |
