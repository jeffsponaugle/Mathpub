# dbpal — numbers that are palindromic in two bases

`dbpal` searches exhaustively, length by length, for numbers that are palindromes in two bases
at once (optionally only primes). It was built to extend
[OEIS A393014](https://oeis.org/A393014) (*primes that are palindromic in both base 2 and base 9*)
and the sequences around it:

| sequence | what |
|---|---|
| A393014 | primes palindromic in bases 2 and 9 |
| A259385 | numbers palindromic in bases 2 and 9 |
| A046472 / A007632 | primes / numbers palindromic in bases 2 and 10 |
| A046473 / A007633 | … bases 3 and 10 |
| A046477 / A029804 | … bases 8 and 10 |
| A046478 / A029965 | … bases 9 and 10 |
| A046474..A046484, A029961..A029970, A029731, A060792, A259374..A259390, … | the rest of the family (any pair of bases 2..36 works) |

It runs on the CPU (all cores), on Apple GPUs through Metal and on NVIDIA GPUs through CUDA, and
can split a search across several machines. Results and the search log are in [`results/`](results/); see
[RESULTS.md](RESULTS.md) for the full list.

### Results so far (Oct 10 2026)

**New terms.** All verified independently; the new primes are proven (Pocklington certificates,
`tools/certify.py`). All of them are now in the OEIS.

| sequence | OEIS before (Sep 2026) | now (exhaustive search) | OEIS |
|---|---|---|---|
| A060792 numbers palindromic in bases 2 & 3 | 17 terms (unchanged since 2014); a(18) > 3⁹³ | **a(18)–a(21)**, e.g. a(21) = 30622032620764000016137033607275848398941862554899405817; complete below 3¹¹⁷ ≈ 6.7·10⁵⁵ | b-file 1..21 installed Oct 08 2026 |
| A046478 primes, bases 9 & 10 | 8 terms (up to 1.4·10¹²) | **a(9) = 314419338131817706717607718131833914413**; a(10) > 10⁵¹ | a(9) published Oct 06 2026 |
| A046479 primes, bases 10 & 11 | 9 terms; a(10) > 10³⁶ | **a(10) = 1926434676726841632361486276764346291, a(11) = 333884947479382241444142283974749488333**; a(12) > 11⁵⁰ ≈ 1.2·10⁵² | a(10)–a(11) published Oct 03 2026 |
| A046480 primes, bases 10 & 12 | 8 terms (up to 7.1·10⁸) | **a(9) = 12306732288267618624875457842681676288223760321**; a(10) > 12⁴⁹ ≈ 7.6·10⁵² | a(9) published Oct 03 2026 |

**New search bounds** (no further term below the bound; all published as bound comments, Oct 11–14 2026):

| sequence | bases | terms | next term, if any, is above | previous bound |
|---|---|---|---|---|
| A393014 | 2, 9 | 9 | 9⁵⁵ ≈ 3.0·10⁵² | — (largest term 2.1·10³³) |
| A046472 | 2, 10 | 6 | 10⁵⁵ | — |
| A046473 | 3, 10 | 7 | 10⁴⁹ | 10³² |
| A046474 | 4, 10 | 8 | 10⁵⁵ | — |
| A046475 | 6, 10 | 9 | 10⁵⁵ | — |
| A046476 | 7, 10 | 9 | 10⁴⁷ | — |
| A046477 | 8, 10 | 10 | 10⁵⁵ | 10³⁴ |
| A046481 | 10, 13 | 10 | 13⁴³ ≈ 7.9·10⁴⁷ | — |
| A046482 | 10, 14 | 8 | 14⁴⁶ ≈ 5.3·10⁵² | — |
| A046483 | 10, 15 | 7 | 15⁵¹ ≈ 9.6·10⁵⁹ | — |
| A046484 | 10, 16 | 13 | 10⁵¹ | — |

A046478 (a(10) > 10⁵¹), A046479 (a(12) > 11⁵⁰), A046480 (a(10) > 12⁴⁹) and A060792 (a(22) > 3¹¹⁷) have
published bound comments too. Skipping the lengths that parity rules out makes most of these bounds
stronger without more searching; see *Next steps*.

**Extended b-files.** 39 sequences "numbers palindromic in bases b₁ and b₂" are complete to bounds
between 10⁴⁰ and 10⁶⁰, with 3,230 terms more than the OEIS lists. For example A259385 (bases 2, 9)
goes from 69 to 101 terms (all below 9⁵⁵), A029966 (10, 11) from 95 to 185, and A250408 (10, 20)
from 85 to 222. Every term already in the OEIS below each bound was found again, none missing.
The per-sequence list is in [submissions.md](submissions.md) (section 3) and [RESULTS.md](RESULTS.md).

## Next steps

### 1. OEIS submissions

[submissions.md](submissions.md) holds the proposed edits in OEIS format. Regenerate it after
every search or OEIS change:

```bash
python3 tools/submissions.py --refresh   # re-fetch entries + revision histories, then regenerate
```

`--refresh` reads each entry and its revision history and color-codes every proposed edit:
🟢 published, 🟡 awaiting review, 🔴 still to do, ⚪ optional. The file opens with a status summary and
two at-a-glance tables. As of Oct 19 2026:

* 🟢 **Published:** all 8 new terms, all 15 bound comments (Oct 11–14), the A060792 b-file and the
  A046472 credit fix.
* 🔴 **Family consistency edits** (section 2b): cross-references, keyword `more` and full-name credits
  that A046472, A046478, A046479, A046480 and A046484 lack but their siblings have.
* 🔴 **39 b-files** (section 3): upload `results/bfiles/bNNNNNN.txt`, then replace the `%H` line.
* ⚪ **Stronger bounds by parity** (section 2c, recommended): an even-length palindrome in base b is a
  multiple of b+1, so the searches prove more than the published comments say. For example, A393014
  goes to a(10) > 2^178 instead of 9^55, and A046481 to a(11) > 10^50 instead of 13^43. Make each
  update one edit together with that entry's 2b lines.
* 🟡 **A060792 has an edit by others under review** (Richard Jones, Jason Yuen, since Oct 15). It
  proposes the parity bound a(22) > 2^188, which an editor has checked. It also says a(21) was on
  Patrick De Geest's website months before our search found it. Leave A060792 alone until that
  edit is resolved; the OEIS keeps one open draft per sequence.
* ⚪ **19 possible new sequences** (section 4): primes palindromic in two bases that have no OEIS
  entry yet (none existed on Oct 10 2026).
* ⚪ Publish dbpal (e.g. on GitHub) and add a `%H` link to it, at least in A393014.

### 2. Next searches

Ranked by the chance of a new term per GPU-hour. Costs are in hours of one DGX Spark. They come from
`dbpal plan`, scaled by the logged time of the last length with the same parity on the same pair.
The chances come from `tools/stats.py`'s heuristic, scaled to what the searches have found so far.

| target | lengths | cost (Spark-h) | chance of a new term |
|---|---|---|---|
| A046483 primes, bases 10 & 15 | 52–55 (to 15⁵⁵) | ~9 | ~11% |
| A046480 primes, bases 10 & 12 | 50–51 (to 12⁵¹) | ~40 | ~12% |
| A046477 primes, bases 8 & 10 | 56–57 (to 10⁵⁷) | ~50 | ~9% |
| A046473 primes, bases 3 & 10 | 50–51 (to 10⁵¹) | ~30 | ~5% |
| A046476 primes, bases 7 & 10 | 48–51 (to 10⁵¹) | ~31 | ~5% |
| A060792 bases 2 & 3 (a(25)) | 121, then 123 (to 3¹²³) | ~50 per length (after the Oct 2026 speed-up) | ~25–35% per length |
| A046479 primes, bases 10 & 11 | 51 (to 11⁵¹) | ~130–160 | ~11% |
| A393014 primes, bases 2 & 9 | 56–57 (to 9⁵⁷) | ~120 | ~3% |

The first five together come to about 160 Spark-hours, roughly 3 days on two Sparks, with a ~36%
chance of at least one new prime.

**A060792 (Oct 20 2026).** Richard Jones's draft lists a(22)–a(24), all of base-3 length 119. So
a(25) has length 121 or more, and these lengths need `dbpal4`. After the GPU changes described
under *How it works*, length 121 takes about 13 h on the Studio, the M5 Pro and both Sparks
together. It is running in 64 parts with `tools/runq.sh` and plan `v2 k=31 khi=14 h1=11 r0=1 r=20
tp=24 w=1 Qr=1048576` (`--mem 24`). Before it started, the new code re-found a(18) by a full run of
length 105 (Metal) and a(20) in length 113 parts (Metal and CUDA, 3- and 4-limb builds).

Caveats:

* The planner's estimates for non-coprime pairs (table method) can be badly low at large sizes.
  Even lengths are hard to predict, because how much of their range can be skipped varies.
  Measure the first part or length before committing to a long queue.
* Rerank with the current log before choosing a target: `tools/stats.py` gives the expected
  counts, `dbpal plan` the cost growth.

### 3. Running a campaign on several machines

How the Sep–Oct 2026 searches were run, on a Mac Studio (Metal) and two DGX Sparks (CUDA, GB10):

* **Split lengths:** `campaign.py run ... --part i/n`. Only coprime pairs can be split (the
  class-partitioned method); dbpal refuses `--part` for lengths that use the table method, so
  those run whole on one machine. Parts combine only if every machine uses the same plan.
  Check that `./dbpal plan -b B1,B2 --Lmin L --Lmax L --part 0/n` prints the same on each machine
  first.
* **Claims:** `campaign.py` logs a claim before starting a part. Other machines skip parts
  claimed in the last 12 hours, so give each machine a different starting offset into the parts.
  To move a claimed part to another machine, run its exact `dbpal search` command there by hand;
  `campaign.py` would skip it until the claim expires.
* **Sync:** one machine acts as the hub. Every minute it pulls each worker's results and log
  (`python3 tools/merge_remote.py user@host`) and pushes the merged log back
  (`bash tools/push_log.sh user@host hubname`). That way every machine sees the others' claims and
  finished parts.
* **Pair ownership:** `results/remote_pairs.txt` lists pairs that belong to another machine, and
  campaigns skip those pairs. Comment out stale lines.
* **Large lengths:** lengths beyond about 10⁵⁴ run on `dbpal4` (4 limbs) automatically.
* **Part queues (Oct 2026):** for a single long length, `tools/runq.sh` runs parts from a queue
  file per machine (`results/<tag>.queue`, one part number per line). Rebalance by moving lines
  between machines' queue files, and stop after the current part with `touch results/<tag>.stop`.
  A new dbpal binary can be swapped in between parts as long as the plan is unchanged; parts with
  the same plan combine whatever binary produced them. With `--part`, `--mem` replaces the fixed
  12 GB planning budget, so give every machine the same value.
* **Relative speed:**
  * A Spark is 1.3–1.6× an M4 Max on coprime pairs with base 10, about 0.9× on the table method,
    and 0.55× on bases 2 & 3.
  * The M2 Ultra Studio equals a Spark on bases 2 & 3, but is only about 0.35× on base-10 pairs:
    Apple GPUs lack a native 64-bit integer multiply.
  * Give base-2 pairs to the Macs and base-10 pairs to the Sparks.
  * After the Oct 2026 GPU changes, length 121 of bases 2 & 3 (`dbpal4`, seconds per 1/64 of the
    length) takes: M4 Max ~1660, Spark ~2330, M5 Pro ~2660, M2 Ultra Studio ~2500. Before the
    changes, length 119 (a third less work) took 2282 s on the M4 Max.
  * The M2 Ultra is slower with the slot table (~4460 s per part), so it runs with
    `DBPAL_V2SLOTS=0`. Measure each new machine both ways.

## Quick start

```bash
make                      # dbpal (CPU + GPU: Metal on macOS, CUDA on Linux); `make cpu`: CPU only
./dbpal selftest  -b 2,9 --Lmin 5 --Lmax 15      # table method vs brute force, every depth
./dbpal selftest2 -b 2,9 --Lmin 7 --Lmax 15      # class-partitioned method vs brute force
./dbpal search -b 2,9 --below 9^41 --out results/b2_9.tsv --log results/search_log.jsonl
./dbpal plan   -b 2,9 --Lmin 45 --Lmax 51        # parameters and time estimates, no search
python3 tools/oeis.py compare results/b2_9.tsv   # compare with every matching OEIS sequence
python3 tools/verify.py results/b2_9.tsv         # independent check (pure Python, BPSW)
python3 tools/campaign.py run --bases 3,10 --below 10^42   # resumable, length by length
python3 tools/report.py                          # RESULTS.md from results/ and the log
python3 tools/bfile.py results/b2_9.tsv          # OEIS b-files (complete up to the certified bound)
python3 tools/stats.py results/b2_9.tsv          # found vs. heuristically expected, per length
python3 tools/site.py                            # results/site/index.html (shareable page)
```

**Several machines.** `--part i/n` searches only every n-th batch of each length (class-partitioned
method only, so coprime bases); a length counts as complete when all n parts are logged with the
same plan. With a copy of the repository on another machine (details in *Next steps* §3 above):

```bash
python3 tools/campaign.py run --bases 2,9 --below 9^51 --part 0/2          # here
ssh other 'cd dbpal && python3 tools/campaign.py run --bases 2,9 --below 9^51 --part 1/2'
bash tools/push_log.sh user@other         # let the other machine see what is done here
python3 tools/merge_remote.py user@other  # pull its results and log into results/
```

Requirements: a C++17 compiler (clang++ or g++) and GMP (`brew install gmp`, or `libgmp-dev`).
GPU engine: macOS with Metal, or Linux with an NVIDIA GPU and the CUDA toolkit in `/usr/local/cuda`
(override with `make CUDA=...`; on Linux build with `make CXX=g++` if clang is absent). The kernels
are compiled at run time from source embedded in the binary (Metal: `newLibraryWithSource`; CUDA:
NVRTC for the device's own architecture), with the constants of each search baked in, so no offline
GPU toolchain is needed. `DBPAL_CUDA_DEVICE=n` picks the CUDA device.

Output (`--out`, tab separated): `n  isprime  b1  b2  n_in_base_b1  n_in_base_b2`.
The log (`--log`) gets one JSON line per finished length; a length that is logged as `done` has
been searched completely, so the log certifies search bounds ("no further terms below X").

## How it works

Write `P` for the base whose palindromes are enumerated and `Q` for the other one (by default
`Q` is the base that is a power of two, e.g. A393014 uses `P = 9`, `Q = 2`).
A base-`P` palindrome of length `L` is split into `k` outer digit pairs and a middle palindrome
of length `m = L - 2k`:

    N = C + M · P^k,     C = Σ_{i<k} d_i (P^(L-1-i) + P^i).

**Top digits give bottom digits.** Fixing the outer digits (a *node*) confines `N` to an
interval of width `≈ P^(L-k)`; all numbers in it share their top `s ≈ k·log_Q P` base-`Q` digits
`T`. If `N` is also a base-`Q` palindrome, its bottom `s` digits are the reversal of `T`:

    M · P^k ≡ rev(T) − C   (mod Q^s).

**Meet in the middle.** All middles `M` are bucketed in advance by `V = M·P^k mod Q^c`, so each
node costs one bucket probe instead of `P^(m/2)` palindrome tests. Entries whose stored check
digits agree with all `s` known digits get a full test. With the outer and middle halves
balanced this takes about `N^(1/4)` work, against `N^(1/2)` for enumerating the palindromes of
one base. Large `N` would need a table of size `N^(1/4)`, so dbpal has two variants:

* **v1** — one table of all middles (as large as memory allows). Time `≈ N^(1/2) / table size`.
* **v2** — residue-class partitioning (in the spirit of Schroeppel–Shamir). Split the outer
  digits into `A_hi` and `A_lo` and the middle into `B1` and `B2`. The class `c = V mod Q^r` of a
  solution can be computed from both sides: `c = V(B1) + V(B2)` and
  `c = rev_r(top r digits fixed by A_hi) − C_hi − C_lo (mod Q^r)`. Both sides are therefore
  enumerated class by class through small lookup tables. Each batch of classes gets its own
  bucket table, so time stays `≈ N^(1/4)` and memory drops to `≈ N^(1/8)`.
  For bases 2,9 at `N ≈ 10^46` this is ~40 min instead of ~65 h.

  **GPU pipeline (Oct 2026).** At the largest sizes the work is bounded by random memory
  reads, so the GPU engines are organised around them. Measured on bases 2 & 3 at length 119, this
  pipeline roughly halved the time per length.
  * *Table build in two passes.* Pass 1 appends each middle of a batch to one of a few thousand
    fixed-capacity regions (a run of buckets). Pass 2 sorts each region by bucket in threadgroup
    memory and writes it out. Writes are sequential instead of random, and there is no count pass.
  * *Slot table.* Every bucket is one aligned 64-byte line of 8 entries, so a probe costs exactly
    one random line. Apple GPUs fetch random data by line: about 2.5·10⁹ lines/s on an M4 Max
    (`tools/gpu_randread.mm`). Fuller buckets continue in an overflow area.
  * *Window coordinates.* A node is handled through the top 63 base-Q digits of its interval plus
    its low limb, from one 64-bit add each, instead of full multi-limb arithmetic. The interval is
    widened by one unit at most, which can add a probe but never lose one. This removes most of
    the cost of the 4-limb build needed beyond 10⁵⁴.
  * *Stage-1 test from a small table.* A candidate's leading middle digits are checked from a
    16-bit table of their top-window values (`recB1t`) instead of full numbers.
  * *Balanced work.* Each SIMD group deals its pieces' nodes evenly over its 32 lanes.

  A region or overflow area that overflows makes that batch rebuild the old way. `selftest2`
  checks all paths against brute force, and the test-only variables `DBPAL_V2RCAP`, `DBPAL_V2FAST`,
  `DBPAL_V2SLOTS`, `DBPAL_V2WIN` and `DBPAL_V2OVFCAP` switch each path off or force its overflow.

**Bases with a common factor** (2 & 10, 8 & 10, 10 & 15, …): `N mod P^k` is fixed by `C` and
`N mod Q^s` by `rev(T)`, and the two must agree modulo `gcd(P^k, Q^s)`. That check prunes the
tree at every depth (for 2 & 10 half of all children die at every level), which brings the
exponent down to about `N^0.21`.

**Cheap filters.** Even-length palindromes in base `b` are divisible by `b+1`. So (for example)
every number palindromic in bases 2 and 9 has odd base-9 length and an odd centre digit, and
primes need odd lengths in both bases. Lengths, centre digits and leading digits that cannot
work are skipped.

**Arithmetic.** Numbers are stored in base-`Q^c` limbs (`Q^c ≤ 2^63`), so base-`Q` digits are
read straight out of the limbs and no multi-precision division is ever needed. All divisions
are by invariant integers, done with Granlund–Montgomery multipliers. The same `core.h` is
compiled for the CPU and, via run-time compilation with the search parameters baked in as
constants, for Metal. On the GPU, candidates go through a cheap inline pre-filter: the leading
middle digits fix more top digits of `N`, which must mirror its known low digits. The few
survivors are tested fully in a separate pass, which avoids divergence.

## Verification

`make test` runs all of the following:

* `selftest` / `selftest2`: the table methods against an unfiltered brute force for every depth /
  split, on many base pairs, CPU and GPU (thousands of configurations).
* CPU and GPU engines give identical results (`tests/cmp_engines.sh`).
* `tests/oeis_families.py`: 14 sequences of the family are searched over their whole b-file range
  and must match the OEIS exactly (dense ones such as A097856 included). This check is not
  optional: it caught an over-eager parity filter for bases 4, 8 and 16 that the brute-force
  self-tests shared with the engines.
* Every reported number is re-checked with GMP and by `tools/verify.py` (independent pure-Python
  palindrome test + Baillie–PSW); `tools/bfile.py` refuses to write a b-file unless the OEIS
  terms are an exact prefix of the computed list.

## Files

    src/core.h          shared CPU/GPU arithmetic and per-node logic (v1 + v2)
    src/plan*.cpp       parameter choice, cost model, precomputation (GMP)
    src/table.cpp       v1 table (multi-threaded counting sort)
    src/engine*_cpu.cpp CPU engines (v1 batched/prefetching walker, v2 batch loop)
    src/gpu_metal.mm    Metal host code;  src/kernels.metal  Metal kernels
    src/gpu_cuda.cpp    CUDA host code (driver API + NVRTC);  src/kernels.cu  CUDA kernels
    tools/oeis.py       OEIS fetch / family catalog / comparison
    tools/verify.py     independent verifier;  tools/campaign.py  resumable searches
    tools/report.py, bfile.py, stats.py, site.py   RESULTS.md, b-files, statistics, results page
    tools/submissions.py, certify.py               submissions.md (OEIS edits, status from the
                                                   revision histories), Pocklington certificates
    tools/merge_remote.py, push_log.sh             multi-machine campaigns
    submissions.md      proposed OEIS edits (regenerated; see Next steps)
    tests/              run_all.sh (make test), cmp_engines.sh, oeis_families.py, limbs.py
    results/            b<B1>_<B2>.tsv results, search_log.jsonl (certified search bounds), bfiles/
