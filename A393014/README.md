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

### Results so far (Oct 21 2026)

**New terms.** All verified independently; the new primes are proven (Pocklington certificates,
`tools/certify.py`). All terms in this table are now in the OEIS; the newer A060792 terms below
are not yet.

| sequence | OEIS before (Sep 2026) | now (exhaustive search) | OEIS |
|---|---|---|---|
| A060792 numbers palindromic in bases 2 & 3 | 17 terms (unchanged since 2014); a(18) > 3⁹³ | **a(18)–a(21)**, e.g. a(21) = 30622032620764000016137033607275848398941862554899405817; complete below 3¹¹⁷ ≈ 6.7·10⁵⁵. Since then base-3 lengths 121, 123 and 125 complete (a(25), a(26); no term of length 125); see below | b-file 1..21 installed Oct 08 2026 |
| A046478 primes, bases 9 & 10 | 8 terms (up to 1.4·10¹²) | **a(9) = 314419338131817706717607718131833914413**; a(10) > 10⁵¹ | a(9) published Oct 06 2026 |
| A046479 primes, bases 10 & 11 | 9 terms; a(10) > 10³⁶ | **a(10) = 1926434676726841632361486276764346291, a(11) = 333884947479382241444142283974749488333**; a(12) > 11⁵⁰ ≈ 1.2·10⁵² | a(10)–a(11) published Oct 03 2026 |
| A046480 primes, bases 10 & 12 | 8 terms (up to 7.1·10⁸) | **a(9) = 12306732288267618624875457842681676288223760321**; a(10) > 12⁴⁹ ≈ 7.6·10⁵² | a(9) published Oct 03 2026 |

**A060792 beyond a(21) (Oct 2026).** Base-3 lengths 118 and 120 cannot contain terms: an
even-length base-3 palindrome is a multiple of 4, so it is even and not a base-2 palindrome. Length
119 is Richard Jones's search. dbpal searched lengths 121, 123 and 125 completely. Every value below was
checked with exact integer arithmetic.

| n | a(n) | base-3 / base-2 digits | found by | status |
|---|---|---|---|---|
| 22 | 394289013537957490561282891772985136309974267333050443009 | 119 / 189 | Richard Jones | in his OEIS draft (under review since Oct 15); dbpal has not searched length 119 |
| 23 | 417233144121205459955634546662692923134782609824295093265 | 119 / 189 | Richard Jones | 〃 |
| 24 | 555329168680188445906255991788401788664855929827967038637 | 119 / 189 | Richard Jones | 〃 |
| 25 | **2909268380017780865678997701176663791674083487423840006839** | 121 / 191 | dbpal (Jeff Sponaugle), Oct 20 2026 | length 121 searched completely: the only term of that length (64 parts, 45 GPU-hours). First posted in the A060792 draft discussion (Oct 21 00:07 EDT, confirmed by Alper Ferudun). Richard Jones reported the same number there 2½ hours later, from a scan not yet finished, and submitted it to World!Of Numbers as [25] |
| 26 | **34156383459607216065114747984213956294890292947579252769909** | 123 / 195 | dbpal (Jeff Sponaugle), Oct 21 2026 | length 123 searched completely: the only term of that length (64 parts, 100 GPU-hours, finished Oct 21 20:56 PDT). First posted in the A060792 draft discussion (Oct 21 12:09 EDT, confirmed by Alper Ferudun); not on World!Of Numbers (checked Oct 21 afternoon) |

Length 125 holds no term: dbpal searched it completely on Oct 30–31 (64 parts, about 99 GPU-hours on
seven GPUs). Lengths 124 and 126 are even, so the next term has base-3 length 127 or more, which is
200 to 202 bits; an even-length base-2 palindrome is a multiple of 3, so it needs 201:
**a(27) > 2²⁰⁰ ≈ 1.6·10⁶⁰**. The indices 25 and 26 and this bound rely on Jones's length-119 search
being complete; an own run of length 119 (about 3 hours on the seven GPUs below) would make them
independent of it.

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

[submissions.md](submissions.md) holds the proposed edits in OEIS format. It is merged from two files:
`submissions_auto.md`, which the tool writes from the results and the live OEIS entries, and
`submissions_manual.md`, hand edits as directives (replace or insert a line; marked ✋ in the merged
file). The b-file section reads each b-file's own header (bound and `# credit:` lines), so b-files extended
with terms from other sources come out right. Regenerate it after every search or OEIS change:

```bash
python3 tools/submissions.py --refresh   # re-fetch entries + revision histories, then regenerate
```

`--refresh` reads each entry and its revision history and color-codes every proposed edit by need
(since Nov 10 2026): 🟢 done (published), 🔴 needed (a result of ours not in the OEIS yet), 🟡 not needed
now (optional, or submitted and awaiting review, marked "submitted"). The file opens with a status summary
and two at-a-glance tables. As of Oct 19 2026 (old colours; see submissions.md for the current state):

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
  edit is resolved; the OEIS keeps one open draft per sequence. Since then Jones has posted
  a(22)–a(24) (length 119) to De Geest's site. dbpal's a(25) (length 121) and length-123 term were
  first posted by Jeff Sponaugle in this draft's discussion (Oct 21, 00:07 and 12:09 EDT), where
  Alper Ferudun confirmed both. Jones reported the same a(25) there 2½ hours after our post and then
  submitted it to De Geest's site as [25]. dbpal's complete length-121 search shows that a(25) is
  the only term of that length, and the complete length-123 search (finished Oct 21) that a(26) is
  the only one of its length. Both can now be added; the discussion posts establish priority.
  Length 125 (finished Oct 31) holds no term, so a(27) > 2^200.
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
| A060792 bases 2 & 3 | 121 ✅ (a(25)), 123 ✅ (a(26)), 125 ✅ (no term); next 127 | ~42 for 121, ~98 for 123, ~116 for 125 | ~25–35% per length |
| A046479 primes, bases 10 & 11 | 51 (to 11⁵¹) | ~130–160 | ~11% |
| A393014 primes, bases 2 & 9 | 56–57 (to 9⁵⁷) | ~120 | ~3% |

The first five together come to about 160 Spark-hours, roughly 3 days on two Sparks, with a ~36%
chance of at least one new prime.

**A060792 (Oct 31 2026).** Richard Jones's draft lists a(22)–a(24), all of base-3 length 119, so
a(25) has length 121 or more; these lengths need `dbpal4`. Length 121 ran on five machines (the
M4 Max laptop, an M5 Pro, the M2 Ultra Studio and both Sparks) from Oct 20 14:20 to Oct 21 00:46,
in 64 parts with `tools/runq.sh` and plan `v2 k=31 khi=14 h1=11 r0=1 r=20 tp=24 w=1 Qr=1048576`
(`--mem 24`). It found exactly one term, a(25). Length 123 (plan `v2 k=31 khi=15 h1=12 r0=1 r=22
tp=24 w=1 Qr=4194304`, `--mem 24`) started on each machine as soon as its share of 121 was done
and ran from Oct 21 00:04 to 20:56 (100 GPU-hours). It found exactly one term, a(26). Length 125 used plan
`v2 k=32 khi=16 h1=13 r0=1 r=23 tp=23 w=1 Qr=8388608` (`--mem 24 --k 32 --khi 16 --h1 13 --r 23`),
the fastest of eleven plans timed on 1/4096 slices (the planner's default was 13–29% slower). It ran
from Oct 30 10:14 to Oct 31 05:44 PDT on seven GPUs: mathx (two RTX A5500 cards, the first
separate-memory GPUs dbpal has run on), the Studio, both Sparks (from 14:44), the laptop (from
17:34) and the M5 Pro (from 21:44). 64 parts, about 99 GPU-hours, no term. Before production, the
new code re-found a(18) by a full run of length 105 and a(20) in length-113 parts, with every build
that went into production (Metal and CUDA, 3 and 4 limbs).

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
  * Bases 2 & 3 after the Oct 2026 GPU changes: see *Engines and performance* below. In short, an
    M4 Max is fastest (~1,660 s per 1/64 of length 121), then a Spark (~2,380), the M5 Pro (~2,610)
    and the M2 Ultra (~2,850).
  * The M2 Ultra is slower with the slot table and the bucket masks, so it runs with
    `DBPAL_V2SLOTS=0 DBPAL_V2MASK=0` (a wrapper script around `dbpal4` there). Measure each new
    machine both ways before a long run.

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

## Theory of operation

### The problem

A number is a *double-base palindrome* for bases b₁ and b₂ when its digits read the same backwards
in both bases. dbpal searches length by length. For each length `L` in one base it finds *every*
such number with exactly `L` digits, so a finished length proves that nothing below the next
length was missed. The search log keeps these proofs.

Write `P` for the base whose palindromes are enumerated and `Q` for the base that is checked through
its digits. When one base is a power of two, that base is `Q`: A393014 uses `P = 9, Q = 2`, and
A060792 uses `P = 3, Q = 2`. There are about `P^(L/2) ≈ √N` palindromes of length `L` in base `P`,
so testing them one by one stops being practical around `N ≈ 10³⁰`. dbpal does about `N^(1/4)`
work instead. For bases with a common factor it is about `N^0.21`.

### Top digits give bottom digits

Split a base-`P` palindrome of length `L` into `k` outer digit pairs and a middle palindrome `M` of
length `m = L − 2k`:

    N = C + M · P^k,        C = Σ_{i<k} d_i · (P^(L−1−i) + P^i)

Fixing the outer digits (a *node*) confines `N` to the interval `[C, C + W]`, `W = (P^m − 1)·P^k`.
The interval is so narrow that its numbers share their top `s` base-`Q` digits `T`, where
`s ≈ log_Q(N / W) ≈ k · log_Q P`; the exceptions are handled by cutting it into pieces (below). If
`N` is also a base-`Q` palindrome, its bottom `s` digits are `T` reversed:

    N ≡ rev_s(T)  (mod Q^s)      ⟹      M · P^k ≡ rev_s(T) − C  (mod Q^s)

So each node fixes the low `s` base-`Q` digits of `M · P^k`, and those digits are a lookup key.
A node interval can cross a point where the number of base-`Q` digits changes, or a boundary
below which fewer top digits are shared. dbpal therefore cuts every node interval into *pieces*:
one piece per base-`Q` length (a *segment*), and inside a segment at multiples of `Q^(LQ−t)`. Each
piece shares at least `t` top digits and costs one lookup (a *probe*).

### Meet in the middle

All middles are bucketed by `V = M · P^k mod Q^c`, the low `c` base-`Q` digits, with `Q^c ≤ 2^63`.
The lowest `t` digits of `V` choose a bucket, and the next digits are stored in the entry as
*check digits*. A probe reads one bucket and keeps the entries whose check digits match the
`s − t` further digits the node knows. Those *candidates* are rebuilt in full and tested.

With `k` chosen so that nodes (`≈ P^k`) and middles (`≈ P^(m/2)`) balance, both are about
`P^(L/4) ≈ N^(1/4)`: the square root of brute force. The price is a table of `N^(1/4)` entries
of 8 bytes, which runs out of memory around `N ≈ 10⁴⁰`.

### v1: one table

v1 builds a table of all middles and walks all nodes. When memory caps the table, `k` is pushed
up and the time grows to about `√N / table size`. v1 is used for small sizes and for bases with a
common factor, where its pruning matters more than table size (see below).

### v2: residue classes, in the spirit of Schroeppel–Shamir

v2 splits the outer digits into `A_hi` (the first `khi` pairs) and `A_lo` (the rest). It splits the
middle into `B1` (the first `h1` pairs) and `B2` (the rest plus the centre digit). Everything is
then partitioned by its *class* `V mod Q^r`:

* **Middles.** `V = V(B1) + V(B2)`. For a given `b1` and class, the matching `b2` are those with
  `V(B2) ≡ class − V(B1) (mod Q^r)`. Sorted by `V(B2) mod Q^r` (a CSR index), they form one
  contiguous range.
* **Nodes.** Each `A_hi` interval is cut at multiples of `Q^(LQ−r)` into *pieces*. Inside a piece
  the top `r` digits of `N` are fixed, so `N mod Q^r` is fixed too: the piece's class base `Rr`.
  Node `(piece, a_lo)` has class `(Rr − C_hi − C_lo) mod Q^r`, and `A_lo` sorted by `C_lo mod Q^r`
  gives each piece its partners for any class as a range.
* **Batches.** A batch of `w` classes builds a table of just its own middles (`|B| · w / Q^r`
  entries), then probes it with just its own nodes.

Every node and every middle is generated once in total, so the work stays about `N^(1/4)`. The
batch table shrinks by `Q^r`, and the precomputed lists are only about `N^(1/8)`. Batches are
independent: `--part i/n` searches every n-th batch, which is how a length is split across
machines. For `Q = 2` and odd `P`, `N` and the parts of `V` have known parity, so the lowest digit
is skipped (`r0 = 1`).

### Stage-1 test

A node at the largest sizes leaves about `|B| / Q^s` candidates, typically 0.2 to 2. Before the
full test, the leading middle digits `B1` (known from the entry's index) narrow `N`'s interval
from `W` to `P^(k+m−h1)`. That fixes about `h1 · log_Q P` more top digits, and their reversal must
equal `N`'s low digits, which the entry's check field supplies. This removes all but a small
fraction of the candidates (about 1.6·10⁻⁴ at length 113). The survivors are rebuilt with full
arithmetic, tested on the GPU or CPU, and checked once more with GMP on the host.

### Bases with a common factor

When `P` and `Q` share a prime (2 & 10, 8 & 10, 10 & 15, …), `N mod P^k` is fixed by `C` and
`N mod Q^s` by `rev(T)`, and the two must agree modulo `gcd(P^k, Q^s)`. This prunes the tree of
outer digits at every depth; for 2 & 10, half of all children die at every level. The result is
about `N^0.21`. v2 needs coprime bases, so these pairs use v1 with this pruning.

### Cheap filters

* An even-length palindrome in base `b` is a multiple of `b+1`. If `Q` divides `P+1` (2 & 3,
  2 & 9, …), even base-`P` lengths are impossible. Likewise, even base-`Q` lengths are impossible
  when `P` divides `Q+1`. For primes, every even length above 2 is out.
* For `Q = 2`, `N` is odd. With odd `P` and odd `L` that makes the centre digit odd, and with even
  `P` the leading (= trailing) digit odd.
* Base-`Q` lengths that cannot occur skip whole segments of a length.

### Arithmetic

Numbers are held in limbs of `ρ = Q^c ≤ 2^63` (`c = 63` for `Q = 2`). Base-`Q` digits are read
straight out of the limbs (shifts and masks when `Q` is a power of two), so no multi-precision
division is ever needed. Divisions by fixed values use Granlund–Montgomery multipliers. Digit
reversal is one `reverse_bits` for `Q = 2`, and otherwise a 16-bit lookup table. Three limbs cover
189 bits (about 10⁵⁶). Larger numbers use the 4-limb build `dbpal4`, which `campaign.py` switches to
automatically.

## How the code works

### One length, start to finish (`src/main.cpp`)

1. **`make_plan`** (`plan.cpp`, using GMP) decides first whether parity rules skip the length.
   It then works out the allowed centre and leading digits and the base-`Q` segments. It picks
   v1's `k` and `t` from a cost model and precomputes the weight tables: outer-digit and
   middle-digit contributions, as full numbers and as `V` values, plus tables for rebuilding a
   middle from its index. Lengths with fewer than about 4·10⁶ palindromes are brute-forced.
2. **`plan2_choose`** (`plan2.cpp`) picks v2's parameters for coprime bases: `k`, `khi`, `h1`, `r`,
   the key digits `tp`, the classes per batch `w`, region size and check-field width. It minimises
   a calibrated cost model under a memory budget. v2 is used when it is cheaper, with
   `--algo v2`, and always with `--part`.
3. **Engine:** the GPU when there is one (Metal on macOS, CUDA on Linux), otherwise the CPU.
4. **Build and search:** the v1 table and node walk, or the v2 batch loop.
5. **Verify and record.** Every reported number is rebuilt with GMP and checked: palindromic in
   both bases, with the right length. A non-solution from an engine counts as an error. Hits go to
   `--out`. The `--log` line marks the length (or part, with its plan) as searched, which is what
   certifies a bound.

### The planner

* The cost models are calibrated on an M4 Max and only rank choices. For example, the old GPU
  model picked a plan for A060792 length 119 that measured about 10× slower than the best one. It
  was recalibrated in Oct 2026.
* The memory model counts host data, its GPU copy (memory is unified on all machines used so far)
  and two batch slots.
* With `--part`, budgets are fixed (12 GB, or `--mem`) and the GPU cost model is used on every
  machine, so all machines choose the same plan. The plan string
  (`v2 k=… khi=… h1=… r0=… r=… tp=… w=… Qr=…`) is logged with each part, and parts only combine
  when their strings match.

### v1 engines

* **Table** (`table.cpp`): a two-pass counting sort over all middles (count per bucket, prefix sum,
  scatter), built on all CPU cores. Entries are `(index << 32) | check digits`, with 32-bit bucket
  offsets. For Metal, the table is built straight into shared GPU memory.
* **CPU walker** (`engine_cpu.cpp`): depth-first over the outer digits, pruned at each level by
  segment and, for common-factor bases, by the gcd rule. Leaves are processed 64 nodes at a time,
  and their bucket loads are prefetched together so that many cache misses overlap.
* **GPU** (`search_nodes` in `kernels.metal` / `kernels.cu`): prefixes of the outer digits are
  enumerated and pruned on the CPU. The GPU grid is prefixes × the last few digits, one thread per
  node. Candidates are written to a buffer and fully tested by a second kernel (`check_cands`), so
  the rare full test does not stall the other threads of a SIMD group.

### v2 engines

* **CPU** (`engine2_cpu.cpp`): each worker thread takes whole batches. It counts, scans and
  scatters the batch's middles into a bucket table, then walks the batch's nodes.
* **GPU** (`gpu_metal.mm` + `kernels.metal`, `gpu_cuda.cpp` + `kernels.cu`; same structure, same
  `core.h`). Per batch:
  1. *Pass 1* (`v2_bpart`): one thread per `b1` walks its range of `B2`. For each middle it
     computes the bucket and its region (`Q^j` consecutive buckets, a few thousand regions per
     batch). It reserves a place with an atomic on the region's counter and appends the entry plus
     its bucket. Each thread keeps 8 appends in flight.
  2. *Pass 2* (`v2_bsort_slots`): one threadgroup per region counting-sorts it by bucket in
     threadgroup memory and writes the *slot table*: each bucket is one aligned 64-byte line of
     8 entries. Fuller buckets keep 7 entries and a marker pointing into an overflow area.
  3. *Outer kernel* (`v2_agenw`): each lane takes one `A_hi` piece. The nodes of a SIMD group's
     32 pieces are dealt evenly over its 32 lanes. For each node: window values, pieces, key, one
     slot probe, check digits, stage-1 test, and deferral of survivors.
  4. *`v2_check`*: full rebuild and palindrome test of the deferred candidates.

  Two sets of batch buffers alternate, so one batch builds while the other probes. On macOS a
  display GPU kills long-running work, so Metal command buffers are sized to about 0.25 s of GPU
  time and a failed one is re-run in halves. A region or overflow area that overflows (expected
  about never, since capacities sit 7σ above the mean) makes that batch rebuild the old way: count,
  scan, scatter.

### Run-time specialization

The GPU kernels are compiled at run time, from `core.h` plus the kernel file embedded in the
binary: Metal uses `newLibraryWithSource`, CUDA uses NVRTC for the device's own architecture. The
constants of the current search (`Q`, `P`, `c`, `ρ`, key and check-digit counts, …) are baked in as
`#define`s, so `Q = 2` digit operations become constant shifts and masks and loops unroll. One
compiled module is cached per parameter set. Host and device share the `Params` layout, which is
checked at startup. If a kernel fails to compile, dbpal falls back to the CPU and prints
`# engine: cpu`, which test scripts must check.

### Multi-machine runs

Either `campaign.py` (claims plus a hub that merges logs) or `tools/runq.sh` (one editable queue of
part numbers per machine). See *Next steps* §3. A part's result depends only on its plan, so
machines with different GPUs and builds can share a length, and a binary can be swapped between
parts.

## Engines and performance

### CPU

The CPU engines use all cores: v1 with the prefetching walker, v2 with whole batches per thread.
They are the reference for `tests/cmp_engines.sh` and the fallback without a GPU. The planner's
calibration (measured on an M4 Max) puts its 14 CPU cores at 1.5–2.8 ns per v2 node and 2.65 ns per
v1 node. Its GPU does 0.26 ns per v2 node and 0.2–1.2 ns per v1 node, depending on table size, so
the CPU is about 5–15× slower. For example, the log has the CPU v2 engine on bases 5 & 7 at
5.9·10⁷ nodes/s.

### Metal (Apple GPUs)

* Memory is unified: tables are built in shared buffers and never copied.
* Apple GPUs have no native 64-bit integer multiply. Digit arithmetic for a `Q` that is not a power
  of two (all base-10 pairs) is therefore emulated, and an M2 Ultra is only about 0.35× a Spark
  there. With `Q = 2` everything is shifts and masks, and the Macs are fastest.
* A 64-bit `x / constant` (or `%`) compiles to a software division: on the M4 Max about 200 ps per
  operation, against 4.3 ps for a multiply-high by a precomputed reciprocal (`fdiv`) and 0.4 ps for
  a 32-bit division by a constant. The kernels never use 64-bit `/` or `%`.
* Probes are bound by random memory reads. `tools/gpu_randread.mm` measures the M4 Max GPU at about
  4.2·10⁹ random 64-byte lines/s in a 256 MB buffer, 2.5·10⁹ at 1 GB, 2.1·10⁹ at 2 GB and 2.0·10⁹ at
  4 GB. An aligned read of 8 to 64 bytes costs the same. A read that spans two 64-byte lines costs
  about twice as much, which is why the slot table aligns every bucket to a line.
* The M2 Ultra (two dies) is about 1.7× slower with the slot table, so it runs with
  `DBPAL_V2SLOTS=0` and `DBPAL_V2MASK=0`.

### CUDA (NVIDIA)

* The CUDA engine uses the driver API and NVRTC, with a kernel structure that mirrors Metal's.
* On integrated GPUs (GB10 in the DGX Spark), the big v1 table lives in managed memory: random reads
  over gigabytes run about 35× faster than from `cudaMalloc` memory there. For v2, managed memory
  did not help.
* A Spark is 1.3–1.6× an M4 Max on base-10 pairs (native 64-bit multiply). On bases 2 & 3 it is
  about 0.7× after the Oct 2026 changes. The slot table plus the pass-1 change gave it 33%.
* Separate-memory cards work too: the tables are built on the CPU and copied to the card. Two RTX
  A5500s (Ampere, 24 GB) ran length 125 at about 3,910 s per part, 1.17× the M4 Max. They run at
  their 230 W power limit with the memory controller only partly busy, so they are compute-bound.

### Measured

A060792 length 121 (`dbpal4`, plan `v2 k=31 khi=14 h1=11 r=20`), seconds per 1/64 of the length:

| machine | GPU | s per part |
|---|---|---|
| MacBook Pro, M4 Max (32-core GPU, 36 GB) | Metal | ~1,660 |
| DGX Spark (GB10, 128 GB) | CUDA | ~2,380 |
| MacBook Pro, M5 Pro (20-core GPU, 64 GB) | Metal | ~2,610 |
| Mac Studio, M2 Ultra (60-core GPU, 64 GB) | Metal, no slot table | ~2,850 |

All five together searched length 121 in about 10.5 hours (45 GPU-hours). Length 123 holds 3× as
many middles and takes 2.3–2.8× as long per part, depending on the machine (M4 Max ~4,060 s,
Spark ~5,510 s, M5 Pro ~6,380 s, M2 Ultra ~8,120 s); all five searched it in about 21 hours
(100 GPU-hours).

A060792 length 125 (plan `v2 k=32 khi=16 h1=13 r=23`), seconds per 1/64 of the length:

| machine | GPU | s per part |
|---|---|---|
| mathx, RTX A5500 (24 GB), each of two | CUDA | ~3,910 |
| MacBook Pro, M4 Max | Metal | ~4,580 |
| DGX Spark (GB10) | CUDA | ~6,520 |
| MacBook Pro, M5 Pro | Metal | ~7,190 |
| Mac Studio, M2 Ultra | Metal, no slot table | ~9,700 |

With this plan length 125 costs only 1.0–1.2× length 123 per part, depending on the machine (the
planner had predicted 2×). For comparison, the CPU engine on 32 Xeon threads of mathx does about
8.5·10⁷ nodes per second, 1/29 of one A5500.

The same lengths on the M4 Max before and after the Oct 2026 GPU work:

| A060792 length | before | after |
|---|---|---|
| 105 (whole length) | 4,432 s | 1,488 s (an early Oct 20 build, before the last four steps) |
| 113 (whole length, from part 13/16) | ~37,100 s | ~13,800 s |
| 119 (1/64 of the length) | 2,282 s | 1,124 s (before the last three steps) |

Where the time goes now, per 1/64 of a length on the M4 Max:

| length | build (2 passes) | node arithmetic | table probes | stage-1 tests |
|---|---|---|---|---|
| 121 | ~490 s | ~160 s | ~1,000 s | ~0 |
| 123 (test plan with `r = 21`) | ~1,790 s | ~580 s | ~2,380 s | ~0 |

At length 123 the build is a larger share, because the middles triple while the nodes stay the
same (`k = 31` for both lengths). The 2 GB batch tables of the test plan were also read more slowly
than 1 GB ones, which is why production uses `r = 22`.

The probes run at the random-read limit of the GPU, so further gains have to come from touching
less memory per probe or per middle.

## Optimizations

The Oct 2026 GPU work, in the order it was done. Each step was profiled with `DBPAL_V2PROF` (1 =
table build only, 2 = pass 1 only, 3 = no table access, 4 = no stage-1 test, 6 = bucket offsets
only), checked with `selftest2` on both GPU types, and re-validated at scale before going into
production.

| change | idea | measured effect |
|---|---|---|
| two-pass region build | append to a few thousand fixed-capacity regions, then sort each region on-chip, instead of counting and scattering randomly into millions of buckets | table build 1,058 → 327 s per 1/64 of length 119 |
| stage-1 test from a small table | per-`b1` top-window values (`recB1t`, 16 bits when they fit) instead of full multi-limb numbers | 2,282 → 1,923 s per 1/64 of length 119 (with the old build) |
| balanced outer kernel | each SIMD group deals its pieces' nodes evenly over its lanes | 1,287 → 1,144 s (−11%) |
| window coordinates | node arithmetic on 64-bit window values plus the low limb, interval widened by at most one unit | −15% at length 121 on the M4 Max, −23% on the M2 Ultra, 6–8% elsewhere |
| slot table | one aligned 64-byte line per bucket, so one random line per probe | −10% on the M4 Max; with the next row, −33% on the Sparks; +70% on the M2 Ultra, so off there |
| pass 1 with 8 appends in flight | issue the atomics of several appends before waiting for any | pass 1 −32% |
| 16-bit bucket offsets, 16-bit stage-1 table, bucket masks | smaller first lookup; skip buckets without a matching check digit | about 2% each; masks cost 10% on the M2 Ultra |
| planner and memory model recalibrated, `--mem` with `--part` | the old model chose a plan about 10× slower at length 119 | right plans by default |
| batch sizes from rotated rows | the exact size of every batch table (it sets the buffer size) as rotated copies of one small per-residue row, instead of `nB1` lookups with three 64-bit divisions for every batch | part start-up at length 125: ~9 min → 9 s on mathx's Xeons, ~2.5 min → 8 s on the M2 Ultra |

Tried and dropped: larger `r` (smaller tables but more batches), an outer kernel driven by `A_lo`,
more threads per `b1`, managed memory for v2 on GB10, `k = 30` or `32` at lengths 121 and 123, and
`h1 = 13`. Each of these was slower.

### Base-10 pairs (Oct 31 2026)

A046479–A046484 pair base 10 with bases 11–16:
- (10,11) and (10,13) use v2 with `Q = 10`.
- (10,12), (10,14) and (10,15) use v1 with `Q = 10`.
- (10,16) uses v1 with `Q = 16`.

With `Q = 10` the check digits filter almost nothing (`s` is about `rt`), so digit arithmetic and the stage-1 test dominate. On Apple GPUs that arithmetic is the slow 64-bit kind.

| change | idea |
|---|---|
| stage-1 range test (`v2_stage1_w`) | Per probe: the top `rt` digits of `T` and one division. Per entry: only the check digits are reversed, and a range comparison replaces the shared-prefix test. 30× fewer candidates pass. |
| 32-bit digit reversal (`rev_digits32`) | For `Q` not a power of 2, reverse 32-bit pieces with 32-bit divisions by constants. |
| constants baked in (`SPEC_QP_*`) | The powers of `Q` at the hot digit positions are `#define`s, so dividing by them is dividing by a constant. |
| fewer divisions | Shared prefix with one division instead of two, conditional subtractions instead of 64-bit `% Qr`, a probe's digit fields in one pass, 32-bit `b2` in `v2_rebuild`. |
| b-major pass 1 | 32 adjacent lanes per `b1` when its run of `B2` entries is long (about 200 for base 10), so their reads coalesce (`DBPAL_V2BMAJOR`). |

On 1/1024 of (10,11) length 51 this took the A5500 from 108.65 to 83.74 s, and the M4 Max from 278.69 to 212.24 s.

The new digit reversal first slowed the table method (v1). Two fixes:
- **Shift loop for power-of-2 `Q`.** There the 64-bit chunk loop is all shifts, and the 32-bit splits only added branches. They had made (10,16) 6% slower on CUDA and 30% slower on Metal. `rev_digits` now takes the 64-bit loop.
- **Segment loop unrolled (`SEG_UNROLL`).** The bigger reversal code stopped NVRTC from unrolling `node_requests`' segment loop. `search_nodes` shrank from 4,192 to 2,528 instructions and lost 1–6%, depending on the pair. It is now unrolled explicitly; this is neutral on Metal.

v1 seconds of GPU time on an RTX A5500 (kernels cached; the mean of two runs or more):

| pair, length | before the pass | after |
|---|---|---|
| (10,12), 41 | 38.3 | 38.0 |
| (10,14), 39 | 17.5 | 17.2 |
| (10,15), 47 | 29.9 | 29.9 |
| (10,16), 47 | 89.3 | 90.1 |

On the M4 Max, (10,16) length 45 runs in 22.4 s before and 22.8 s after, against 29.5 s with the 32-bit splits. (10,12) is unchanged within the laptop's run-to-run noise.

Tried and dropped:

| idea | result |
|---|---|
| a per-block shared-memory copy of `Params` on CUDA, so per-thread `qpow[s]` reads avoid constant-cache serialization | no change |
| the 64-bit reversal for `Q = 10` | v2 12% slower on CUDA, v1 4% slower on Metal |
| `khi = 7`, `h1 = 6` plans | 3% slower on CUDA, slower on Metal |
| `r = 5` plans | out of memory on 24 GB cards, 5× slower on the 36 GB laptop |
| `AGEN_MINB` 4 or 5 | register spills |

Timing pitfalls:
- The first run of a kernel variant on a machine includes 4–5 s of NVRTC compilation; later runs reuse a cache.
- Two jobs on mathx's two cards disturb each other by up to ±5%.
- The laptop's GPU varies by ±10% from run to run.

So compare variants on one card, interleaved, with a warm-up run each.

Test-only switches (`selftest2` runs every path): `DBPAL_V2RCAP` (0 = old build, small values force
region overflows), `DBPAL_V2OVFCAP` (forces overflow-area overflows), `DBPAL_V2FAST`, `DBPAL_V2WIN`,
`DBPAL_V2SLOTS` and `DBPAL_V2MASK` (switch the stage-1 table, window path, slot table and bucket
masks off), `DBPAL_V2CB` (narrow check field) and `DBPAL_V2BCOUNT_CHECK` (recomputes every batch
size the old way and compares).

Kernel switches for measurements:
- `DBPAL_CUDA_DEFINES` and `DBPAL_METAL_DEFINES` take `NAME=VALUE;...` and add `#define`s to the kernel source. Examples: `REV_CHUNK64=1` (the 64-bit reversal for every `Q`), `SEG_UNROLL=` (no unroll), `NODES_MINB` and `AGEN_MINB` (CUDA occupancy).
- `DBPAL_CUDA_DUMP=file` writes the NVRTC cubin, for `cuobjdump -sass`.
- With `-v`, the CUDA engine prints the registers and spills of its hot kernels.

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
* GPU self-tests must actually run on the GPU. A kernel that fails to compile makes dbpal fall back
  to the CPU, so test scripts check the `# engine: gpu` line.
* Before a new build searches unknown ground, it re-finds known terms at full size. In Oct 2026 every
  build used for A060792 lengths 121 and 123 re-found a(20) in part 13/16 of length 113, on Metal
  and CUDA and with 3 and 4 limbs. One build also re-found a(18) in a whole run of length 105.

## Files

    src/core.h          shared CPU/GPU arithmetic and per-node logic (v1, v2, window path, slot table)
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
    tools/runq.sh       per-machine queue of --part numbers for one long length (editable, stoppable)
    tools/gpu_randread.mm  Metal microbenchmark: random-read throughput by access size and buffer size
    submissions.md      proposed OEIS edits (regenerated; see Next steps)
    tests/              run_all.sh (make test), cmp_engines.sh, oeis_families.py, limbs.py
    results/            b<B1>_<B2>.tsv results, search_log.jsonl (certified search bounds), bfiles/
