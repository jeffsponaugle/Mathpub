# A400000 (city-building sequence) — programs

a(n) = the least h such that a building of height h at position n sees exactly h earlier buildings
(R. Sigrist: every earlier building keeps its horizon slope; building i is visible from (n,h) iff
h >= level_i(n); a(n) = least h with #{i : level_i(n) <= h} = h).

## Generators (all write the same checkpoint format, so any can resume another's run)

| program | what's new | speed (M4 Max laptop) |
|---|---|---|
| `ref.c` | reference: every sight line evaluated every step (Sigrist's C++ method) | 5.8 µs/term |
| `city.c` | tiers by level; only lines near the searched height are touched | 48 ns |
| `city2.c` | + checkpoints, sequence output, verify mode (`-a/-b/-v`) | ~55 ns |
| `city3.c` | + memoized runs of terms <= 64 between taller steps | ~9 ns |
| `city4.c` | + second memo level (<= 192), O(1) replay of the FNV hash | ~2.6 ns |
| `city5.c` | + 128-bit-safe arithmetic, height cap HMAX up to 2^24, 4-byte escape | ~5.4 ns (cap 2^20) |
| `city6.c` | + expiry-time top tier, lazy hash tables | ~3.7 ns |
| `city7.c` | + replayed runs leave top-tier lines as lazy blocks; slim checkpoints | ~1.9 ns |
| `city8.c`, `city9.c` | + precomputed exits for the two tiers below the top | ~1.7 ns |
| `city10.c` | + exact-size memo entries, true memory accounting, keep-the-hot eviction | ~1.7 ns, 6 GB RSS |
| `city11.c` | experiment: tier-6 lines in blocks too — correct but 2x slower; not used | |
| `city12.c` | city10 with the 64/128-bit switch at 2^17: exact for n < 2^46 (city10: 2^44); production 10.35T–16.38T | ~1.7 ns |
| `city13.c` | the switch at 2^16: exact for n < 2^47 ≈ 1.4·10^14; production since 16.38T, target 10^14 | ~1.7 ns |

**Single-file archive and viewer: `mka4z.py`, `A400000_view.c`.** `mka4z.py` packs the production chunks
(unchanged), with an index, into one `.a4z` file. The index holds each chunk's offset, size, and the running FNV hash
and sum at its end, taken from progress.log. The file also carries a table of every height (first index, count, from
the final checkpoint) and the records. `A400000_view` prints any range from the file or from its URL (curl + HTTP
range requests): `A400000_view FILE A B [-f b|c|v] [-o OUT]`, plus `info`, `sum N`, `records`, `first H`, `heights`,
`verify [A B] [-j JOBS]`. Publication copies are in `release/` (README.md for hosting).

**Standalone program for others: `A400000_1T.c`.** The city13 engine (both memo levels, lazy blocks, precomputed
exits, O(1) replay statistics) as one heavily commented file, without checkpoints, chunk files or verification
mode. It writes a b-file or a comma list (`-o`, `-f b|c|none`, `-s START`) and a statistics file (`-S`: records,
first index and count of each height). It runs for n < 2^42 only, and in that range plain 64-bit arithmetic is exact,
so there is no 128-bit path. It checks itself three ways: `-t` compares the first terms with a direct computation from
the definition, a built-in table of production sums and hashes is checked at 10^k and at multiples of 2^30, and
`-m 0` runs it without the memo. Build: `cc -O3 -march=native -fno-math-errno -o A400000_1T A400000_1T.c -lm`
(macOS: `clang -O3 -mcpu=native ...`). It was validated against all 1,024 production hashes up to 2^40: 29 minutes on the Studio (1.59 ns/term,
11–12 GB) with its default cap HMAX = 2^19 − 1, which is 12% faster than 2^20 − 1 and exact for n < 2^42.

## Key optimizations

The computation is sequential: every term depends on all earlier terms, so it can't be split across
cores. All of the speed comes from doing less work per term. From the reference method to production
that is 5.8 µs → about 2.2 ns per term, roughly 2,600x faster. At the reference speed 10^13 terms would
take about 1.8 years; production does it in about 6 hours.

1. **Sight lines, not geometry** (R. Sigrist's formulation; `ref.c`). Each earlier building keeps one
   sight line through its top. Building i is visible from (n, h) exactly when
   h >= level_i(n) = ceil(a_i + s_i·(n − i)), so v(h) is a count and a(n) is the least h with v(h) <= h.
   After each step the lines of the visible buildings pivot through the new top. A rising line above the
   height cap can never be seen again and is dropped. This is the baseline: it still evaluates every live
   line at every step.
2. **Tiers by level** (`city.c`, 5.8 µs → 48 ns). Terms are almost always small: 64% are 1 or 2 and
   99.95% are below 100, so the search almost never needs lines with a high level. Lines are kept in tiers
   by their current level (<= 8, 24, 64, 128, 192, 768, 4096, cap). Only tier 0 (level <= 8) is touched
   every step, and its levels advance incrementally as Q + R/dn with no division. Higher tiers are read
   only when the search climbs into them, and lines move between tiers lazily during periodic maintenance.
   Falling lines wait in a list ordered by the step at which they drop into tier 0.
3. **Memoized runs** (`city3.c`, `city4.c`, 48 → 2.6 ns). After a step taller than B, the next run of
   terms <= B depends only on a small key: the tier-0 lines plus the few falling lines that drop to <= B
   within a window W, in coordinates relative to the start of the run. Every other line stays above B for
   the whole run and can't affect it. So each run, with its terms and the sight lines it leaves behind, is
   computed once and replayed whenever its key comes back, which happens constantly. There are two levels:
   B = 64 (W = 4,096) and B = 192 (W = 65,536). A level-2 miss is computed by running the engine itself on
   just the key lines, with level-1 replays inside it. A replay is used only if no line outside the key
   would drop to <= B before the run ends. In production about 99.99% of terms come from replays: about
   99.9% of level-2 lookups hit, and each hit replays about 16,000 terms on average. (The pictures show the
   same thing from the outside: a tall building restarts the city.)
4. **Replays in constant time** (`city4.c`). A replay updates the run statistics without touching the
   terms. Sums, height counts and first-appearance offsets are stored with each memo entry. The running
   FNV-1a hash of all terms advances in O(1), because for terms below 256 the low 8 bits of FNV-1a evolve
   on their own: h → h·P^L + C[h mod 256], where C is filled lazily for each low byte that actually occurs.
5. **Exact arithmetic without big numbers** (`city5.c` … `city12.c`). Levels are exact ceilings of
   rationals. All products fit in 64 bits except for lines from very tall buildings (slope numerator
   >= 2^17), which take a 128-bit path, so the arithmetic is exact for n < 2^46. On Apple silicon plain
   64-bit division is fast. On the Xeon, where it is slow, a float reciprocal with an exact one-step
   correction replaces it.
6. **Skip work that can't matter** (`city6.c` … `city9.c`, 5.4 → 1.7 ns). Raising the height cap to 2^20
   after the giant record doubled the time per term, because many more lines stay live. Three changes won
   it back:
   * **Expiry times for the top tier** (`city6`): a rising line above level 4,096 is never evaluated
     again. The step at which it passes the cap is computed once, and it is dropped then.
   * **Lazy blocks** (`city7`): the top-tier lines a replayed run leaves behind stay inside the shared
     memo entry. They are copied out only if a search actually reaches the top tier, and whole blocks
     expire together.
   * **Precomputed exits** (`city8`, `city9`): for the two tiers below the top, the step at which each
     rising line leaves its tier is computed once, so maintenance needs no divisions.
7. **Memory** (`city10.c`). Memo entries are allocated at their exact size and their bytes are actually
   counted. Eviction keeps the most-used entries (use counts halve at each eviction). This cut RSS from
   about 43 GB to about 6–16 GB with the same hit rate.
8. **The pipeline around it.** One fast core computes: the Studio, at about 2.2 ns per term. A checkpoint
   every 2^31 terms holds the complete state in a format any build can resume. That made it possible to
   swap in faster binaries mid-run: eight swaps, each after proving bit-identical output from a
   checkpoint. The sequence is stored at 1 byte per term (escape codes for heights >= 255) and
   zstd-compressed on mathb, about 165 MB per trillion terms (one byte per ~6,000 terms; ZFS shrinks it another
   third on disk). Verification runs on mathb's 96 threads: a
   memo-free recompute of every segment, an independent plain verifier on samples, and first-principles
   hull checks of the giants. So checking never slows the generator.

## Building and running

Production build (Apple silicon): `clang -O3 -mcpu=native -fno-math-errno -DLEVEL_INT=1 -DHMAX=1048575
-DTIERS=24,64,128,192,768,4096 -DMAINT_MUL=16 -DMAINT_ADD=262144 -o city13 city13.c`
(on x86 drop `-DLEVEL_INT=1`: 64-bit division is slow there, a float reciprocal is used instead).

Run: `city13 -N <terms> -d <rundir> -c <checkpoint interval> -s [-r]`. Writes `rundir/progress.log`
(every 2^30 terms: hash, sum, max, mex, memo stats), `rundir/events.log` (every first appearance and
record), `rundir/ckpt/ck_<n>.bin`, and with `-s` the sequence chunks `rundir/seq/seq_<start>.u8`.
Built with `-DLEVELS=0` (no memo) and run as `-a ckptA -b ckptB [-v chunk|-]` it recomputes a segment
and checks it against checkpoint B and the stored terms.

## Verification and analysis

* `verify.c` — the independent plain verifier (no tiers, no memo): `verify -a A|0 -b B -H cap -s chunk|-`.
  `verify_x.c` / `verify_x2.c` are the same with the 128-bit switch at 2^17 / 2^16 (n < 2^46 / 2^47);
  mathb's `verify_h20x` is built from `verify_x2.c`, and its `city12v` links to the memo-free city13 build.
* `hullcheck.c` — a(n) from first principles via the upper convex hull of the stored terms.
* `analyze.py` — A399763, A399949/A399950, A397493/A400121, A399965 b-files from `events.log`,
  with a cross-check against published OEIS b-files.
* `seqtool.c` — `get` / `find` / `count` queries over the stored zstd chunks.
* `summary_data.py` — chart data (mex, distinct heights, records, sum/n, distribution) as JSON.
* `exp.c`, `exp2.c`, `reach.c` — the experiments that motivated the memo design.
* Pictures (run on mathb): `viz_data.py RUN OUT` (skyline, density map, first appearances, echo data from the
  checkpoints' cumulative counts and the chunks), `heat_render.py` (density map image), `giants.py` / `giants3.py`
  (run-ups and echoes of the 100K+ towers). The page itself: `results/viz/build_page.py` + `page_template.html`.

## Pipeline scripts

* `ship.sh` (Studio) — gzip + ssh each finished chunk to mathb, 4 in parallel, MD5-checked; mirrors
  checkpoints and logs. `recv2.sh` (mathb) — receives, stores zstd-compressed, tests, reports MD5.
* `verifyd2.sh` (mathb) — memo-free recompute of every segment + plain-verifier samples. `verifyd3.sh` (running
  since 07:57) is the same but switches to city12v / verify_h20x past n = 1.7·10^13; `vswap3.sh` restarted it.
* Verification cluster (since 2026-10-28): `verifyd4.sh` (mathb; verifyd3 with a cheap scan, memo-free jobs only
  below 2·10^13), `feedall.sh` (mathb; hands blocks of 16 segments >= 2·10^13 to helpers, re-sends missing files,
  copies their verdicts into run2/vstate) and `verifyc.sh RUN BIN JOBS` on each helper: mathc (10.1.30.22,
  /fast/a400000/run2, 44 jobs), matha (10.1.30.20, ~/a400000/run2, 44), mathg (10.1.30.26, ~/a400000/run2, 28)
  and mathb itself (/fast/a400000/helper/run2, 56). All helpers run `city13v`, checked against mathb on a known segment.
* `lapverify.sh` (laptop) — plain verifier on chosen run2 segments, results back to mathb.
* `health.sh` (laptop) — prints a line only when something looks wrong.
* `watchdog.sh` (Studio, in ~/a400000) — restarts the shipper, and the generator after non-fatal exits.
  `watchdog2.sh BIN N` takes the binary and target as arguments (running since the city12 swap, `swap12.sh`;
  now with city13 and N = 10^14 after `swap13.sh`).
