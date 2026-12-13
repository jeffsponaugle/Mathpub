# Extending A061955 and the "n divides concatenation of 1..n" families

Searching for new terms of OEIS [A061955](https://oeis.org/A061955) and its
cross-referenced families, using an O(b·log²n)-per-n evaluator instead of the O(n)
direct computation used for the published data (most of which stops at 10^7, 2011).

New terms, what OEIS still needs, and the edits to make: **[submissions.md](submissions.md)**; b-files in `bfiles/`.
Refresh it after OEIS changes with `./oeis_status.py --fetch && ./oeis_status.py`.

**Result:** all 96 reversed-digit sequences searched completely to 10^11 (Oct 4 2026), the
four base-2 ones (A061955, A029519, A029495, A061931) to 10^12 (Nov 1 2026), and the other 92
to 10^12 as well (Nov 11 2026; the search is finished): 1,517 new terms
in all, 302 of them above 10^11 (in 90 sequences; four of those in base 2: A029495 a(8), a(9);
A061931 a(25); A029519 a(12)). Base-2 edits to 10^11 were approved Oct 22, edits to
A029496–A029515 on Nov 3–10 (with bounds below 10^12), and complete edits at 10^12 to
A029516–A029518 and A029520–A029528 on Nov 14, and A029529 on Nov 27: as of Dec 7 2026 those 13
are done. Another contributor, Dev Ambaram-Barth, extended A061954 (to a(26), < 8·10^8) and A061978
(to a(33), < 1.2·10^10) on Dec 6, approved Dec 7, and proposed a(25)–a(29) of A029542 (reviewed,
not yet approved); all those terms agree with ours, and our edits build on theirs (EXTENSIONS from
the first term after theirs). `submissions.md` lists what each of the 83 others needs.
Every new term was confirmed by direct evaluation, and the search
reproduces every published term (including the four existing OEIS b-files) exactly.
54 sequences now need a b-file because their full list no longer fits in DATA (260 characters as OEIS shows it);
12 of those b-files are in OEIS and complete (A029505, A029508–A029512, A029515–A029518, A029524,
A029528), and 42 are still to upload (35) or replace (7).

## The sequences

Each family has 24 members, base b = 2..25 (A-number = first + b − 2).
"Left" concatenation writes n … 2 1, "right" writes 1 2 … n.

| tag | family | concatenation | digits of each k | published search limit |
|---|---|---|---|---|
| Rn | A029447–A029470 | right | normal | (no `more`; full lists) |
| Ln | A029471–A029494 | left | normal | 3·10^10 (2024); A029471 10^11 (Aug 2026) |
| Rk | A029495–A029518 | right | reversed, zeros kept | 10^7 (2011); A029495 10^8 (GPU, Apr 2026) |
| Ld | A029519–A029542 | left | reversed, least significant zeros dropped | 10^7 (2011) |
| Rd | A061931–A061954 | right | reversed, zeros dropped | 10^7 (2011) |
| Lk | A061955–A061978 | left | reversed, zeros kept | 7·10^6–10^7 (2011) |

The four reversed-digit families (96 sequences) are the targets; the normal-digit
families are only used to cross-check the machinery against well-studied data.

## Technique

Write V(n) for the concatenation as an integer. We need V(n) mod n for every n, and
the modulus changes with n, so nothing carries over from one n to the next. Direct
evaluation is O(n) per n, which caps a search near 10^7.

* **String monoid.** A digit string is kept mod q as (V, X) = (value, b^length).
  Concatenation is (V1,X1)·(V2,X2) = (V1·X2 + V2, X1·X2).
* **Blocks and aligned ranges.** Words are grouped by digit count D. In an aligned range
  k = P + m, 0 ≤ m < b^j, the values are val(P) + s·v_j(m). Here v_j is the j-digit
  reversal (s = b^(D−j)), or m itself for normal digits. The lengths depend on m only,
  except for m = 0 in the zeros-dropped families, where the count of trailing zeros
  comes from P.
* **Digit recurrence.** The words m = 1..b^j−1 (the "interior" I_j) are summarized by
  A = Σ b^position, B = Σ v_j(m)·b^position, X = b^length and G = A + X. Splitting m on
  its top digit gives a closed recurrence using the powers of μ = X·b^(word length):
  `X' = μ^(b−1)X, G' = P·G, B' = P(bB+X) + QG − bX'` (left; right is `B' = bPB + SG`),
  with P = Σμ^t, Q = Σtμ^t, S = Σ_{t≥1} t·μ^(b−1−t). So a complete block of D-digit
  words costs O(b·D) multiplications, and V(n) mod n costs about (b+3)·D²/2, with
  D = log_b n.
* **Zeros kept.** All words in a block have the same length, so the full sets
  m = 0..b^j−1 obey a cheaper recurrence in y_j = b^(D·b^j). In base 2 that is
  3 multiplications per step (G' = G(1+y), R' = 2R(1+y) + yG, y' = y²). Zeros dropped
  costs 4 per step in base 2, with μ_j = 2·(2^(D−1))^(2^j) taken from a squaring chain.
* **Last block.** The final partial block [b^(D−1), n] is cut along the digits of n+1
  into aligned ranges. At each digit position the ranges t ≥ 1 are summed in closed
  form from the same powers; the range starting at Q_j itself (t = 0) is added
  separately.
* **Arithmetic.** Odd moduli use 64-bit Montgomery multiplication. Even n = 2^s·q are
  tested mod 2^64 first, which is cheap and rejects most of them, then mod q. Four
  moduli are evaluated in lockstep for instruction-level parallelism. Base-2 kernels
  and general-base kernels (with a shallow product tree for the powers) are both
  hand-specialized.
* **AVX-512 floating-point engine (default on x86).** For n < 2^43 residues are held as
  exact integers in doubles: h = a·b, l = fma(a, b, −h) is the exact low part,
  q = round(h·(1/n)), r = fma(−q, n, h) + l. For |a|, |b| ≤ 4n the quotient is never off
  by more than 1, so |r| < 0.52n and every intermediate is an exact integer below 2^53;
  sums are re-reduced before they can exceed 4n. Eight moduli go in one zmm register
  (AVX2+FMA: 4, NEON: 2), with per-lane masks where the digits of n differ in the last block. It runs
  2.6–6× faster than the 64-bit Montgomery integer engine on the Xeons (which do only one
  64×64→128 multiply per cycle); `-x 0` selects the integer engine.
* **Prefilters** from the last word. Left: V ≡ 1 (mod b), so gcd(n, b) = 1.
  Right, reversed: V ≡ rev(n) (mod b^len(n)), so gcd(n, b^len(n)) must divide rev(n).

Cost per n at 10^10 is about 0.5–2 µs on one Apple performance core, depending on
family and base, versus about 10^10 operations for the direct method.

## Files

| file | purpose |
|---|---|
| `concat.c` | the search tool: all 6 families, bases 2..36, multithreaded; integer and AVX-512/NEON engines |
| `brute2.c` | independent reference from the definition; `-v N` verifies one large N on all cores (`-V N`: the original plain path) |
| `vrun.sh` | `vrun.sh FAM B N`: `brute2 -v N` with that machine's search paused meanwhile (resumed on any exit); `collect.py --verify` runs every check through it |
| `run_jobs.sh` | runs a queue file of `A-number LO HI` jobs; resumable, skips finished jobs (`done_LO_HI` markers) |
| `run_pool.sh` | runs jobs from a pool shared by all boxes (atomic claims on mathb) |
| `work.sh`, `restart.sh` | a box's whole workload (own queue, then the pool), and how to (re)start it |
| `jobs_base2_1e12.txt` | the base-2 pool over [1e11, 1e12) (done) |
| `jobs_general_1e12.txt`, `pool.conf` | the general-base pool over [1e11, 1e12), and which pool/coordinator `work.sh` uses |
| `validate.sh` | checks a build: brute2 vs concat (`res`, `resl`, `resv`) for all 144 sequences, n < N |
| `collect.py` | pulls results from all machines, checks them against OEIS, verifies new terms, writes `bfiles/` |
| `newterms.py` | lists every new term found above 10^11 (index once the range below is complete, brute-force status, machine, first seen); keeps `results/new_terms.tsv` |
| `watch/` | `ssh_to.sh NAME [CMD]` runs a command on math1, mathi, math2 or math3. `resolve.sh NAME` finds math2/math3's current address (mDNS, or the last address seen, kept in `hosts.cache`); collect.py, newterms.py and the watcher connect by that IP, checking the `.local` name's host key. The run's watcher: `sh watch/watch_general.sh` polls the machines every 20 min and exits with a message when a round completes, a machine stops, goes unreachable or stays paused; `parked.txt` lists machines idle on purpose (kept in the project because macOS clears /tmp of files untouched for 3 days) |
| `make_edits.py` | writes the EXAMPLE (`%e`) and Python PROG (`%o`) blocks of `edits/` for all 96 sequences from `bfiles/` (A029496's are hand-written). It runs every program and recomputes every example before writing. Re-run it after the b-files change, then `./oeis_status.py` |
| `oeis_status.py` | checks what OEIS shows now (`--fetch` downloads entries, revision histories, b-files) and writes submissions.md with a status per sequence: 🔴 not started, 🟡 partly done, 🔵 in review, 🟢 done. Each edit is written field by field as copy-and-paste boxes for the OEIS edit form (NAME, DATA, COMMENTS, LINKS, EXAMPLE, PROG, KEYWORD, EXTENSIONS), each labelled with what to do. Each example sits on one line, since OEIS joins an example's lines and a pasted line break can lose a space (A029503's “divisibleby”); a published copy of our example with a stray A-number or a lost space is flagged with a fix box. It follows what the OEIS editors asked for on the published edits (their comments are in each sequence's history): DATA holds the first terms within 260 characters *as OEIS shows them*, spaces and commas included (M. S. Branicky on A029501 and A029507; a list of up to 270 stays whole rather than needing a b-file for a term or two, and an approved DATA of up to 270 is left alone), and the b-file has the rest; keyword `more` is removed once DATA is full; examples are not signed (A029497); names use k (“Numbers k such that k divides …”), as on the published edits; a new b-file needs no LINKS box, since the upload writes its own line (“Jeff Sponaugle, Table of n, a(n) for n = 1..N”); EXTENSIONS read “a(K) onward from …” when there is a b-file (so later terms need no new line), “a(K)-a(M) from …” otherwise |
| `check_oeis.py` | an independent check, without `oeis_status.py`'s logic, of each published entry in `data/oeis_now/` against our final lists and `edits/` (terms, DATA or b-file complete, the 10^12 comment, EXAMPLE, Python PROG, keyword, name, credit, nothing pending in review), and of the boxes in submissions.md; run it after `./oeis_status.py --fetch && ./oeis_status.py` |
| `data/oeis_now/` | OEIS as last fetched by `oeis_status.py --fetch` (entries, histories, b-files) |
| `edits/<A-number>.txt` | hand-written extra lines (comments, examples, `%o` programs) for a sequence; `oeis_status.py` adds them to its proposed edit and checklist until they appear on OEIS. An example's `%e` lines and a program's `%o` lines are each kept or dropped as a whole, and each is also shown as plain text for its box (EXAMPLE, PROG) of the edit form (A029496 has both) |
| `jobs_<machine>_all.txt` | the queue each x86 box is running |
| `data/oeis/` | the 144 OEIS entries (text format) the results are compared against |
| `data/oeis_bfiles/` | the 4 existing OEIS b-files (A029512, A029515, A029518, A061951; Lars Blomberg, terms below 10^7) |
| `bfiles/bNNNNNN.txt` | new b-files for all 96 reversed-digit sequences: every term below 10^11, OEIS format |
| `results/final_collect.txt` | the last complete collection (all machines, Oct 4 19:51); `collect.py --snapshot` rebuilds from it |
| `results/verified.json` | brute-force verification record for every new term |
| `a061955.c`, `brute.c`, `check_small.py` | first A061955-only tools (special-purpose searcher, O(n) C and big-integer Python references) |
| `gpu_concat.metal` | Metal kernel prototype for the base-2 families (not yet used) |

```
cc -O3 -mcpu=native -ffp-contract=off -o concat concat.c -lpthread     # Apple silicon / ARM
gcc -O3 -march=native -ffp-contract=off -o concat concat.c -pthread    # x86-64 Linux (AVX-512 if available)
cc -O3 -o brute2 brute2.c -lpthread

./concat search A029519 1 10000000000 -t 14 -o runs/A029519   # SEQ LO HI
./concat search Ld:2 10000000000 100000000000 -o runs/A029519   # TAG:BASE form, next decade
./concat res A061955 2323794751 2323794752                   # V(n) mod n
./brute2 Lk 2 -v 2323794751                                  # independent check
```
`search` appends hits to `<dir>/hits_<A-number>.txt` and keeps
`hits_<A-number>.txt.progress` = the contiguous range finished so far (restart from there).
On a new machine: build, run `./validate.sh` (must print 144/144), then
`setsid nohup sh run_jobs.sh JOBFILE THREADS &`. Collect with `./collect.py --verify`.

## Validation

* `brute2` vs `concat` (scalar and 4-lane paths): every residue V(n) mod n equal for all
  n ≤ 1500, all 6 families × bases 2..25 (144 sequences), re-run after every kernel change.
* 7,800+ structured spot checks up to 3·10^6 (b^k ± 1, c·b^k, many trailing zeros, random).
* Lane path vs scalar path: residues equal for 400 consecutive n near 10^10, all 96 sequences.
* Search mode vs OEIS: hits on [1, 2·10^6] equal the published terms for all 144 sequences.
* Every new term is re-checked by direct O(n) evaluation (`brute2 -v`, `brute`).
* The same validation (`validate.sh`, now including the AVX-512/NEON path) passed on every
  machine before it ran searches.
* Every new term is confirmed by `brute2 -v` (results/verified.json); a sample was also
  re-checked through brute2's plain per-word path.
* `brute2 -v` (Nov 2 2026) stays a word-by-word evaluation of the definition but no longer
  divides: each word comes from the previous one, using only the carry over the trailing
  digits. The left families walk k downward, so every step appends one word on the right
  (V ← V·b^len + w). Each step is reduced with a double-precision quotient estimate and an
  exact 64-bit remainder (n < 2^43), and each thread runs 4 ranges side by side. On math1
  it is 16× faster than before (192627388223: 45 s instead of 735 s); on mathi 8×. It
  checks itself while it runs: one step in 65536, and both ends of every range, are
  redone the plain way (word rebuilt from its digits, `%` reduction). Any difference stops
  it with exit code 2. Before it was installed:
  * the reduction matched `%` on 10^8 random cases;
  * the incremental words matched `word()` up and down, on [1, 2·10^6), around every
    power of b up to 2^43, and near 10^12 (2,256 ranges, 144 sequences);
  * the new path agreed with the plain mode for every n < 3000 (144 sequences) and with
    the original `-v` on 288 random n up to 3·10^7 (1–16 threads);
  * all 1,238 known terms in [10^5, 2·10^9) gave 0;
  * on math1 and mathi, the 4 base-2 terms above 10^11 gave 0 again, and
    192627388221 and 314386745821 gave the same residues as `concat res`. `collect.py` reports any contradiction
  with OEIS (a published term missed inside the searched range, or an extra hit below the
  largest published term); there have been none.

## Machines and runs

All searching runs on the three Linux x86 boxes (user `jbs`, `~/src/math/A061955`, gcc 13,
`-O3 -march=native`, AVX-512 engine, validated 144/144 before use). Each box runs
`work.sh MACHINE THREADS` at `nice 10`, which does two things in order:

1. `run_jobs.sh jobs_<machine>_all.txt` -- the box's own queue (static split): the rest of
   the 92 general-base sequences to 10^10, then to 10^11 (mathb also runs the base-2
   sequences to 10^11 first).
2. `run_pool.sh jobs_base2_1e12.txt` -- the shared base-2 pool (disabled, see the plan
   section): A061955, A029519,
   A029495, A061931 over [10^11, 10^12) in 36 pieces of 10^11. A box claims the next piece by
   creating `~/src/math/A061955/pool/claims/<A>_<LO>_<HI>` on mathb (atomic `mkdir`;
   mathd and mathg do it over ssh), so whichever box frees up first takes the next piece.

| machine | hardware | own queue |
|---|---|---|
| mathb `10.1.30.21` | 2x Xeon Platinum 8268, 48c/96t | base-2 to 1e11; 18 general [1, 1e10); 40 general [1e10, 1e11) |
| mathd `10.1.30.23` | 2x Xeon Platinum 8168, 48c/96t | 53 general [1, 1e10); 37 general [1e10, 1e11) |
| mathg `10.1.30.26` | 2x Xeon Gold 5315Y, 16c/32t | 20 general [1, 1e10); 15 general [1e10, 1e11) |
| math1 `10.1.30.2` | 2x Xeon E5-2699 v4 (Broadwell), 44c/88t, AVX2 (no AVX-512) | Oct 31–Nov 1: base-2 [1e11, 1e12) (done). Nov 1–2: general-base pool (below), 48 pieces. Parked Nov 2 17:30 – Nov 4 08:28 PST (user request); back on the general-base pool, claiming from mathi. **Parked again since Nov 6 22:07 PST** (user request; stopped after A029503 [5e11, 6e11)); restart with `sh restart.sh math1 88`. While parked, run checks without it: `VERIFY_HOSTS=jbs@10.1.30.28,jbs@math2.local,jbs@math3.local ./collect.py ... --verify` (vrun.sh pauses every process named `concat`) |
| mathi `10.1.30.28` | 2x Xeon Gold 5315Y (Ice Lake), 16c/32t, AVX-512 | Nov 1: base-2 [1e11, 1e12) (done). Since Nov 1: general-base pool (below); ~0.77x math1. Claim coordinator since Nov 2 17:35 PST (it must stay on and reachable) |
| math2 `math2.local` (DHCP: 10.1.1.63, then 10.1.1.67 from Nov 9) | 2x Xeon E5-2697A v4 (Broadwell), 32c/64t, AVX2, 499 GB | Since Nov 6 10:36 PST: general-base pool, 64 threads, claiming from mathi (validate.sh 144/144) |
| math3 `math3.local` (DHCP: 10.1.1.84, then 10.1.1.87 from Nov 9) | 2x Xeon E5-2697A v4 (Broadwell), 32c/64t, AVX2, 499 GB | Since Nov 6 10:36 PST: general-base pool, 64 threads, claiming from mathi (validate.sh 144/144) |

math1 (added Oct 31) runs the AVX2 build of the floating-point engine (4 moduli per ymm
register): 1.9–3.2x faster than the integer engine there. Measured with all 88 threads near
5·10^10: 4.6·10^7 n/s on A061955 and 7.2·10^7 n/s on A061957, about 0.5–0.6 of mathb.
Hyperthreading adds ~60% on this CPU, so use all 88 threads. To join the shared pool it would
need ssh access to mathb (the claim coordinator).

**General-base run (Nov 1–11 2026, finished):** the 92 sequences with bases 3..25 over
[10^11, 10^12), as 828 pieces of 10^11 in `jobs_general_1e12.txt`, round by round (round k =
[k·10^11, (k+1)·10^11) for all 92; about a day per round). math1, mathi, math2 and math3 (from Nov 6) share it through
`run_pool.sh`; `pool.conf` on each names the pool and the coordinator (mathi since Nov 2;
claims in `~/src/math/A061955/pool/claims_general`; math1's old copy, from before the move,
is `pool/claims_general.moved_to_mathi`). `work.sh` reads `pool.conf`, so `restart.sh`
works as before. At each finished round: `./collect.py --snapshot results/final_collect.txt
--verify && ./oeis_status.py`.
To free a machine (e.g. for a reboot) without losing work: list it in `watch/parked.txt`, then
on it `pkill -f '^sh work.sh'; pkill -f '^sh run_pool.sh'` — the piece it is on (`run_jobs.sh`
and `concat`) finishes, and it claims no more. A reboot in mid-piece is safe too (`concat`
checkpoints every minute and resumes). Afterwards `sh restart.sh NAME THREADS` on it, and take it
out of `parked.txt`. math2/math3 can come back with a new IPv4 address, so `watch/resolve.sh`
reaches them by IPv6 (their fd… addresses come from the network card, so they stay the same; they
are also in `watch/hosts.cache` for when the Mac's mDNS does not answer). This also avoids IPv4
conflicts: on Nov 10 another device answered for math2's 10.1.1.65, cutting the Mac off from math2.
The Mac sleeps at night, which breaks long ssh sessions: `collect.py --verify` then waits for
answers that never come. Run such checks detached on the machine instead, e.g.
`setsid nohup sh -c './brute2 Rd 24 -v N > runs/verify_N.out' &`, and read the file later
(as for the last four terms, Nov 11). Copies of math2's and math3's `runs/` and `pool/` after the
run are in `results/hosts/`.

Progress: round 1 (all 92 sequences to 2·10^11) finished at 15:37 PST on Nov 2, 24 h
after the start; rounds 1–8 (all 92 to 9·10^11) at 01:09 PST on Nov 10. Round 9 (the last)
ran on mathi, math2 and math3 (math1 parked): a piece took 17–89 min in round 8 (40 on average),
the three finished about 5 an hour. math2 and math3 were drained and rebooted on Nov 10 (offline
09:49–17:13 PST, no work lost). The last piece finished at 01:46 PST on Nov 11, so the whole
run took 9 days 10 h.
New general-base terms per round: 80, 56, 52, 37, 16, 17, 21, 9, 10 (298 in 87 of the 92 sequences),
all confirmed by `brute2 -v` (`./newterms.py` lists them, with verification status; the ledger
is `results/new_terms.tsv`). At the end of each round, `./collect.py --snapshot results/final_collect.txt --verify`
confirms them with `brute2 -v` (via `vrun.sh`, minutes per round since the faster `-v`).
Then run `./oeis_status.py`.

The Linux scheduler on math1 and mathi splits CPU time between login sessions (autogroups),
so the search's `nice 10` gives no priority to work started over ssh: anything else run
there gets only about half the machine. `vrun.sh` therefore pauses the search while
`brute2` runs.

Finished jobs leave `runs/<A>/done_<LO>_<HI>`; `runs/jobs.log` records starts, ends and
pool claims. To stop or restart a box: `sh restart.sh MACHINE THREADS` (restarts `work.sh`;
the interrupted job resumes from its progress file, finished jobs are skipped).
To install a new `concat`: build it elsewhere, run `validate.sh`, then `mv` it over
`concat` (running jobs keep the old binary until their next job).

Both Macs are free. Mac 1 (M4 Max) ran A061955 and A029519 to 10^10; Mac 2 (M5 Pro,
`jbs@10.1.1.43`) ran A029495, A061931 and A029520 to 10^10. Their output stays in their
own `runs/` directories and `collect.py` still reads it.

## Cost model and plan

Work grows like N·log²N per sequence. Engine history on the Xeons (µs per n, one
thread, while the boxes were busy, so only the ratios matter):

| sequence | 64-bit Montgomery | AVX-512 FP | + even n to lanes | + no divisions |
|---|---|---|---|---|
| Lk:2 (A061955) | 3.09 | 1.21 | 1.21 | 1.08 |
| Ld:3 (A029520) | 5.45 | 3.13 | 1.61 | 1.31 |
| Lk:10 (A061963) | 2.13 | 0.51 | 0.51 | 0.38 |
| Rk:25 (A029518) | 3.84 | 2.37 | 1.23 | 0.94 |

Overall 3–5x over the integer engine. The current queues ([1, 10^10) for the rest of
the 92 general-base sequences, base 2 to 10^11, then all 92 general-base sequences to
10^11) were estimated at ~61 h with the integer engine; at current speeds they should
finish in roughly 8–10 h. A [1, 10^10) job now takes 1.5–3 min on mathd; a
[10^10, 10^11) job ~10–15 min.

The base-2 stage to 10^12 was held back on Oct 4 (we stopped once every sequence was complete
to 10^11). On Oct 31, with only math1 online, it started there as math1's own queue
(`jobs_math1_all.txt`, same 36 pieces in the same order; ~40 min per piece, ~30 h in all).
While mathb, mathd and mathg are offline, collect with
`./collect.py --snapshot results/final_collect.txt --verify`, which combines the complete
Oct 4 results with math1's live data, then run `./oeis_status.py`. If the other boxes come back,
math1's unstarted pieces can be moved to them. The pool file is parked as
`jobs_base2_1e12.txt.disabled` on each box. To run it later, rename it back to
`jobs_base2_1e12.txt` and start `sh run_pool.sh jobs_base2_1e12.txt THREADS` on each box
(or `sh restart.sh MACHINE THREADS`, which skips the finished queue). Estimate: ~18
mathb-hours, about 8 h on all three Xeons.

Check progress any time with `./collect.py` (add `--verify` to confirm new terms); it
rewrites submissions.md and `bfiles/`. It caches each machine's report in `results/raw/` and
won't rewrite anything from partial data. `./collect.py --snapshot results/final_collect.txt`
rebuilds from the final complete run without contacting any machine.

## GPU (Metal)

Not used. A kernel for the base-2 families (`gpu_concat.metal`, runtime-compiled, no host
program yet) was started before the x86 machines became available. The AVX-512 engine
on the Xeons made it a lower priority: Apple GPUs have no FP64 and only 32-bit integer
multipliers, so a 64-bit modular multiply costs ~16–20 multiply instructions, and the
estimated gain was ~2–4x over each Mac's own CPU, against the Xeons' combined ~4x.
