# A003034 — independent re-derivation of the lower-bound searches

2026-11-09, written without opening `a003034.c` or `realize.py`.
Everything is in this folder; nothing else was touched, nothing committed.

**Result: every target was reproduced. No mismatch.** In particular: no arrangement
of 17 pseudolines has at most 9 simple points, exactly three classes have 10 and one
more has 11, and those four are isomorphic (explicit line maps) to the four in
`../results/n17_T11.out`. All three n = 17 levels were also run with the Euler bound
alone (no extra bounds), with the same outcome. So the lower bound a(17) >= 12 again
rests only on the (not re-checked here) fact that none of the four is stretchable.

Machines: the Mac (M1 Pro, 4 low-priority threads) for everything up to (17, 11) with the
extra bounds; `jeff-model3` (44 vCPUs, made available by Jeff during the session) for the
heavier n = 17 runs. Nothing was run on `jeff-model1`.

## What was built

`a003034_verify.c` (single file, pthreads). Like the first program (as far as the brief
describes it) this is a sweep with an Euler budget, so the two are independent
*implementations* of one family of methods; the only check here that uses a genuinely
different method is `brute.py`, and that reaches n = 8 only. The method:

- One line L **of the arrangement** is put at infinity. The other n−1 lines become
  wires of a wiring diagram in which wires through the same point of L are parallel.
  The state is just the sequence of class labels; a move reverses a block of adjacent
  wires with increasing classes (= a point of that multiplicity).
- One ordering per picture (no move entirely above its predecessor).
- Frames: one rotation/reflection of the class sizes around L per orbit; L is a line
  maximising a "key" (number of simple points, or a weighted variant).
- Bound: Euler's formula, with every face tracked exactly; the identity
  t2 = 3 + excess is asserted at every completed arrangement.
- Optional extra bounds (`-fast`): parity of the crossings left on each wire, runs of
  wires ready to cross, wires the sweep has passed and can never reach again, and three
  smaller ones. "pure" below means none of these: Euler bound and frame rules only.
- Own canonical form for incidence structures.

Supporting scripts: `brute.py` (independent brute force for small n),
`iso_check.py` (isomorphism with explicit witnesses), `check_targets.py` (target table),
`vm_run.sh` and `vm_run2.sh` (the heavier n = 17 runs, run on jeff-model3).

## How the new program was checked (before trusting it)

| check | result |
|---|---|
| simple sweeps up to commutation vs A006245, m = 2..9 | 1, 2, 8, 62, 908, 24698, 1232944, 112018190 — ok |
| complete enumeration, n = 3..9: classes of incidence structures | 1, 2, 4, 9, 22, 65, 365 |
| same classes from `brute.py` (ordinary wiring diagrams, no line at infinity, no normal form, no bound, own canonical form) | identical for n = 3..8 |
| n ≤ 8: each frame rule on/off (5 keys, both representatives); n = 9: the two keys used | same classes |
| n ≤ 9: budgeted search for every T = 0..16 with all 48 combinations of the extra bounds (4,272 runs) | same classes **and same number of sweeps** as the complete enumeration |
| canonical form under 3,000 random relabellings | ok |
| Euler identity and pair count at every completed arrangement | never violated |

`make test` repeats the C part for n ≤ 8 (about half a minute; `-selftest2` adds n = 9, about
3 minutes), `make brute` the Python part. Outputs: `results/selftest.txt`, `results/selftest2.txt`.

## Targets

M1 Pro laptop, 4 threads, unless marked VM (jeff-model3, 44 threads). "nodes" are states
of this program's search and are not comparable with the first program's node counts.

Smallest t2 for n = 3..16 (run at T = expected value and at T − 1):

| n | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| expected | 3 | 3 | 4 | 3 | 3 | 4 | 6 | 5 | 6 | 6 | 6 | 7 | 9 | 8 |
| found, pure | 3 | 3 | 4 | 3 | 3 | 4 | 6 | 5 | 6 | 6 | 6 | 7 | 9 | 8 |
| found, fast | 3 | 3 | 4 | 3 | 3 | 4 | 6 | 5 | 6 | 6 | 6 | 7 | 9 | 8 |

Classes with t2 ≤ T (profiles compared, all equal to the first program's):

| (n, T) | expected | found | pure: nodes, time | fast: nodes, time |
|---|---|---|---|---|
| (12, 6) | 2 | 2 | 4.9e4, 0.2 s | 5.6e3, 0.1 s |
| (13, 6) | 1 | 1 | 1.4e5, 0.1 s | 1.6e4, 0.2 s |
| (14, 7) | 2 | 2 | 2.4e6, 0.1 s | 1.4e5, 0.1 s |
| (15, 8) | 0 | 0 | 5.2e7, 1.1 s | 3.1e6, 0.3 s |
| (15, 9) | 6 | 6 | 3.3e8, 6.6 s | 1.9e7, 0.9 s |
| (16, 8) | 1 | 1 | 1.5e8, 3.2 s | 4.4e6, 0.2 s |
| (17, 9) | 0 | 0 | 3.5e9, 72 s | 1.1e8, 5.3 s |
| (17, 10) | 3 | 3 | 2.6e10, 135 s (VM) | 8.1e8, 37 s |
| (17, 11) | 4 | 4 | 1.7e11, 831 s (VM) | 5.4e9, 247 s |

Further runs of the n = 17 levels with other settings, all with the same classes
(identical canonical block lists):

| run | classes | sweeps | nodes | time |
|---|---|---|---|---|
| (17, 10), parity bound only, key = simple points | 3 | 26 | 2.9e9 | 76 s |
| (17, 10), fast, largest representative (`-lexmax`) | 3 | 14 | 1.1e9 | 48 s |
| (17, 11), fast, largest representative (`-lexmax`) | 4 | 16 | 7.2e9 | 319 s |
| (17, 9 / 10 / 11), fast, on the VM (gcc, x86-64) | 0 / 3 / 4 | 0 / 14 / 16 | same node counts as on the Mac, to the last digit | 1.6 / 9.7 / 60 s |
| (17, 10), fast, key rule off (L = any line) (VM) | 3 | 248 | 2.3e9 | 35 s |
| (17, 11), fast, key rule off (L = any line) (VM) | 4 | 300 | 1.6e10 | 231 s |
| (17, 10), fast, every rotation and reflection searched (VM) | 3 | 156 | 1.5e10 | 156 s |
| (17, 11), fast, every rotation and reflection searched (VM) | 4 | 180 | 1.0e11 | 1085 s |

So at full size each ingredient has been switched off at least once: the extra bounds
(pure runs), the choice of L (key rule off), and the choice of rotation/reflection.

Sweeps per class: pure runs 13, 2, 11 (and 2 for the t2 = 11 class) at both levels; with
the key rule off 85, 108, 55 (and 52). The last three numbers are exactly the per-class
sweep counts in the first program's `chk_n17_T10_nocanon.out` (55, 108, 85 in its order,
248 in total). I did not expect that; it suggests the first program counts the same
frames (a line of the arrangement at infinity, one rotation/reflection per orbit) when
its "canon" option is off — so the two programs are probably closer in method than I
assumed, and the agreement of these counts is a sharper check than the class counts.

Full outputs are in `results/` (`targets_*_mac.txt` are the two tables; `*_vm.out`,
`vm_run.log`, `vm_run2.log` are from jeff-model3, where a copy also remains in
`~/a003034_verify`). VM times are wall-clock on a machine that was partly shared, so only
the node counts are exact. `results/n17_T11_fast_vm2.out` was not written by this session
(it appeared at 20:32 local time while the VM batch was running, presumably a re-run by
another session); it shows the same node count and the same four classes.

## The four n = 17 classes

`python3 iso_check.py ../results/n17_T11.out results/n17_T11_fast_mac.out 17` finds, for
each of the first program's four block lists, exactly one of mine and a bijection of the
17 lines that maps one block set onto the other (verified from scratch, printed in
`results/iso_n17_T11.txt`; the same for the Euler-only run in
`results/iso_n17_T11_pure.txt`). The C program's canonical forms of the two lists are
identical as well. Profiles: t3=32 t4=5; t3=34 t4=4; t3=36 t4=3 (t2 = 10) and
t3=29 t4=3 t5=2 (t2 = 11).

## Not attempted, and why

- **n = 17 with the normal form switched off, or with the Euler bound alone and all frame
  rules off at the same time:** far too large (the first is infeasible, the second would be
  many hours on the VM). Each rule was switched off separately instead (table above).
- **Stretchability of the four classes** (the Pappus argument, `realize.py`): out of scope.
- **Upper bounds** (`boroczky.py`): out of scope.

## Remarks

- The number of "sweeps" per class under the default rules differs from the first
  program's (16 or 28 here, depending on the key, against 184 at (17, 11)): the two
  programs choose the line at infinity by different rules. With that choice switched off
  the counts coincide exactly (see above).
- This search is much smaller than the first one's: (15, 8) takes 5.2e7 nodes pure
  (first program: 8.4e9 of its nodes), (17, 11) 5.4e9 fast (first: 2.0e11). I have not
  looked at why (that would mean reading the first program); within this program the
  parity bound alone is worth about 10×.
- Other consistency checks that passed: identical node and sweep counts for 1, 3, 4
  threads and split depths 0..10 on (15, 9); same classes with the normal form switched
  off (`-nocanon`, (13, 6) and (14, 7)) and with all frame rules switched off
  (`-allrot -key 0,0,0`, (14, 7)); the two (17, 11) runs print identical canonical block
  lists and the same number of sweeps per class (5, 2, 7, 2).

## Addendum from the main A003034 session (2026-11-10)

Three changes were made to `a003034_verify.c` outside the session that wrote it, to use
the program for n = 21 and on several machines at once. None changes which nodes of the
search tree are visited: every run gives the same node count, the same number of sweeps
and the same classes as before.

1. **Size limit.** `root_ok()` stopped with "key weights too large" before testing the
   budget. For n = 21 with `-key 3,0,7` the class-size sequence (19,1) has key 122 > 120,
   so every 21-line run stopped at once. The test now comes after the budget test: such a
   sequence is far out of budget and is never searched; a sequence within budget that
   exceeded the limit would still stop the program. For n <= 19 no sequence reaches the
   limit, so nothing changes there ((17, 11) fast: again 16 sweeps, 4 classes,
   5,415,119,509 nodes; self test passes).
2. **`-part i/k`** (needs an explicit `-split D`): the workers skip every work unit whose
   index is not i mod k. The k parts together are the whole search; each part prints a
   closing "part i/k: ..." line, and `../cluster/merge_parts.py` puts the k outputs back
   together (it checks that all parts are there and agree on n, T, options, number of
   units and split depth). Checked: (15, 9) in 7 parts and (17, 10) in 3 parts merge to
   exactly the unpartitioned run (sweeps, nodes, class lines); one part gives the same
   numbers on the Mac (clang), gcc 12 and gcc 14.

3. **Work sharing between threads** (used from level 14 of n = 21 on, and for the second
   run of level 13 with `-lexmax`; the first runs of the levels up to 13 were made
   without it). A work unit is searched by one thread, and the units differ
   enormously in size, so a run ended with a long tail: at level 13 of n = 21 about half
   of the wall-clock time of a part went into its last 96 units, with fewer and fewer
   threads busy, and a first level-14 part was down to two single-threaded units after
   23 minutes. Now a thread that sees others waiting hands them part of its own unit
   (`share_work()`): at the shallowest depth of its current path where moves are still
   untried, it tries the remaining moves in the loop order of `dfs()`, puts every one
   that survives `child()` on a shared stack as (root, moves of the path, that move), and
   marks that depth so that its own loop stops there. A waiting thread replays the moves
   exactly as it replays a unit and searches the subtree. `child()` depends only on the
   state, so every node is still visited exactly once, by some thread. With `-part` only
   the units of the part are stored now (the table of all 1.6 * 10^8 units of level 14
   took 6 GB per process).

   Checked against the version without sharing:
   - the self test, and 150 runs of six small searches with 1, 2, 3, 8 and 16 threads
     and split depths 0 to 3 and automatic (split depth 0 with 16 threads forces
     constant sharing): identical output every time, including the number of sweeps
     of every class;
   - a ThreadSanitizer build on (14, 7) and (15, 9) with 8 threads: no report;
   - (17, 11) fast: 16 sweeps, 4 classes, 5,415,119,509 nodes; (19, 10) fast:
     4,774,000,684 nodes, empty; (17, 10) pure: 26 sweeps, 3 classes, 25,691,991,418
     nodes; (17, 10) fast in 3 parts: merges to 14 sweeps (5, 2, 7 per class), 3 classes,
     806,765,379 nodes. All identical to the earlier runs;
   - (21, 10) fast: 23,990,716,276 nodes, empty, as before; part 5 of 240 of level 13
     of n = 21, the part that found the arrangement with 13 simple points: a report
     identical to the earlier one byte for byte apart from the time (1 sweep, 1 class,
     77,570,890,621 nodes), in 1082 s instead of 2232 s on the same loaded machine;
   - part 0 of 2400 of level 14 of n = 21: empty, 56,731,818,080 nodes with both
     versions; 712 s with sharing, 3357 s without (from minute 23 on only its last two
     units were left, one thread each);
   - with `-lexmax` (Nov 11, before the second run of level 13 of n = 21 was started
     with this version): (17, 11): 16 sweeps, 4 classes, 7,235,246,550 nodes; part 2 of
     5 of (17, 12) at split depth 3: 242 sweeps, 132 classes, 9,006,617,222 nodes; part
     3 of 7 of (21, 10) at split depth 4: empty, 4,348,101,400 nodes. Each report is
     identical to that of the version without sharing apart from the time
     (`results/sharing_check/lexmax/`, files `*_old.*` and `*_new.*`).
   - at full size (Nov 12): the second run of level 13 of n = 21, made with this version
     and `-lexmax` (400 parts, 25,080,313,272,880 nodes), finds the same three types as
     the first run, which was made without sharing and with the smallest representative
     (240 parts, 18,070,626,734,394 nodes). The comparison is in
     `../results/n21_T13_lexmax_iso.txt`.
   The reports of these runs are in `results/sharing_check/`.

Runs made with it from the main session are in `results/*_vm1*`, `*_vm2*`, `*_vm3*`
(n = 19 levels 9-11 fast, n = 17 and 19 pure, n = 21); see `../submission.md`. A report
made by the version with work sharing has a last line "... subtrees were handed from
thread to thread" in its `.err` file.
