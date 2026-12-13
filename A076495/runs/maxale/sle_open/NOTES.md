# Open n past 2518 (2026-12-04)

a(2518) is settled (see `../sle_2518/NOTES.md`). Every n from 2519 to 3341 has a known least x ≤ 2·10^20. These come from `runs/studio/band2e20_plus_k1.txt`: the band search for k ≥ 2 plus brute force for k = 1. So the contiguous b-file can run to n = 3341.

The n ≤ 10^4 still open, besides n = 5, have no x ≤ 2.36·10^21. Their 2^k·p bound is the least k with p = 2^(k+1) − 1 − n prime; x = 2^k·p gives σ(x) = 2x + n.

| n | k | bound 2^k·p |
|---|---|---|
| 3342 | 56 | 1.04·10^34 (next blocker for the b-file) |
| 4018 | 43 | 1.55·10^26 |
| 4362 | 232 | 9.5·10^139 |
| 4498 | 63 | 1.70·10^38 |
| 4942 | 57 | 4.15·10^34 |
| 5466 | 50 | 2.54·10^30 |
| 5470 | 113 | 2.2·10^68 |
| 5878 | 59 | 6.65·10^35 |
| 6310 | 77 | 4.57·10^46 |
| 7750 | 125 | 3.6·10^75 |
| 8326 | 47 | 3.96·10^28 |
| 9362 | 305 | 8.5·10^183 |
| 9922 | 45 | 2.48·10^27 |
| 9982 | 91 | 1.23·10^55 |

Where p is below 3.3·10^24, the deterministic Miller–Rabin bases 2..41 prove it prime. PARI's isprime (`fam.gp`, 2026-12-04) proves p prime for all 13 n still open, including the five with p above 3.3·10^24 (4362, 5470, 7750, 9362, 9982), which were only probable primes before. So each of these n has a solution.

The contiguous order of these blockers is 3342, then 4018 (cheap), then 4362. 4362's bound is 10^140, so the b-file can pass it only if a(4362) is far below that bound.

The exact bound for 3342 is 2^56·144115188075852529 = 10384593717069414368524123865350144.

## atom1 setup

`~/sleopen` holds the same `sle-linux` as `~/sle2518` (md5 c993de0c4cc41c50511be72174555d27, validated against Sage) and `run.sh`. `ladder.sh NAME...` runs each job with a 45-minute cap and writes ladder.log, ladder.pid and ladder.done.

## 3342 ladder (started 14:12:52)

`ladder.sh c3342_1e24 c3342_1e26 c3342_1e28`. ladder.sh has PID 3850681 and leads process group 3850681. Each step's `timeout` leads its own process group.

## 3342 ladder results (2026-12-04)

The job files on atom1 have the same md5 as here. Outputs are in `atom1/`, and both runs pass `../sle_settle/check_settle.py ... 3342 10^E` (ALL CHECKS PASS, no solutions, no slow nodes):

| U | slices | nodes | odd k = 2 slice nodes | wall (atom1, -X -t 20) | 2518's nodes at the same U |
|---|---|---|---|---|---|
| 10^24 | 560 | 2,440,985,034 | 2,420,093,715 | 162.9 s (user 3,240 s) | 34,090,808 |
| 10^26 | 609 | 27,745,776,864 | 27,552,506,631 | 1,903.2 s (user 37,949 s) | 294,976,351 |

So a(3342) > 10^26 by sle. Before this, the bound was our own search's 2.36·10^21.

3342's tree is 72× (10^24) and 94× (10^26) the size of 2518's; the odd slice is 105× and 113×. It grew ×11.4 per two decades. atom1 did about 15M nodes/s (2518: 10.4M). Nothing else was running on atom1 (load 20, only sle-linux).

The 10^28 step (started 14:47:18) hits ladder.sh's 45-minute cap at 15:32:18 unfinished. At ×11.4 it would need about 6 h.

Projection for the full run to the bound 1.04·10^34 (4.0 two-decade steps beyond 10^26), scaled from 1,903 s:
- ×8.5 per step (2518's 10^26 to 10^28): ×5,300, about 4 months on atom1;
- ×11.4 (3342's own 10^24 to 10^26): ×17,000, about 12.5 months;
- ×12.3 (2518's 10^28 to its bound): ×23,000, about 17 months.

That is about 1–4 months on the four servers together.

sle's default mode (wheel jumps, cheaper squareness tests) gives the same solutions as -X and Sage on val1 and val2. The a(5) runs used it for every slice but the k = 3 odd ones. It might be much faster on this tree, so it is worth timing at 10^24 before planning anything long.

## Default mode on 3342, and 4018 (2026-12-04 16:33)

`queue.sh QFILE` runs the lines "NAME JOBFILE CAP [sle options]" of QFILE in order, under `timeout CAP`. It logs to QFILE.log and writes QFILE.pid and QFILE.done.

- The 3342 10^28 step hit its 45-minute cap at 15:32:18 (rc 124) before its first slice, the odd k = 2 one, finished.
- 3342 to 10^24 in sle's default mode (`q1`, no -X) took 218.2 s (user 4,345 s), against 162.9 s with -X.
  - The default mode had 2,440,649,820 nodes against -X's 2,440,985,034, with 2.94·10^9 wheel jumps. It found no solutions, and check_settle.py passes.
  - So the default mode does not shrink this tree and runs slower. -X stays the mode for 3342, and the full-run estimate above stands.
- 4018 to 10^24 with -X took 3.58 s for 28,954,797 nodes (odd slice 25,900,736), about the size of 2518's tree. It found no solutions, and check_settle.py passes.
- 4018's bound: k = 43 is the least k with 2^(k+1) − 1 − 4018 prime, p = 17592186040397 (deterministic Miller–Rabin), so U = 2^43·17592186040397 = 154742504875321036506136576 ≈ 1.55·10^26.
  - `c4018_full.job` has 609 slices, md5 5cd13130559c92a2148c3a5f54675211; atom1's copy has the same md5.
  - The run (`q2`, -X) started at 16:38:07. It should find exactly one solution, x = U, in the slice k = 2, Q = 2^43.

## Result: a(4018) = 2^43·17592186040397 = 154742504875321036506136576

The full run (`q2`, -X) ran from 16:38:07 to 16:38:33 on atom1: 26.1 s wall, 496 s user.
- 609 slices, 272,440,294 nodes (odd k = 2 slice: 259,523,091).
- Exactly one solution: k = 2, x = U = 2^43·17592186040397, in the slice Q = 2^43.
- stderr has only the time lines.
- `check_settle.py c4018_full.job atom1/c4018_full.out atom1/c4018_full.err 4018 154742504875321036506136576` gives ALL CHECKS PASS, including σ(x) − 2x = 4018 from the factorization.

So a(4018) is its 2^k·p family value. This rests on sle alone (our own search stops at 2.36·10^21). It does not move the contiguous b-file until 3342 is settled; after that, the b-file runs to 4361.

## 3342 to 10^28 again, without the 45-minute cap

`q3`: `c3342_1e28b c3342_1e28.job 43200 -X` (12-hour cap). Started 2026-12-04 16:39:46. queue.sh has PID 4062721 and leads process group 4062721. Expected 4.5–6.5 h (×8.5–12.3 the 10^26 time), so about 21:10–23:10. The local waiter is task b0fo3alzc. The capped first attempt's outputs are `c3342_1e28.{out,err}`.

## Recorded in the b-file and the draft (2026-12-04 19:08, on the user's "Yes, record them")

- `results/b076495_ext.txt` now runs n = 1..3341 (md5 63d3c68341bffac6d66b38fa448bddd8; the 1..2517 version was f5c3eb20839901a8b59e77223d82a767, and its lines are unchanged).
  - The 824 new lines come from `scripts/extend_bfile.py results/b076495_ext.txt 3341 2518=10141204801820162928242952503296`.
  - a(2519..3341) are the least x of `runs/studio/band2e20_plus_k1.txt` (lpfw --band to 2e20 plus bfsieve k = 1). The band run to 2361183095096696897536 (with k = 1) gives the same value for each. lpf to 2^60, a different program, agrees for every value ≤ 2^60; only a(2530) = 147573930848551960576 = 2^33·17179866653 is larger.
  - a(2518) comes from the sle settle (`../sle_2518/NOTES.md`). None of the three stats files has a solution for 2518.
  - Every new value passes σ(x) mod x = n, from a factorization done in the script (trial division, Pollard–Brent, Miller–Rabin to bases 2..41, deterministic below 3.3e24). The script's failure paths were tested with wrong values.
  - `check_bfile.py` against band2e20_plus_k1 agrees on 3,339 entries and against lpf_2p60 on 3,337, with no disagreements. Against the OEIS b-file the only difference is still n = 898.
- `drafts/reply_to_sean.txt` section 3 now covers:
  - the b-file to 3341 and a(2518) from the C version (exact mode, 2.5 h on a Spark);
  - 3342 as the first open index (none up to 10^26, a(3342) ≤ 2^56·144115188075852529 ≈ 1.0·10^34);
  - a(4018) added to the settled list (nine values beyond 3341; a(4018) rests on the C version alone);
  - an open list of 13 values besides n = 5.
  The previous draft is in the session scratchpad.
- README.md was then updated by the side session that owns it while the 10^56 run is active (b-file n = 1..3341, a(2518) and a(4018) settled, a(3342) the first unknown), and the rows were checked here.

## The n ≤ 10^4 with no known value (2026-12-04 evening)

`count_zeros.py` (run from the repo root) reads the search outputs and finds 14 n ≤ 10^4 with no known a(n): 5 and the 13 in the table above (all but 4018).
- 9,982 of the other 9,986 come from the exhaustive searches. Six of those (4258, 5722, 5826, 6546, 7018, 7626) lie between 2·10^20 and 2.36·10^21, so only the band run to 2361183095096696897536 has them.
- The other 4 come from the settle runs to the 2^k·p bound: 2518, 4018, 6982 and 9822.
- Every value agrees across the search outputs (lpf to 2^60 included), and with the b-file to 3341.

In A076495, 0 means that no x exists ("or 0 if no such x exists"; the entry calls a(5) = 0 a conjecture). `fam.gp` finds for each of the 13 the least k with p = 2^(k+1) − 1 − n prime, proves p prime with PARI's isprime, and checks σ(2^k·p) − 2·2^k·p = n. So none of the 13 is 0, and a b-file to 10^4 with 0 in their place would have 13 wrong values. An OEIS b-file has to stop at 3341.

## 10^24 sizing runs for 9922, 8326 and 5466 (queued 2026-12-04 22:19, on the user's "Yes, queue them")

These three have the smallest 2^k·p bounds of the open n: 2.48·10^27, 3.96·10^28 and 2.54·10^30. A 10^24 run shows whether each tree is about the size of 2518's and 4018's, which settled in hours or less, or of 3342's, about 90× larger.
- `c9922_1e24.job`, `c8326_1e24.job` and `c5466_1e24.job` are `c3342_1e24.job` with only c changed (560 slices). Their md5s are 552ce53068d41d36a55084a15b6cbd5e, e57d85c2315c8f56c8e342c86ba72232 and 4cb594df259fbe99bffbd3ddf57afe62, the same on atom1.
- The queues `q4`, `q5` and `q6` hold one run each (-X, 1-hour cap), so a run that hits its cap does not skip the others.
- `after_q3.sh` (PID 135484 on atom1, leading its own process group) waits for `q3.done`, runs q4, q5 and q6 in turn, and then touches `after_q3.done`.
- The local waiter is task bsnu7k3hs.
- When they finish, copy the outputs to `atom1/` and run `check_settle.py` on each with U = 10^24.

## Result: a(3342) > 10^28 (q3 ended 2026-12-05 00:20:44)

q3 ran from 16:39:46 to 00:20:44 with rc 0, taking 27,658 s wall and 552,520 s user. `check_settle.py c3342_1e28.job atom1/c3342_1e28b.out atom1/c3342_1e28b.err 3342 10^28` gives ALL CHECKS PASS:
- 658 slices and 380,774,367,611 nodes. The odd k = 2 slice had 379,239,676,328 nodes and took 27,508 s.
- No solutions, and stderr has only the time lines.

So a(3342) > 10^28 by sle.

| U | nodes | × per two decades | wall on atom1 | × per two decades |
|---|---|---|---|---|
| 10^24 | 2,440,985,034 | | 162.9 s | |
| 10^26 | 27,745,776,864 | 11.4 | 1,903.2 s | 11.7 |
| 10^28 | 380,774,367,611 | 13.7 | 27,658.3 s | 14.5 |

The growth rate rose, as 2518's did (×8.5, then ×12.3 to its bound). The bound 1.04·10^34 is 3.0 two-decade steps beyond 10^28. Scaled from 27,658 s:
- ×13.7 per step: 2.3 years on atom1;
- ×14.5: 2.7 years;
- ×17, if the rate keeps rising: 4.4 years.

So the full run needs about 7 months to a year on all four servers, and only if the odd slice can be split across them. This replaces the estimate made from 10^26 (4–17 months on atom1).

## Results of the 10^24 sizing runs (2026-12-05 00:21–00:24)

after_q3.sh started q4, q5 and q6 when q3.done appeared. All three pass `check_settle.py` at 10^24, with no solutions and only the time lines on stderr.

| n | nodes | odd k = 2 slice | wall (atom1) | compared with |
|---|---|---|---|---|
| 9922 | 21,958,492 | 12,342,522 | 3.1 s | below 4018's 28,954,797 |
| 8326 | 30,738,225 | 20,862,374 | 4.0 s | about 2518's 34,090,808 |
| 5466 | 2,432,353,272 | 2,411,722,081 | 161.4 s | about 3342's 2,440,985,034 |

So 9922 and 8326 are cheap to settle. 5466 is not. With 3342's growth (×11.7 and ×14.5, then ×14.5–17 per two decades), its bound 2.54·10^30 would need about 8–11 days on atom1.

## Full runs of 9922 and 8326 (q7, started 2026-12-05 08:08:55)

The laptop was closed overnight, so atom1 sat idle from 00:24 until q7 started.
- `gen_job.py c U` writes the job layout of atom1's slices.sh. It reproduces c3342_1e24/1e26/1e28.job, c4018_full.job and ../sle_2518/c2518_full.job byte for byte.
- `c9922_full.job`: U = 2^45·70368744167741 = 2475880078221626025560768512, 637 slices, md5 bbcd6e4be1f5b21d63af494b0a676367.
- `c8326_full.job`: U = 2^47·281474976702329 = 39614081255960247731237158912, 665 slices, md5 6415ea609ac0846a62ebddaca6fed6e8.
- Both have the same md5 on atom1. q7 runs them in turn with -X and a 2-hour cap each.
- Each should find exactly one solution, x = U, in the slice k = 2, Q = 2^45 or 2^47. A smaller solution would be the new value.
- The local waiter is task bkgxepbdq.

## Result: a(9922) = 2^45·70368744167741 = 2475880078221626025560768512

The full run (q7, -X) ran from 08:08:55 to 08:09:58 on atom1: 62.5 s wall, 1,174 s user.
- 637 slices and 660,763,787 nodes.
- Exactly one solution: k = 2, x = U.
- stderr has only the time lines.
- `check_settle.py c9922_full.job atom1/c9922_full.out atom1/c9922_full.err 9922 2475880078221626025560768512` gives ALL CHECKS PASS, including σ(x) − 2x = 9922 from the factorization.

So a(9922) is its 2^k·p family value. Like a(4018), it rests on sle alone.

## Result: a(8326) = 2^47·281474976702329 = 39614081255960247731237158912

The full run (q7, -X) ran from 08:09:58 to 08:16:39 on atom1: 401.8 s wall, 7,904 s user.
- 665 slices and 4,110,086,868 nodes. The odd k = 2 slice had 3,743,254,787 nodes; 9922's full run had 532,573,514.
- Exactly one solution: k = 2, x = U.
- stderr has only the time lines.
- `check_settle.py c8326_full.job atom1/c8326_full.out atom1/c8326_full.err 8326 39614081255960247731237158912` gives ALL CHECKS PASS, including σ(x) − 2x = 8326 from the factorization.

So a(8326) is its 2^k·p family value, and it also rests on sle alone. atom1 has been idle since 08:16:39.

With a(8326) and a(9922) settled, `count_zeros.py` (both added to its SETTLED) finds 12 n ≤ 10^4 with no known value: 5, 3342, 4362, 4498, 4942, 5466, 5470, 5878, 6310, 7750, 9362 and 9982.

## Full run of 5466 (q8, started 2026-12-05 10:35:46, on the user's "Yes, start 5466")

- U = 2^50·2251799813679781 = 2535301200450303508202697785344 ≈ 2.54·10^30. k = 50 is the least k with p = 2^51 − 1 − 5466 prime. PARI's isprime proves p prime, and PARI's sigma gives σ(U) − 2U = 5466.
- `c5466_full.job` is `gen_job.py 5466 U` with its first line, the odd k = 2 slice, moved to the end.
  - 707 slices, md5 27919c4084b4e9abe8ff8bce1dd19121, the same on atom1. Sorted, its lines equal gen_job.py's.
  - sle runs the slices in file order, each with all 20 threads, and flushes stdout after each. So the 706 cheap slices report in the first hour or two, and the odd slice then runs alone.
  - check_settle.py compares the slices as a multiset, so the order does not matter to it.
- `q8` is `c5466_full c5466_full.job 1814400 -X`: a 21-day cap, about twice the 8–11 day estimate. A run that reaches the cap is killed, and its work is lost.
  - queue.sh: PID 777297, leading process group 777297.
  - timeout: PID 777303, leading process group 777303.
  - sle-linux: PID 777304.
- After one minute the slice k = 2, Q = 2^50 printed SOL 2 U, as expected. The 100 even k = 2 slices had no other solution, so no even x ≤ U other than U has σ(x) = 2x + 5466.
- The local waiter b9zvibb5c (`wait_q8.sh cheap` in the session scratchpad; it ignores ssh failures) waited for the 706 cheap slices.
- The 706 cheap slices finished at about 11:26:05, after 3,019.1 s of slice time and 30,736,498,793 nodes.
  - k = 3, Q = 2 took 2,974.3 s, against 1.5 s at 10^24 and 139.6 s in 3342's 10^28 run. No other slice took over 5 s.
  - SOL 2 U is still the only solution. So up to U, every x other than U with σ(x) mod x = 5466 would have to be odd with σ(x) = 2x + 5466.
  - stderr has one `slow node 1.40 s` line, from the seed of the slice k = 2, Q = 2^24 (a = 2^25 − 1, b = 2^25, M = 1). check_settle.py allows such lines.
  - The odd slice then started on all 20 threads (sle-linux at 1992% CPU, load 19.8).
- The local waiter for q8.done is task bj82nrd80 (`wait_q8.sh done 900`, polling every 15 minutes). If the desktop app restarts, the waiter is lost; check `~/sleopen/q8.done` and `q8.log` on atom1 by hand.
- No progress is visible while the odd slice runs, because sle prints a slice's JOB line only when the slice ends. `ps` shows whether sle-linux is still running.
- When it ends, copy c5466_full.{out,err} and q8.log to `atom1/` and run `check_settle.py c5466_full.job atom1/c5466_full.out atom1/c5466_full.err 5466 2535301200450303508202697785344`.
- **Paused at 11:49:21, on the user's "ok lets stop the work on atom1 and atom2 for now".**
  - `kill -STOP 777304` stopped sle-linux (state T). queue.sh, time and timeout are still waiting on it, and atom1's CPU is idle. The odd slice had run about 23 minutes, from about 11:26:05.
  - To resume: `kill -CONT 777304`.
  - The 21-day cap counts wall-clock time, pause included, and fires at 12-26 10:35:46. A pause of more than about 10 days leaves too little time for the 8–11 day odd slice.
  - On resuming, the odd slice's JOB time and time(1)'s `real` will include the pause.
  - The same minute, the side session's a(5) worker on atom2 was paused (`kill -STOP -435059`: sleworker.sh and sle-linux7 on x_0010). The side session was told.
- **A paused process does not survive a reboot.**
  - c5466_full.out holds the 706 finished slices (706 JOB, 706 STAT and the SOL line, 1,413 lines). After a reboot only the odd slice (`2 5466 2535301200450303508202697785344 1 2`) needs rerunning: about 23 minutes of work are lost so far.
  - Check its output together with c5466_full.out against c5466_full.job with check_settle.py.
  - q8.log will then have no end line. Waiter bj82nrd80 (polling for q8.done) would never fire, so stop it.
- **Killed at 11:53:52, on the user's "go ahead and just kill them, as I need to do a reboot.. no worries on the lost compute time."**
  - `kill -TERM 777304; kill -CONT 777304`. queue.sh logged `end c5466_full 2026-12-05 11:53:52 rc=143` and wrote q8.done.
  - No sle processes are left on atom1, and it has no crontab entries, so nothing restarts after the reboot.
  - The odd slice had run about 23 minutes, the last 4.5 of them paused. That work is lost.
  - The partial outputs are copied to `atom1/` (md5s match atom1):
    - c5466_full.out: 706 slices, md5 1af56993ac8aba867034d65c8c728843;
    - c5466_full.err: the slow-node line and time's lines (real 4,686.6 s, user 87,963 s), md5 c9388a5ad2bf3e6e17649d6e7d2ef592;
    - q8.log.
  - Waiter bj82nrd80 was stopped.
  - To finish 5466 later, there are two ways:
    - Run only the odd slice line (`2 5466 2535301200450303508202697785344 1 2`) with -X. Then check c5466_full.out with the new .out appended, and both .err files, against c5466_full.job with check_settle.py, which accepts slow-node and time lines.
    - Or rerun c5466_full.job whole, which costs about 50 more minutes.
  - The side session's atom2 worker was killed at 11:54:05 (`kill -KILL -435059`). Nothing was uploaded and no new job was popped. x_0010 stays in the hub's claimed list until it is requeued. The side session was told.
