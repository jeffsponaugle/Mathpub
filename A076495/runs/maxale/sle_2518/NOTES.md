# sle timing ladder for n = 2518 (2026-12-04, about 08:00)

a(2518) is the first open index. Before this ladder:
- our own exhaustive search found no solution up to 2361183095096696897536 (about 2.36·10^21);
- sigma_linear_eq.sage found none up to 10^24 (atom2 ladder, 560 slices, 21,630 core-s, `runs/maxale/ladder_1e24.txt`).

The Studio's Sage odd slice to 10^26 was stopped unfinished.

Upper bound from the 2^k·p family: a(2518) ≤ 2^51·4503599627367977 = 10141204801820162928242952503296 ≈ 1.014·10^31. Here 4503599627367977 = 2^52 − 1 − 2518 is prime, and k = 51 is the least k for which 2^(k+1) − 1 − 2518 is prime (deterministic Miller–Rabin, bases 2..41).

## Setup

- Laptop (M4 Max): `nice -n 10 ../sle_settle/sle -X -t 14 c2518_1eE.job`.
  - The binary is the sle_settle build (md5 737f1eac656fdc50d237fc9cae3582c1, from sle.c md5 bed654364cacacae86dca1087cfb00cc).
  - `-X` is the exact mode, which builds the same tree as sigma_linear_eq.sage.
- The job files use the same layout as atom1's `slices.sh`: k in (2, 3, 4, 1, 5, 6, 7), Q = 2^m for every 2^m ≤ U, S = 2.
- Each run passes `../sle_settle/check_settle.py` (all slices present, STAT counts, coverage of every x ≤ U for k = 1..7, Robin k ≤ 7, no stderr noise).

## Results

| U | slices | nodes | odd k = 2 slice nodes | wall | solutions |
|---|---|---|---|---|---|
| 10^20 | 469 | 970,744 | 428,880 | 0.45 s | 0 |
| 10^22 | 518 | 5,672,268 | 3,214,036 | 1.41 s | 0 |
| 10^24 | 560 | 34,090,808 | 23,044,360 | 6.25 s | 0 (Sage: 0, 21,630 core-s) |
| 10^26 | 609 | 294,976,351 | 243,314,906 | 45.70 s | 0 |

So a(2518) > 10^26 by sle.

## Growth and projection

Per two decades, the odd slice's nodes grew ×7.5, ×7.2 and then ×10.6; total nodes grew ×5.8, ×6.0 and ×8.6. The rate at 10^26 is about 6.5M nodes/s on 14 threads, about the same per node as at 10^24.

Projections to the bound, 1.014·10^31 (2.5 two-decade steps beyond 10^26):
- ×10.6 per two decades (the c = 5 and 9822 trees grew ×10–12 at large U): about 9·10^10 nodes, about 4 h on the laptop.
- The ratio rising by ×1.47 per step, as in the last step: about 5·10^11 nodes, about 22 h.

A Spark runs sle -X at about the M5's rate (0.98–1.07×). A 10^28 point (about 10 min) would narrow the range.

For a full run, search to U = 10141204801820162928242952503296 inclusive, so the run must also find that x (an end-to-end check). check_settle.py's prime test asserts n < 3.3·10^24. A solution with a larger prime factor would trip that assertion, so check it with another prime test.

Settling a(2518) extends the contiguous b-file from n = 2517 to n = 3341. 3342 is the next open n, with bound about 1.0·10^34.

## atom1 build (2026-12-04 09:52)

- atom1 (DGX Spark, 20 cores) was idle after Sage's settle_9822 run. Its build lives in `~/sle2518`.
- The build is `build.sh linux ~/miniforge3/envs/sage` from the same `sle.c` (md5 bed654364cacacae86dca1087cfb00cc). The binary `sle-linux` has md5 c993de0c4cc41c50511be72174555d27. It uses PARI statically and GMP from the sage env.
- Validation with `-X`:
  - The val1 and val2 suites (`runval.sh ... 20 -X`, 4.8 s and 15.9 s) match Sage on all 521 + 474 slices (`cmpval.py` against `runs/maxale/sle/val*.sage_orig.out`): the same solutions (130 + 1,430) and the same node counts.
  - c = 2518 at 10^24 and 10^26 matches the laptop slice for slice in both solutions and node counts. Both pass check_settle.py. The outputs are in `atom1/`.
- Speed: 10^24 in 4.3 s and 10^26 in 28.5 s, about 1.6× the laptop.
- Runs are started with `run.sh NAME` (nohup + setsid). It writes NAME.out, .err, .log, .pid and NAME.done.

## 10^28 point on atom1 and the full run

10^28 (09:54:23 to 09:58:07): 658 slices, 2,319,229,477 nodes, of which 2,074,096,674 are in the odd k = 2 slice. It took 223.6 s wall (user 4,329 s), found 0 solutions, and passes check_settle.py. So a(2518) > 10^28 by sle.

Per two decades, the odd slice's nodes grew ×7.5, ×7.2, ×10.6 and then ×8.5; total nodes grew ×5.8, ×6.0, ×8.6 and ×7.9. atom1 runs about 10.4M nodes/s at both 10^26 and 10^28.

The bound is 1.5 two-decade steps beyond 10^28. Projections at ×8.5, ×10.6 and ×13 per two decades: ×25, ×35 and ×47 the 10^28 time, so about 1.5 h, 2.2 h and 2.9 h.

Full run, started 2026-12-04 09:58:36 on atom1 in `~/sle2518`:
- Command: `run.sh c2518_full`. run.sh has PID 3635129 and leads process group 3635129; sle-linux has PID 3635135.
- Job file: `c2518_full.job`, 721 slices, md5 7425a3cf7cec30ecb3ee727bb38bd55f. U = 10141204801820162928242952503296 = 2^51·4503599627367977, and every x ≤ U is searched for k = 1..7.
- Expected result: exactly one solution, x = U in the slice k = 2, Q = 2^51. A smaller solution would be the new a(2518).
- Watcher: `w2518.sh c2518_full 300` (local background task b03uce3ad). It exits on NAME.done, on a dead run.sh, or after 12 failed ssh checks.
- When it ends, copy c2518_full.{out,err,log,done} into `atom1/` and run `check_settle.py c2518_full.job atom1/c2518_full.out atom1/c2518_full.err 2518 10141204801820162928242952503296`.

## Result: a(2518) = 2^51·4503599627367977 = 10141204801820162928242952503296

The full run ran from 09:58:36 to 12:31:09 on atom1: 9,152 s wall, 182,296 s user, about 50.6 core-hours.
- 721 slices, 92,969,383,227 nodes. The odd k = 2 slice had 90,227,225,165 nodes and took 8,916 s.
- Exactly one solution: k = 2, x = U = 2^51·4503599627367977, in the slice Q = 2^51.
- stderr has only the time lines and 3 "slow node" lines, at most 5.5 s each, at the roots of the k = 2 slices Q = 2^23, 2^24 and 2^25.
- `check_settle.py c2518_full.job atom1/c2518_full.out atom1/c2518_full.err 2518 10141204801820162928242952503296` gives ALL CHECKS PASS:
  - every slice ran, with consistent STAT counts;
  - the slices cover every x ≤ U once for k = 1..7, and Robin's bound σ(x)/x < 7.754 below U gives k ≤ 7;
  - σ(x) = 2x + 2518 holds for the solution, from its own factorization.
- Outputs: `atom1/c2518_full.{out,err,log,done}`. The job file md5 on atom1 is 7425a3cf7cec30ecb3ee727bb38bd55f, the same as here.
- The odd slice grew ×43.5 from 10^28, about ×12.3 per two decades. The projection was 1.5–2.9 h.

So no x < 2^51·4503599627367977 has σ(x) mod x = 2518, and a(2518) is that family value. This rests on sle alone: sle is a port of sigma_linear_eq.sage's algorithm, run in exact mode and validated against Sage on atom1. Sage itself would need months at this bound, and our own searches stop at 2.36·10^21.
