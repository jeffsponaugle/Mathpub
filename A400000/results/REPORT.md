# A400000 overnight run — report (living document)

## Headline results

* **10^14 reached (2026-10-29 14:12:44 PDT).** The generator finished cleanly: n = 100,000,000,000,000,
  sum = 293,509,519,875,334 (S/n = 2.935095199), hash 6a01a7624f4fc959, max 314,463. There are no new records
  since 22.4T (still 29). 2,342 distinct heights; smallest unseen height 657, so A399763 is known for a(0..656).
  The last gap below it was filled by a(604) = 69,267,806,709,400. 4,231 terms >= 20,000 and 54 >= 100,000. The
  frequencies of 1..5 are unchanged to 4 decimals. Every 2^30-block mean lies in [2.934404, 2.935485], and S(n)/n
  < 2.9637 for 1.1·10^11 <= n <= 10^14. The OEIS cross-check passes. Files: `at_100T/`, and the upload set in
  `oeis_submission/`. `OEIS_submission_notes.md` is rewritten for 10^14.
* **Single-file archive (release/):** `A400000_100T.a4z`, 16,455,776,321 bytes, SHA-256 23782bd2…584258d, on
  mathb (/fast/a400000/release/) and on the Studio (~/a400000/release/). It is the 46,567 production chunks
  unchanged, plus an index (running hash and sum per chunk) and the height and record tables. `A400000_view.c`
  prints any range from the file or straight from a URL (curl range requests): a(N), a(A..B) as a b-file / comma
  list / values, plus sum, records, first, heights, and verify -j. Built by `src/mka4z.py`.

* **55T snapshot (2026-10-28 10:45), n = 55,113,020,342,272:** OEIS cross-check PASS; 29 records (latest 314,463);
  2,095 distinct heights; smallest unseen height 604, so A399763 is known for a(0..603); 2,376 terms >= 20,000 and
  29 >= 100,000; S(n)/n = 2.935095521. Files: `at_55T/`. `OEIS_submission_notes.md` is rewritten for this snapshot.
* **Third giant record (found 2026-10-27 14:41, noticed 10-28 03:38): a(22,433,065,737,435) = 314,463.**
  Confirmed by the memo-free recomputation of its segment. Its echo breaks first at i = 2722, exactly as the
  sharpened echo bound predicts, and the 466,145,069 terms before it are identical to those before the first
  giant (then 1151 vs 1152, as for 309,063). Compared with the 309,063 record, the run-ups are identical for
  213,833,971,945 terms; just before that, the two streets start at towers of 67,791 (n = 4,748,098,853,164) and
  67,792 (n = 22,219,231,765,489) storeys, one storey apart (`viz/runup_far.py` on mathb). At 43.94T: OEIS cross-check PASS, 29 records, 2,029 distinct
  heights, smallest unseen height 473, so A399763 is known for a(0..472) (`at_43T/`).
* **Pictures:** https://claude.ai/artifact/UXHhnMiU8dFyG7zJffANJk ("The 10-Trillion City", private until shared;
  source and data in `viz/`, rebuilt with `python3 viz/build_page.py`).
* **Towers:** before 1.48·10^11 no term exceeded 1998; in the first 1.046·10^13 there are 412 terms >= 20,000 and
  10 >= 100,000 (only two are records). The three tallest: 309,063 (n = 4,961,932,825,110), 296,961
  (n = 147,875,405,265), 202,828 (n = 8,982,077,944,554). Only 1,470 distinct heights occur (0..380 all, then sparse).
* **The echo:** after both record giants a(g+i) = a(i)+1 for i = 1..2721 (Sigrist's k(k-1) comment in the entry, applied to 296,961, gives k = 545), fails at i = 2722
  (the echo of a(2721) = 148 hides the giant), holds again until 3984, ends at 3985. Towers near 115,000: i <= 1246.
* **Farthest views** (exact, all 1.046·10^13 buildings, `src/farview.c`, `farview/full.json`): the farthest
  building visible from the top of building n is the tangent point to the upper hull of the earlier tops.
  Most often it is 4 storeys tall (15.41%), then 5 (10.90%), 3 (9.32%), 11 (8.23%); it is <= 10 storeys for 54%
  and > 1000 for 1 in 13,500. 31% of buildings see only their neighbour; 340,712 see more than 2^30 back.
  The longest view: 309,063 (n = 4,961,932,825,110) sees the 296,961 giant 4,814,057,419,845 positions back.
* **The same street:** the 466,145,069 terms before the two record giants are identical (the first difference going
  back is 1152 vs 1151). Six other 100K+ towers share the last 109,425 terms with the first giant (then 105 vs 106);
  202,828 and 113,398 share the last 28,735,311 (then 1152 vs 1151). (`viz/giants3.json`)
* **10T reached at 06:58** (n = 10,001,905,090,560): OEIS cross-check PASS, smallest unseen height
  still 381 (A399763 known for a(0..380)), **1,463 distinct heights**, A397740(n)/n = 2.9350985.
  Files: `at_10T/`. At 07:10 production switched to `city12` (n < 2^46), and at 10:56 to `city13`
  (identical results, arithmetic safe to n < 2^47 ≈ 1.4·10^14) with **target N = 10^14 (100T)**,
  expected around Thursday 14:00 at ~2.2 ns/term. (At 10:53 the Studio's disk was filling: hourly Time
  Machine local snapshots kept ~8 GB of in-flight sequence chunks each. Jeff turned Time Machine off on the
  Studio; 158 GB free since.)
* **Second giant record (found at 3:40 AM): a(4,961,932,825,110) = 309,063** — beats 296,961; production
  (cap 2^20) handled it without trouble. Followed again by a(i)+1 for small i and by first appearances
  of large heights (1290, 2063, 1066, 860, 14080, 16186, ...). **Independently confirmed** by the
  parallel first-principles check `phullcheck` over all 4,961,932,825,109 earlier buildings
  (`hullcheck_record_309063.txt`; the upper hull of all those terms has only 28 vertices).
* At 5T (n = 5,000,415,674,368): OEIS cross-check PASS, smallest unseen height 381 (A399763 known for
  a(0..380)), 1,262 distinct heights, A397740(n)/n = 2.935099. Files: `at_5T/`.


* **Giant new record: a(147,875,405,265) = 296,961.** Previous records: 1910 at n = 888,420,938
  (the last one in OEIS), then **1968 at n = 6,148,187,642** and **1998 at n = 66,490,736,512** (new).
  296,961 is ~149x the previous record. Every program capped at height 65,535 dies at this step
  (there v(h) ≈ 1.02·h for every h up to 65,535), which is how it was found; it was then computed from
  scratch with a cap of 2^20 by three different builds (city4, city6, city7), all agreeing.
* **A399763** (first index of each height) is now known far beyond OEIS's a(0..55):
  a(56) = 13,886,043,432, a(57) = 83,021, a(58) = 147,875,444,638, ... Right after the giant
  building, dozens of heights appear for the first time; at 148.2B terms every height below 187 had
  appeared, and by 0.53T every height below 290. See `b399763.txt` (regenerated at milestones).
* The giant record unlocked a flood of new heights: 391 distinct heights by 10^11 and still 391
  just before it; 475 within 10^7 terms after it, 557 by 148.2B, 875 by 1T, 1,113 by 3T. The
  smallest unseen height (mex) went 58 → 83 → 89 → 113 → 131 → 163 → 187 within ~2·10^6 terms
  after the record, then 189 (282B), 290 (388B), 299 (559B), 302 (973B), 336 (1.03T), 339 (1.74T).
* A399949/A399950 (records), A397493/A400121 (heights in order of first appearance), A399965:
  `records.txt`, `b397493.txt`, `b400121.txt`, `b399965.txt`.
* A397740(n)/n ≈ 2.93515 throughout (consistent with the limsup <= 3 conjecture); 2.935101 at 3T.
* The height distribution is strikingly stable: at 3.14·10^12 terms P(1)=31.13%, P(2)=32.76%,
  P(3)=15.68%, P(4)=9.31%, P(5)=4.28% — the same to 3 digits as in the first 10^7 terms.
  Tail: P(a>=100) ≈ 4.9·10^-4, P(a>=1000) ≈ 9·10^-8. 1,126 distinct heights by then.
* Everything previously published in OEIS agrees with this computation (A399763 a(0..55),
  A397493/A400121 330 terms, A399949/A399950 24 terms).

## Milestones

* 1T reached at 01:02 (n = 1,006,096,089,088): A399763 known for a(0..301), 875 distinct heights,
  A397740(n)/n = 2.935109. Files: `at_1T/`. Later milestones (2T, 3T, 5T, 10T) are derived
  automatically on mathb into `/fast/a400000/run2/derived_<T>/`.
* Check of R. Sigrist's comment in the entry (after a record a(n) >= k(k-1) the next k terms are a(i)+1).
  For the giant record the largest such k is 545 (our arithmetic: 545*544 <= 296,961 < 546*545); the stored
  terms a(n+1..n+545) equal a(1..545)+1 exactly, and the pattern continues to 2721 (see `src/echobound.c`).

## Tools (on mathb, in /fast/a400000/src)

* `seqtool DIR get N [M]` — terms a(N..M) in b-file format (random access into the zstd chunks);
  `seqtool DIR find H [K] [FROM]` — first K positions of height H; `seqtool DIR count H [N1] [N2]`.
  Example: `seqtool /fast/a400000/run2 get 147875405263 147875405268`.
* `analyze.py RUN_DIR OUT_DIR --oeis DIR` — A399763 / A399949 / A399950 / A397493 / A400121 / A399965
  b-files from the event log, with OEIS cross-check.
* `hullcheck -n N -c CLAIMED chunks...` — recompute a(N) from first principles; `phullcheck` is the
  multi-threaded version (chunk hulls in parallel, suffix hulls, parallel level histogram).

## Where things are

* Studio (`ssh jeffsponauglejbs@10.1.10.6`): production in `~/a400000/run2` (generator `city13.bin`
  since 10:56, target N = 10^14 — city13 is city10 with the 64/128-bit switch lowered to 2^16 so the
  arithmetic is exact for n < 2^47; like city12 before it, it reproduced production bit for bit before the
  swap (24 progress hashes on the laptop, 4 more on the Studio). Checkpoint + chunk every 2^31 terms).
  To stop: `touch ~/a400000/run2/STOP_WATCHDOG` (wait a minute), then
  `pkill -f run2/city13.bin`; the shipper finishes on its own with `touch ~/a400000/run2/STOP_SHIPPER`.
  To resume: `caffeinate -i ~/a400000/run2/city13.bin -N <target> -d ~/a400000/run2 -c 2147483648 -s -r`.
  `ship.sh` (4 parallel transfers),
  `watchdog2.sh BIN N` (restarts after non-fatal exits; logs to `run2/watchdog.log`).
* mathb (`ssh jbs@10.1.30.21`): `/fast/a400000/run2/` — `seq/seq_<start>.u8.zst` (the sequence:
  1 byte per term, 255 + uint16 for 255..65534, 255 + 0xFFFF + uint32 above; zstd --long=30),
  `ckpt/` (checkpoints), `events.log` (every first appearance and record), `progress.log` (hash, sum,
  max, mex every 2^30 terms), `vstate/` + `status.txt` (verification), `derived_*/` (milestone analyses).
  `/fast/a400000/run1/` is the earlier cap-65,535 run (valid up to 147.1B; it died at the record).
* Sources: `src/` here (city2.c ... city7.c, verify.c, hullcheck.c, analyze.py, ship.sh, recv2.sh,
  verifyd2.sh). Derive sequences from a run directory with
  `python3 analyze.py RUN_DIR OUT_DIR --oeis DIR_WITH_OEIS_BFILES`.

## Running processes and how to stop them

* Studio: generator + `watchdog2.sh` + `ship.sh` (see above). Stop order: `touch ~/a400000/run2/STOP_WATCHDOG`,
  then `pkill -f run2/city13.bin`, then `touch ~/a400000/run2/STOP_SHIPPER` (it finishes in-flight chunks).
  Anything left in `~/a400000/run2/seq/*.u8` (not `.part`) has not been shipped yet.
* mathb: `verifyd4.sh` for run2 below 2·10^13 (stop: `touch /fast/a400000/run2/STOP_VERIFYD`; running jobs finish
  on their own) and `feedall.sh` (stop: `touch /fast/a400000/run2/STOP_FEEDALL`), which feeds the helper verifiers.
* Helpers (`verifyc.sh`, stop: `touch <run dir>/STOP_VERIFYC` on each): mathc `/fast/a400000/run2`, matha and mathg
  `~/a400000/run2`, mathb `/fast/a400000/helper/run2`. Status: `feed/status` and `status.txt` in each run dir.
* Laptop: `lapverify.sh` plain-verifier jobs (`pkill -f lapverify.sh; pkill -x verify_h20`); results
  land in mathb's `vstate/*.lap.ok`.

## If production stops with "height cap exceeded"

That would mean another giant record above 2^20 = 1,048,575 (sight lines above the cap are
discarded, so the run can't continue from a checkpoint). A cap-2^24 build is ready and validated
(`~/a400000/src/city10_h24` on the Studio; 195/195 hashes match through the giant record; 5.3 ns/term).
Rerun from scratch into a new directory, e.g. `caffeinate -i ~/a400000/src/city10_h24 -N <n> -d ~/a400000/run3 -c 2147483648 -s`
(verification tools then need `-DHMAX=16777215` builds). Separately, city13's arithmetic is safe for
n < 2^47 ≈ 1.41·10^14 (city12: 2^46, city10: 2^44); going further needs `BIGV` lowered again (2^15 → n < 2^48).
The mathb verifiers are safe to 2^47 as well (`city12v` is now a link to the memo-free city13 build,
`verify_h20x` is built from `verify_x2.c`).

## How it got fast

R. Sigrist's formulation (every building keeps its horizon slope; a(n) = least h with v(h) = h).
1. Tiers by sight-line level, so only lines near the searched height are touched (~50 ns/term).
2. Memoization: after a step taller than B, the next run of terms <= B depends only on a tiny key
   (the new building plus a few falling sight lines); two levels (B = 64, 192) replay ~99.96% of terms.
3. O(1) update of the running hash over a replayed run (the low 8 bits of FNV-1a evolve separately).
4. Lines above level 4096 get an expiry step instead of upkeep, and replayed runs leave theirs as
   lazily materialized blocks.
Reference implementation: 5.8 µs/term. Now ~1.7 ns/term (laptop M4 Max), ~2.2 ns/term (Studio), about 2,600x
faster. The computation is sequential, so it runs on one core; mathb's cores verify.
The full list, with what each step bought, is in `src/README.md` under "Key optimizations".

## Verification

1. Exact agreement with the reference program (first 10^8 terms), with the OEIS b-file of A400000 (all 10,000
   terms, re-checked at 07:45 against the stored production sequence), and with all published OEIS data on first
   appearances/records (to ~2.3B).
2. Many independent builds (city2/3/4/5/6/7, different tiering, memo depths, caps) agree term for term.
3. (As of 2026-10-27 23:37 the memo-free recomputation is gap-free through n = 10,196,252,360,704, i.e. the
   whole 10T milestone, with no failures.) Every checkpoint segment of the run is recomputed on mathb by a memo-free build (city5v; from n = 1.7·10^13 on,
   city12v); the stored compressed sequence is checked term by term in the same pass. Daemon: `verifyd3.sh`
   (since 07:57); plain samples now use `verify_h20x` (n < 2^46; identical results to verify_h20).
4. A fully independent plain verifier (every sight line, every step; no shared code) on sampled segments.
   As of 01:40 it had confirmed **every term from 1 to 46.2 billion** (a contiguous chain starting from
   the empty city, so this range is verified end to end by a different algorithm — including the record
   1968 and a(56) = 13,886,043,432), plus samples at 68.7B, 103.1B and 137.4B; no failures.
   More samples (post-record, run2) are running on mathb and on the laptop (`*.lap.ok` / `*.pl.ok` in vstate).
   By 04:20 the laptop had confirmed post-record segments at 150.3B (right after the record), 204B, 311B,
   365B, 419B and 526B (all OK,
   stored terms checked) — so the regime after the giant building is independently verified as well.
5. `hullcheck`: recomputes a(n) from first principles (upper convex hull of the stored terms),
   sharing no code or method with the generator. **On the giant record it reproduced
   a(147,875,405,265) = 296,961 exactly** (v(296,961) = 296,961 and v(h) > h for every smaller h;
   all 147.9 billion earlier buildings scanned in 1 h 48 min on mathb). Output: `hullcheck_giant_record.txt`.
   It also reproduced the other new record, **a(66,490,736,512) = 1998** (`hullcheck_record_1998.txt`);
   the third new record, 1968 at 6,148,187,642, lies in the range checked end to end by the plain verifier.
6. Sigrist's comment in the entry (after a record a(n) >= k(k-1) the next k terms are a(i)+1) holds for the
   giant record with k = 545 (the largest k allowed by the inequality); the stored terms continue the pattern to 2721.
