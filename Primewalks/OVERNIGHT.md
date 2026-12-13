# Overnight run, 2026-11-06/07: searching for a(5)

Sequence (rule-d walk; a(k) = first step passing a point already passed k times):
34, 46, 895944, 198037530658, a(5) > 10^14 (exact) / a(5) > 999,988,645,593,087 ≈ 10^15 (fast).

## What ran

| job | machine | method | result |
|---|---|---|---|
| exact 10^14 | math1, 44 cores, 5.6 h | `passwalk_par` sort mode, lookback 2^29 (every same-line pair up to 1.67·10^7 runs apart) | **no point passed 6 times: a(5) > 10^14**; 149 five-pass points, 96,744 pieces with c = 3, 6 with c = 4; largest same-line distance 1,342,446 runs |
| fast pass A to 10^15 | Mac (chunks 0–28,699) + math1 (28,700–58,206) | window W = 2^13, chunk files in `chunks_w13/` | done 16:18 UTC; join (`-K 6`, 24 s on math1): **no point passed 6 times up to N = 999,988,645,593,087** |
| fast pass A toward 2·10^15 | math1 only (chunks 58,207–116,414) | same | running since 16:20 UTC (~13.5 h); `~/Primewalks/after_2e15.sh` on math1 joins it when done → `~/Primewalks/join_2e15_K6.log` |
| interim fast joins (`-K 6`, ~20 s each) | Mac | meetings of c ≥ 3 pieces + pass B on c ≥ 4 pieces | a(5) > 9.9987·10^13, > 2.33·10^14, > 3.61·10^14, > 4.72·10^14 |

Growth of the structures a sixth pass needs:

| N | pieces with c = 4 | five-pass points on them | meetings of perpendicular c = 3 pieces |
|---|---|---|---|
| 10^13 | 1 | 4 | 0 |
| 10^14 | 6 | 35 | 0 |
| 2.33·10^14 | 10 | 48 | 0 |
| 3.61·10^14 | 22 | 82 | 0 |
| 4.72·10^14 | 24 | 88 | 0 |
| 9.9999·10^14 | 59 | 265 | 0 |

## Checks of the fast mode against exact results

* Up to 9.9987·10^12: all 34 five-pass points of the exact 10^13 run reproduced,
  every pass step identical (full CMIN = 3 pass B).
* Up to 9.9987·10^13: all 35 five-pass points the `-K 6` join finds (those on
  c = 4 pieces) are in the exact 10^14 list with identical steps; both runs find
  the same 6 pieces with c = 4.
* `-K` meeting evaluation: with CMIN = 2, K = 5 at 10^10 the set of all points
  with ≥ 4 passes (515 points, all steps) equals a full CMIN = 2 run.

## Caveat of the fast mode

Same-line pairs more than 8,192 runs apart are not detected (the exact 10^14 run
had 1,869 such pairs out of 6.5·10^8; none is involved in any five-pass point up
to 10^14). Crossings are exact at any distance.
