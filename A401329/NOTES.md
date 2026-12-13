# A401329 — status (paused 2026-11-06)

## Search (done)
- `search.c`: for each start n, follow the orbit until it drops below n, returns to n
  (new cycle), or enters a cycle above n (Brent). Per-chunk results in `out/` (chunks of 1e8).
- Every start 2 .. 1e11 checked. Below 1e9 it reproduces exactly 2, 3286, 4210, 5182, 54214,
  127330; nothing new in 1e9 .. 1e11. Longest excursion 467 steps; max value 4.97e17 (< 2^62 guard).
- Suggested OEIS comment: `a(7), if it exists, exceeds 10^11.`

## Heuristic "is there a next term?" (in progress)
- `near.c`: same orbits, but records every step landing within 2^24 of the start
  (offset d = T^L(n) - n), by sign and log2|d|, plus excursion-length histogram.
- `analyze.py`: aggregates `near_out/` by dyadic scale. 279 of 489 sample pieces done
  (task lists `near_tasks_*.txt`; rerun missing ones = lines with no file in `near_out/`).
- Finding so far: near returns occur at ~0.5 per offset value per unit of ln n, flat in d and
  across all scales 2^12 .. 2^38. If exact returns (d = 0) followed the same rate there would be
  ~6.8 cycles with least element in [2^17, 1e11]; there are none (Poisson P ~ 0.1%), while
  [2^12, 2^17) has 4 vs ~1.7 expected. So exact cycles are suppressed relative to near misses
  as n grows. No bias in d mod 2..12.
- Next idea to test: an exact cycle must close up mod every small prime p not among its q's
  (the lpf constraints along a periodic orbit), which a near miss never has to. Plan: for each
  near return, build the composed affine map F(x) = (Cx - E)/M of its itinerary, take its fixed
  point mod p, and compare feasibility with a random start (estimate E[rho]). Dumps of small-|d|
  near returns (made with `near_dumps/neard.c`, lines `D d n L`): `near_dumps/dump.txt`
  (n in [2^17, 2^24)) and `near_dumps/dump_small.txt` ([2^12, 2^17)).
