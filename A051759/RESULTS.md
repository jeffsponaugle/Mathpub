# Queens attacking exactly k others — overnight results

Attack = nearest queen in each of the 8 directions. Counts are up to the 8 symmetries of the square.

## k = 3 (A051759, offset 2; A051570 is the same with offset 3; A051569 is a variant)

N = 2*floor((6n-2)/5) queens (= A051756(n); attained for every n below, so the conjecture holds there).

| n | N | a(n) | labeled | status |
|---|---|------|---------|--------|
| 2..9 | | 1, 2, 4, 31, 307, 2, 9, 755 | | reproduced |
| 10 | 22 | **39302** | 314356 | confirms A051569's value |
| 11 | 24 | **2652241** | 21213456 | new; confirmed by a second full run without symmetry pruning |
| 12 | 28 | **59** | 324 | new (checked with and without symmetry pruning) |
| 13 | 30 | **13697** | — | new (all 280 parts validated); re-check queued |

A051569 lists a(6) = 304. Exhaustive search gives 307 (matching A051759), so 304 is an error.

## k = 2 (A051758, offset 2; A051568, offset 3)

N = 2n-2 (A051755). Runs with N = 2n-1 found no solutions for any n = 3..18, each searched twice (with and without symmetry reduction), so A051755 = 2n-2 is confirmed for those n.

Conjecture (fits every term): a(n) = 3*2^((n-3)/2) - n for odd n >= 5, and 2^((n-8)/2) + 1 for even n >= 8. The even formula predicted a(18) = 33 before it was computed. Every maximal placement for n <= 9 forms a single closed loop through all the queens, with at most one crossing.

| n | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 |
|---|----|----|----|----|----|----|----|----|----|
| a(n) | 3 | 37 | **5** | **83** | **9** | **177** | **17** | **367** | **33** |

n = 10, 11 agree with A051568. n = 12, 13, 14 were also checked without symmetry pruning (labeled counts 40, 664, 72).

## k = 4 (A051571)

The general program reproduces 0, 0, 0, 1, 3, 40, 615 for n = 3..9. Going beyond the known n = 11 is out of reach (each n is ~70x slower).

## Method

Every line (row, column, diagonal) holding j queens adds 2(j-1) to the total attack count, so kN = 8N - 2E, where E is the number of lines with at least one queen. That fixes how many of the 6n-2 lines must be empty. The search fills cells row by row and uses the exact remaining-count identity (8-k)R = D + 2f to cut dead branches:
- R = queens still to place
- D = attacks still missing on placed queens
- f = currently empty lines that will later get a queen

It also uses lookahead: a cell is unusable if it lies on a line whose last queen already has k attacks. A solution is counted only if it is the lexicographic minimum of its 8 images.

Code: `q3g.c` (`./q3g n k N [parts part]`, `NOSYM=1` disables symmetry pruning). Raw totals: `results.txt`, `crosscheck.txt`.

## Machines and dispatching

- **local**: this Mac (M4 Max, 14 cores).
- **studio**: Mac Studio (M2 Ultra, 24 cores), `ssh jeffsponauglejbs@10.1.10.6`, binary at `~/A051759/q3d`. It was checked against this Mac on identical parts.
- `dispatch3.py` farms out pieces. Every piece runs **detached** on its machine and writes its result to `jobs/` there. The dispatcher collects finished pieces every 20 s, so a Wi-Fi drop, SSH reset or dispatcher restart loses no work. (The earlier dispatchers tied each studio job to a live SSH connection; a Wi-Fi blip at 14:39 killed all 24 studio jobs at once.)
- It re-reads `hosts.txt` (machines) and `runs.txt` (runs in priority order) every cycle, so either can be edited while it runs. `touch STOP` makes it stop launching and exit once its pieces are collected. Restart it with `nohup caffeinate -i python3 dispatch3.py > dispatch3.out 2>&1 &`.
- Authoritative totals are the `FINAL ... (validated by ...)` lines in `results.txt`. Each one is written only after every piece has been re-read and checked. Plain run.sh summary lines can be partial when pieces ran on studio.
- k=3 n=14 was not attempted. Extrapolating from n=8 to n=13 gives roughly 7,000-8,000 CPU-hours.
