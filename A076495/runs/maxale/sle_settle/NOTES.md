# sle on the settle searches for n = 6982 and 9822 (2026-12-03)

These are the same slices as the Sage settle runs on atom1 (`~/maxale/slices.sh`): x = 2^m·odd for k = 1..7, every x ≤ U, where U is the 2^k·p bound.
- `named_*.txt` and `atom1_jobs_*.txt` are byte-identical.
- `c*.job` is the same list without the slice names.

Run on the laptop as `nice -n 10 ./sle -X -t 14 cN.job > cN.out 2> cN.err`.
- `sle` is the build of the 22:10 source (`maxale/c/sle.c` md5 bed654364cacacae86dca1087cfb00cc; binary md5 737f1eac656fdc50d237fc9cae3582c1).
- `-X` is the exact mode, which visits the same nodes as sigma_linear_eq.sage.

Each run is checked with `python3 -I check_settle.py JOB OUT ERR c U [SAGE_OUTPUT]`. The script checks:
- that every slice ran, and that each STAT line's solution count matches the SOL lines;
- σ of each solution, from its own factorization;
- that the slices cover every x ≤ U once for each k;
- that k ≤ 7 (Robin's bound);
- optionally, that the solutions match Sage's.

It fails on an output with a slice removed and on one with a false solution added.

| n | U | slices | nodes | wall (14 threads) | solutions |
|---|---|---|---|---|---|
| 6982 | 604462905968369738973184 | 553 | 27,474,030 | 5.5 s | one: x = U = 2^39·1099511620793 (k = 2), the same as Sage's `runs/maxale/settle_6982.txt` |
| 9822 | 2417851628428755629768704 | 567 | 3,912,866,897 | 438 s | one: x = U = 2^40·2199023245729 (k = 2), the same as Sage's `runs/maxale/settle_9822.txt` |

So a(6982) = 2^39·1099511620793 and a(9822) = 2^40·2199023245729, each by both Sage and sle.

Nearly all of 9822's nodes are in the odd k = 2 slice: 3,882,230,423 of them, 432 s. That is about 210 times 6982's odd slice (18,211,813 nodes), which is why the Sage run was so slow.

## Sage's settle_9822 (finished 2026-12-04 01:53:11 on atom1)

- 567/567 jobs, one solution (k = 2, x = 2417851628428755629768704), 0 failed.
- Wall 199,124 s (55.3 h), of which 11.9 h it was paused for the a(5) 10^42 run and about 11.7 h it shared atom1 50/50 with that run.
- Its odd k = 2 slice alone took 184,459 s of wall time on 20 cores, against sle's 432 s on 14 threads.
- Copied to `runs/maxale/settle_9822.txt` (md5 fdd861ddc85248a8fd117b3eafdbebec, the same on atom1). Besides JOB and SOL lines it has only Sage's three banner lines per job.
- `python3 -I check_settle.py c9822.job c9822.out c9822.err 9822 2417851628428755629768704 ../settle_9822.txt` passes: Sage's solutions equal sle's.
- Sage's 567 JOB lines are exactly the job file's slices.
