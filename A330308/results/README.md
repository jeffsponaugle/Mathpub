# Result files (copied from the cloud VMs, Oct 20 2026)

Outputs of `a330308` runs, grouped by the machine they ran on; `run_*.sh` are the exact
command sequences. Times are UTC.

## New terms and where their evidence is

| term | found in | independent checks |
|---|---|---|
| A330309 a(12) = 1936133384597 | jeff-model2/scan_0_1e14.txt | jeff-model2/verify_a330309_12_scalar.txt (scalar p^p rescan), jeff-model2/verify_a330309_12_direct.txt (single-thread reference path) |
| A330309 a(13) = 27296327887957 | jeff-model2/scan_0_1e14.txt | jeff-model3/verify_a330309_13_scalar.txt (scalar p^p rescan, other machine) |
| A174106 a(13) = 357417613153241 | jeff-model3/scan_s123_resume.txt | jeff-model3/verify_py_a174106_13.txt (numpy Lucy); jeff-model2/scan_1e14_1e15.txt (sequential scan from 0) |
| A174106 a(14) = 541781239601461 | jeff-model3/scan_s123_resume.txt | jeff-model3/verify_py_a174106_14.txt; jeff-model2/scan_1e14_1e15.txt |
| A330308 a(13) = 578822460095963 | jeff-model3/scan_s123_resume.txt | jeff-model3/verify_py_a330308_13.txt; jeff-model2/scan_1e14_1e15.txt |
| A330308 a(14) = 4380944497538659 | jeff-model3/scan_s123_3e15b.txt | jeff-model1/lucy_a330308_14.txt (C Lucy at p and p-1), jeff-model3/verify_py_a330308_14.txt (numpy Lucy); jeff-model3/scan_all4_1e15_1e16.txt (sequential scan) |
| A330309 a(14) = 4466753957477359 | jeff-model3/scan_all4_1e15_1e16.txt | three-piece recomputation jeff-model1/vt1_0_1e15.txt (scalar code, AMD), jeff-model2/vt2_1e15_2.2e15.txt, jeff-model3/vt3_2.2e15_p.txt, combined with ../combine_totals.py; jeff-model1/lucy_a330309_14.txt |

## Coverage

* Sequential scan of all four sums from 0: jeff-model2/scan_0_1e14.txt (sums at 1e14 = jeff-model2/lucy_1e14.txt),
  scan_1e14_1e15.txt (pi(1e15) and sums = `lucy 1e15`), scan_1e15_1e16.txt (to 1.058e15, then moved to
  jeff-model3), jeff-model3/scan_all4_1e15_1e16.txt (to 5.7e15; continuing on model3).
* Sums of p, p^2, p^3 in Lucy-seeded ranges: [1e14, 2.9e14] jeff-model3/scan_s123_1e14.txt, [2.9e14, 6e14]
  scan_s123_resume.txt (sums at 6e14 = `lucy 6e14`), [3e15, 3.43e15] scan_s123_3e15.txt, [3.43e15, 5.47e15]
  scan_s123_3e15b.txt; [6e14, 3e15] jeff-model1/scan_s123_6e14.txt, [6e15, 1e16] scan_s123_6e15.txt (count at
  1e16 = known pi(10^16)), [2e16, 2.89e16] scan_s123_2e16.txt; [5.47e15, 6e15] jeff-model2/scan_s123_5e15_6e15.txt,
  [1e16, 1.31e16] scan_s123_1e16.txt. The ranges marked "(interrupted)" in their summary line continue from their
  checkpoints in later files on the same machines.
* `selftest_v4.txt` on each machine: the 22-check selftest of the build that produced the later runs.
