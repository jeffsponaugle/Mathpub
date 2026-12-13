# A140595 — making the definition precise and extending it

A140595 is the tree diagram in the Example of A140485 read by columns.
The diagram shows the trajectories of f(n) = n + A396771(n), where A396771(n) is the second-smallest non-divisor of n.

## The rule (reproduces the original diagram)
- **Columns:** n is in column floor(n/4). Every arrow points right, because f(n) - n >= 3, and f(n) - n >= 5 when 4 | n.
- **Rows:** the top row is the trajectory of 1. Every other row starts at a number not of the form f(m). It follows that number's trajectory up to, but not including, the first term lying on the trajectory of a smaller number (the attachment point).
- **Row order:** depth-first. The rows attached to a row R go below R, ordered left to right by attachment point, each followed recursively by its own sub-rows. Rows attached at the same point are ordered by decreasing last term.

## Results
- Every trajectory joins A140485 within 17 steps (computer-assisted proof mod 840; see `verify_merge.py`). So the diagram is a single tree and the order is well-defined.
- The published terms are reproduced except a(31), a(32), which become 33, 32. This is forced by the chart error 28->32 (correct: f(28) = 33).
- The alternative tie-break (`leaf`: increasing first term) would also swap a(28), a(29) to 30, 29.

## Files
| file | purpose |
|---|---|
| `a140595.py` | reference implementation: `python3 a140595.py N [pred\|leaf]`, plus chart drawing |
| `oeis_prog.py` | compact program for the OEIS %o field |
| `crosscheck.py` | independent check using the pairwise meeting-point rule |
| `verify_merge.py` | proof that all trajectories merge (mod-840 analysis, plus a direct check for n < 10^6) |
| `checkchart.py` | parses an ASCII chart; checks each arrow is an f-step and gives the column reading |
| `b140595.txt` | b-file, n = 0..9999 (`b140595_100000.txt`: 10^5 terms) |
| `OEIS_edit_A140595.txt` | proposed new entry text for A140595 |
| `OEIS_edit_A140485.txt` | proposed fix of the A140485 example diagram, plus a comment |
| `chart_*.txt` | original, minimally fixed, and canonical diagrams |
