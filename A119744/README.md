# A119744: following numbers through the digits of π

A C tool for exploring [OEIS A119744](https://oeis.org/A119744) and the family of sequences behind it, plus the results of running it on up to 10^11 digits of π.

| File | Contents |
|---|---|
| `a119744.c` | The tool. The source comments document every function's inputs, outputs, and failure modes. |
| `Makefile` | `make`, `make install` (to `PREFIX`, default `/usr/local`), `make clean` |
| `a119744seed0to100.txt` | `--short` output for seeds 0–100, first 10^10 digits |
| `a119744seed0to1000.txt` | Seeds 0–1000, first 10^10 digits. Identical to the file attached to the OEIS entry as `a119744.txt`. |
| `a119744_seq_0_to_100_100Blimit.txt` | Seeds **1–1000** (despite the name), first 10^11 digits |

## The problem

Number the digits of π from 1, counting the leading 3:

```
position  1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 ...
digit     3 1 4 1 5 9 2 6 5  3  5  8  9  7  9 ...
```

For a number n, let **f(n)** be the position where the decimal string of n first begins. For example f(13) = 111, because "13" first appears at digits 111–112. (The function f is [A032445](https://oeis.org/A032445).) A119744 starts at 13 and applies f over and over:

```
13 → 111 → 154 → 3645 → 2699 → 1394 → 526 → 613 → 971 → 39 → 44 → 60 → 128 → 149 → 2607 → ...
```

Every starting value s gives a sequence like this. The OEIS entry calls the one starting at s "s*s*" and lists s0 through s25. Because f is an ordinary function, each sequence can only end up doing one of three things:

- **Loop.** Once a value repeats, the sequence cycles forever. For example s1 = 1, 2, 7, 14, 2, 7, 14, … and s5 = 5, 5, 5, ….
- **Join another sequence.** If it reaches a value another sequence passes through, the two are identical from then on. s13 reaches 149, which is also the 4th term of s6, so A119744 *is* s6 from that point on.
- **Keep growing.** A d-digit string typically first appears somewhere around position 10^d, so terms tend to grow. Eventually a term's first occurrence lies past the end of any finite set of digits, and the sequence's fate is unknown. The OEIS entry asks of s13: is there a cycle or not?

The tool computes these sequences against a file of π's digits, detects loops and joins, and reports which sequences are still unresolved when the digits run out.

## How it works

### Searching a huge digit file without loading it

Useful digit files hold 10^10 to 10^12 digits (10 GB to over 1 TB), so the tool never loads or indexes them. To compute f(n), it streams the file from the beginning through a [Knuth–Morris–Pratt](https://en.wikipedia.org/wiki/Knuth%E2%80%93Morris%E2%80%93Pratt_algorithm) matcher for the digits of n and stops at the first match.

- **Memory is fixed:** one read buffer (8 MiB by default), whatever the file size.
- **Each byte is read once, front to back.** KMP never backs up in the input, and sequential reads are the fastest case for disks and OS read-ahead.
- **File formats:** non-digit bytes ("3.", line breaks) are skipped and don't count as positions. A decimals-only file ("1415…") gets a synthetic leading 3, so positions keep the OEIS convention.

The trade-off is I/O. Finding a term at position p costs a scan of about p digits, and every search starts again at the beginning of the file. A sequence that outruns the file ends with a scan of the whole file (or of the `-n` limit).

### Loops and joins

For **loops**, the tool remembers the current sequence's terms. A repeat closes a cycle and the tool reports `(loops)`.

For **joins**, in a range run (`-s lo-hi`) the tool keeps every term of every finished seed, with the seed and term number it came from. When a later sequence reaches one of those values, it stops and reports `(seq A offset B)`: from here on, this sequence is sequence A from its term B. This also saves work. s13 stops at 149 instead of re-deriving everything s6 already computed.

### Classifying a range

After a range run, each seed is classified by the fate of the sequence it ends up in:

- **looping**, either directly or by joining a looping sequence;
- **unbounded**, meaning not resolved within the digits searched. This splits into the distinct sequences that ran off the end of the search themselves ("unique") and the seeds that joined one of them.

### Cost

For a range of seeds, I/O is nearly all of the cost. The 10^11-digit survey of seeds 1–1000 below called for about 4×10^13 digit reads, roughly 42 TB before any help from the OS cache. About half went to the 202 searches that scanned all 10^11 digits without finding a match. The other half went to searches that found terms deep in the file.

If more surveys are planned, two changes would cut that by orders of magnitude:

- **First-occurrence tables.** One pass over the file can record the first position of every string of up to k digits (about 10^k entries; k = 9 needs roughly 9 GB of RAM). After that, f(n) for any n below 10^k is a table lookup.
- **Batched searches.** The remaining large terms could all be searched for in one multi-pattern pass (Aho–Corasick, for instance) instead of one pass each. The 202 failing searches would then cost one scan instead of 202.

## Building and running

```bash
make
./a119744 pi.txt                          # A119744 itself, one line per term
./a119744 --short -s 0-25 pi.txt          # reproduces the OEIS example table
./a119744 --short -s 1-1000 -n 100B pi.txt > survey.txt
```

| Option | Meaning |
|---|---|
| `-s N` or `-s LO-HI` | Starting value, or a range of them run in turn. Default 13, i.e. A119744. |
| `-n DIGITS` | Search only the first DIGITS digits, so a big file can be probed shallowly. Accepts suffixes K/M/B/T (any case) and e-notation: `500M`, `2.5b`, `1e10`, `4T`. |
| `--max TERMS` | Stop each sequence after TERMS terms. |
| `--short` | One comma-separated line per seed instead of one line per term. |
| `-b MB` | Read buffer size in MiB, 1–4096 (default 8). |
| `-h` | Help. |

**The π file** is plain text in any of these forms: `3.14159…`, `31415…`, or `14159…`. It must be a regular file, because every search rewinds it, so pipes and `<(xzcat …)` won't work. [y-cruncher](http://www.numberworld.org/y-cruncher/) can compute 10^11+ digits on a workstation, and its decimal output files work as-is. If the file starts with other digits, the tool prints a warning and uses it as-is, so digit files of other constants work too.

### Output

The default output is one line per term:

```
a(1) = 13
a(2) = 111   ("13" found at position 111, scanned 112 digits)
a(3) = 154   ("111" found at position 154, scanned 156 digits)
...
```

With `--short`, each seed gets one line, with a `s<seed>:` prefix in a range run. The ending says how the sequence stopped:

```
s5: 5,5 (loops)                                         a value repeated
s13: 13,111,154,...,128,149 (seq 6 offset 4)            joined s6 at its 4th term
s6: 6,8,12,149,...,11670798241,>100000000000            next term not in the first 10^11 digits
s13: 13,111,154,...                                     stopped by --max
```

A range run ends with a summary. Seed lists in brackets are shown only for ranges of 25 seeds or fewer.

```
--- summary: seeds 1-1000 (1000 sequences) ---
looping (or joins a looping sequence): 166
unbounded (no end within 100000000000 digits): 834
  unique unbounded (hit end of file themselves): 202
  joined another unbounded sequence: 632
```

During searches longer than about 16M digits, a progress line appears on stderr when stderr is a terminal. In `--short` mode it sits on the row below the unfinished sequence line:

```
s6: 6,8,12,149,2607,23047,21876,361554,403706,1674698
searching "1674698": 41.6%
```

When the search ends, the progress line is erased and the sequence line continues where it left off. The progress line never appears in redirected output, and it is skipped when `TERM` is unset or `dumb`.

Exit status is 0 on success (including sequences left unresolved), 1 for file, read, or memory errors, and 2 for a bad command line.

### Known limitations

- **Progress line and the cursor.** The progress line works out where the cursor is from the program's own output. It assumes a pipe on stdout leads to the same terminal, as with `| tee`. If it doesn't (`| grep …`), or if the terminal is resized during a search, later progress lines or the shell prompt can end up a few columns off. Results are never affected.
- **Progress percentage.** It is measured against the file size in bytes, so a file with line breaks finishes a full scan slightly below 100%.
- **`--max` and the last term.** The last term of a sequence cut off by `--max` isn't checked for loops or joins. Such seeds are counted as "undetermined" in the summary.
- **Very large ranges.** The join check compares each term against every earlier term, so its cost grows quadratically. That is negligible next to the I/O for a few thousand seeds, but noticeable from about 10^5 seeds up.

## Results

All three result files agree with each other wherever they overlap. Every term small enough to check also matches an independent computation of the first 1.75 million digits. In addition, eleven terms were spot-checked against Google's [pi.delivery API](https://pi.delivery/), including the three new A119744 terms and positions up to 6.8×10^10, and all of them matched. These spot checks confirm that each string occurs at the stated position. Only a full scan, which is what the tool does, can show that it is the *first* occurrence.

### A119744

Twenty-four terms are now known:

> 13, 111, 154, 3645, 2699, 1394, 526, 613, 971, 39, 44, 60, 128, 149, 2607, 23047, 21876, 361554, 403706, 1674698, 19210577, 242653541, 1386797891, 11670798241

a(22)–a(24) came from these runs and were contributed to OEIS on 2026-09-19. The string "11670798241" does not occur in the first 10^11 digits, so **a(25) > 99,999,999,990**.

### Cycles

Every looping sequence from seeds 1–1000 ends in one of four cycles:

| Cycle | Length | Seeds 1–1000 that end in it | Smallest seed |
|---|---|---|---|
| 2 → 7 → 14 | 3 | 97 | 1 |
| 5 | 1 | 51 | 5 |
| 40 → 71 | 2 | 11 | 40 |
| 296 → 1060 → 13737 → 133453 → 646539 → 294342 → 141273 | 7 | 7 | 147 |

The OEIS entry's s0–s25 examples show only the first two cycles. The 2-cycle works because "40" first appears at position 71 and "71" first appears at position 40.

A 1-cycle (fixed point) needs a number that is its own first position. Such a number must also be "self-locating", appearing at its own position; [A057679](https://oeis.org/A057679) lists those in this numbering: 5, 242424, 271070, 9292071, 29133316, 70421305, …. Being self-locating isn't enough, because an earlier occurrence also counts.

- **271070 is a fixed point**: "271070" first appears at position 271070. No seed up to 1000 leads to it.
- **242424 is not**: "242424" already appears at position 242422.
- **Still to check:** whether 9292071, 29133316, and 70421305 are fixed points can be settled with a 10^11-digit file, by running `./a119744 --short -s 9292071 --max 2 pi.txt`.

### Survey of seeds 1–1000

| Digits searched | Looping | Unresolved | Distinct unresolved sequences | Seeds joined to one of them |
|---|---|---|---|---|
| 1.75×10^6 | 165 | 835 | 208 | 627 |
| 10^10 | 166 | 834 | 202 | 632 |
| 10^11 | 166 | 834 | 202 | 632 |

Between 1.75×10^6 and 10^10 digits, six of the 208 unresolved sequences resolved. s991 fell back into the 2 → 7 → 14 cycle, and five others merged with other unresolved sequences. Between 10^10 and 10^11 digits nothing changed: the same 202 sequences remain unresolved, and no seed changed fate.

Among seeds up to 100, the distinct unresolved sequences start at 6 (which A119744 joins), 18, 20, 22, 24, 27, 28, 37, 45, 52, 55, 66, 73, 76, 77, 91, and 100.

### Notable sequences

- **s666 has the largest climb that came back down.** It reached 3,323,425,995 at term 38, then fell to 123 nine terms later and joined s123. The fall was a chain of unlikely steps, each a string turning up far earlier than its length would suggest: "542960576" first appears at position 1,453,135, "3654909" at 183,955, "614445" at 9444, and "9384" at 123.
- **s991 reaches the largest value of any looping sequence.** It climbs to 6,663,064, then falls into the 2 → 7 → 14 cycle.
- **s401 takes longest to settle into a cycle:** 29 terms before it enters one.
- **s467 has the longest unresolved line** in the 10^11 survey: 82 terms.
- **The OEIS example's open sequences**, extended. Each continues from the last value shown in the OEIS example, and each next term lies beyond the first 10^11 digits:
  - s6 / A119744: … 19210577, 242653541, 1386797891, 11670798241
  - s18 (and s19, which joins it): … 10748112, 382276883, 3452421232, 12440277026, 61092251817
  - s20: … 20801035, 381690975, 356353839, 1124906865, 19026381100, 43509696669, 5545996136, 2889493313, 28904646371, 14920403452, 51440464180, 37601500080
  - s22: … 128149562, 1679838210, 15551857758
  - s24: … 114041877, 326100812, 354143215, 994507224, 100007651, 284887905, 1141353432, 17968047047, 21472393198

### Will the unresolved sequences ever loop?

Nobody can prove it either way; even whether π's digits are statistically random ("normal") is unproven. But there is a standard heuristic. Suppose π's digits behave randomly. Then the first occurrence of a d-digit string is at a position spread roughly exponentially around 10^d, which puts the next term at about d − 0.25 digits on average. A term's digit count is the *ceiling* of its size, so each step gains about a quarter of a digit: terms grow about 1.8× per step on average. In a simulation of this random model, the chance of ever falling back below 100 is:

| Current term | Chance of ever falling below 100 |
|---|---|
| ~10^3 | ~10% |
| ~10^5 | ~1.4% |
| ~10^7 | ~0.15% |
| ~10^10 | ~0.01% |

The data fit this picture broadly. Loops are almost always caught while terms are small, and nothing changed between 10^10 and 10^11 digits. But the data are also a reminder that falls happen. Twelve sequences in seeds 1–1000 fell from above 10^6 to below 10^4, and s666 fell from 3.3×10^9 to 123. "Unresolved" does not mean "escapes to infinity". It means escape becomes steadily more likely the longer a sequence stays unresolved.

## OEIS status (checked 2026-10-12)

- **A119744**, revision 16 (2026-09-20): a(22)–a(24) added from these runs (Jeff Sponaugle, 2026-09-19), along with a link to `a119744.txt` and a comment summarizing the 1000-seed survey.
- **Related entries**, with their last revisions:
  - [A097614](https://oeis.org/A097614): the same iteration started from 0, with positions counted from the first digit after the decimal point. Revision 28, 2024-12-05, which added a(33) from Michael S. Branicky.
  - [A032445](https://oeis.org/A032445): the map f itself, in this numbering. Revision 27, 2025-02-16.
  - [A176341](https://oeis.org/A176341): f with the 3 at position 0. Revision 43, 2026-04-08.
  - [A057679](https://oeis.org/A057679): the self-locating numbers. Revision 77, 2024-07-06.

Corrections worth making in a future edit of A119744:

1. **Wrong depth in the link title.** The attached `a119744.txt` is the 10^10-digit run of seeds 0–1000 (its unresolved lines end `>10000000001`), but the link title says 100B digits. The 10^11-digit run is `a119744_seq_0_to_100_100Blimit.txt` in this directory.
2. **Two counts in the comment are off by one.** For s1–1000 at 10^11 digits, the counts are 166 looping and 834 unresolved, and the unresolved split into 202 distinct sequences plus 632 seeds that join one of them. The comment says 167 looping, which is the count for s0–1000, where s0 also loops. It also says 633 joined, but 834 − 202 = 632.
3. **Extend the example.** The "next term > 2*10^8" lines for s6/s13, s18, s20, s22, and s24 can be extended with the terms listed above. The 2-cycle (40, 71), the 7-cycle, and the fixed point 271070 could be noted next to the two cycles the example already shows.
