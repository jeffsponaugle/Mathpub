# pipal — searching Pi for OEIS A279885

## The problem

[OEIS A279885](https://oeis.org/A279885) is **"First n-digit palindrome in
the decimal expansion of Pi."** For each length n = 1, 2, 3, ... the term
a(n) is the leftmost window of n consecutive digits of Pi that reads the
same forwards and backwards. Digits are indexed with the leading `3` as
digit 0 (so a(1) = 3 at index 0), and a term may begin with `0` — the OEIS
entry notes a(10) = 0136776310 — so terms are digit strings, not numbers.

Short palindromes are everywhere (a random n-digit window is palindromic
with probability 10^−⌊n/2⌋), but each additional pair of digits makes the
next length ten times rarer. Finding a(20) already required most of 10^9
digits, and a(22)+ requires scanning on the order of 10^11 digits and up.
The computational problem is therefore: scan a pi digit file that may be
**10+ trillion digits (10+ TB)**, in one pass, single-threaded, without
missing the first occurrence of any length.

## The technique

The naive method — test every window of every still-missing length at every
position — costs a comparison per pending length per digit, hopeless at
10^13 digits. `pipal` instead enumerates **palindrome centers**:

- Every odd-length palindrome has a center digit c, and exists with radius
  r when digit[c−k] = digit[c+k] for k = 1..r (length 2r+1).
- Every even-length palindrome is centered between digits c and c+1, with
  radius r when digit[c−k+1] = digit[c+k] for k = 1..r (length 2r).

At each position the program expands both centers outward while digits
match, capped at maxlen/2. Because pi's digits behave randomly, each
comparison fails with probability 0.9, so expansion costs ~2.2 comparisons
per digit **regardless of file size or how many lengths remain missing**.
A maximal palindrome of length m centered at c contains palindromes of
lengths m−2, m−4, ... at the same center, so one expansion settles every
pending length it covers at once.

Why this finds *first* occurrences: for fixed n, a window starting at s has
its center at a constant offset from s, so sweeping centers left to right
sweeps the length-n windows in start order. The first center whose maximal
palindrome reaches a missing length n is the first n-digit palindrome in Pi.

The file is streamed through a sliding window (~12 MB constant memory):
non-digit bytes (the `3.`, newlines, spaces) are filtered out, each center
is evaluated once maxlen/2 digits of right context are buffered, and
processed digits are discarded. Measured throughput is ~300 M digits/s from
page cache on a single core, so a 10-trillion-digit scan is ~9 CPU-hours
and typically I/O-bound.

**Correctness checks:** results on the first 10^6 digits (values *and*
positions, a(1)–a(13)) match OEIS and an independent brute-force script,
including the leading-zero a(10); a stress build with a 200-digit window
(`-DDBUF_CAP=200u`), which forces thousands of window slides, produces
byte-identical output, confirming results are independent of buffer
boundaries.

### Build and run

```
make
pipal [-o outfile] [-n maxlen] pifile
```

- `pifile` — decimal digits of pi; `3.14159...` text, wrapped lines, or raw
  y-cruncher output all work.
- `-o outfile` — write results there instead of stdout. Each term is
  flushed as found, so an interrupted multi-hour run keeps its results.
- `-n maxlen` — longest length tracked (default 64, max 128); the scan
  stops early once every length ≤ maxlen is found.

Output is TSV — `n <TAB> start_index <TAB> palindrome` — plus `#` summary
comments; progress appears on stderr every 10^9 digits on a terminal.

## The solutions found

Known terms (OEIS entry revision 65, Sep 2026):

| n  | a(n)        | index  | n  | a(n)                  | index  |
|----|-------------|--------|----|-----------------------|--------|
| 1  | 3           | 0      | 12 | 450197791054          | 273840 |
| 2  | 33          | 24     | 13 | 9475082805749         | 879326 |
| 3  | 141         | 1      | 14 | 95715977951759        |        |
| 4  | 3993        | 43     | 15 | 697763767367796       |        |
| 5  | 46264       | 19     | 16 | 4855796336975584      |        |
| 6  | 999999      | 762    | 17 | 42611063036011624     |        |
| 7  | 1736371     | 640    | 18 | 700015327723510007    |        |
| 8  | 23911932    | 3732   | 19 | 5851405951595041585   |        |
| 9  | 398989893   | 6577   | 20 | 74054579700797545047  |        |
| 10 | 0136776310  | 16061  | 21 | 483737413000314737384 |        |
| 11 | 21348884312 | 247146 |    |                       |        |

Indices are this tool's verified 0-based positions of the first digit;
they are filled in where the term lies within the first 10^6 digits (the
extent verified here). OEIS does not publish positions.

- a(6) = 999999 is the Feynman point — the famous run of six 9s.
- a(8)–a(15) were added by Michael De Vlieger (Jan 2017); a(16)–a(20) by
  Michael S. Branicky (Jan 2022), who confirmed no further terms lie wholly
  within the first 10^9 digits.
- **a(21) = 483737413000314737384 was added by Jeff Sponaugle, Sep 19
  2026** — found with this tool, the first term beyond the 10^9-digit
  frontier.
- Cross-references: A000796 (digits of Pi), A002113 (palindromes), A226486,
  A280631.

## What could be found next

a(22) is the open frontier. A scan of N digits expects about
N · 10^−⌊n/2⌋ n-digit palindromes, the first near position 10^⌊n/2⌋. For a
10^13-digit scan:

| n      | expected count | chance ≥ 1 exists | expected first position |
|--------|----------------|--------------------|-------------------------|
| 22, 23 | ~100 each      | ~certain           | ~10^11                  |
| 24, 25 | ~10 each       | ~99.995%           | ~10^12                  |
| 26, 27 | ~1 each        | ~63% each          | ~10^13                  |
| 28, 29 | ~0.1 each      | ~10% each          | ~10^14                  |

So a full 10-trillion-digit run should deliver a(22)–a(25) with near
certainty, has roughly even odds on each of a(26) and a(27), and would be
lucky to see more. Since a "first occurrence" is only established by
checking every earlier window, terms must come from a scan covering all
digits from the start — exactly what this tool does in one pass. Reaching
a(28) and beyond will likely take 10^14–10^15 digits, past the largest
published pi computation (~3 × 10^14 digits as of 2025).
