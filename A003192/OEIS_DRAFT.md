# Draft OEIS edits

Text in the OEIS's own style, ready to paste into the edit forms.  Replace
`_Your Name_` with your OEIS signature, here, in `results/computation_notes.txt`
(line 5) and in `uk.cpp` (line 4).  Everything stated here is backed by the
files in this directory (see `README.md`).

Checked against the live entries on 2026-11-13: both are approved with no
pending edits.  A003192 stops at a(9) = 47 and A157416 at a(10) = 54, and each
has a b-file with exactly those terms.

---------------------------------------------------------------------------

## Files to upload

The OEIS lets you choose each file's name, but it must begin with the
sequence's A-number in lower case (b-files are always `bNNNNNN.txt`).  Names
ending in `.txt` or `.svg` are kept; any other text file gets `.txt` appended,
so name the program `a003192.cpp.txt` yourself.  Pictures may also be pdf, gif,
jpg, png or tiff.  After each upload the edit page shows a link template; every
file needs its own link (the lines under LINKS below).  A003192 already has
`a003192.pdf`, `a003192_1.pdf`, `a003192_2.pdf` and `a003192.gif`; the names
below avoid them.

| file here | upload to | name it | what it is for |
| --- | --- | --- | --- |
| `results/b003192.txt` | A003192 | `b003192.txt` | the b-file, now n = 1..14 (replaces n = 1..9) |
| `results/a003192_paths.txt` | A003192 | `a003192_paths.txt` | an optimal path for each n = 3..14: the lower bounds, checkable by anyone |
| `verify_path.py` | A003192 | `a003192_check.py.txt` | checks the paths and tours files with exact integer arithmetic (knight moves, no square twice, no crossing, the move count) |
| `results/computation_notes.txt` | A003192 | `a003192_notes.txt` | how the terms of both sequences were computed and checked: relaxed bounds, the questions answered no, layer sizes and checksums, the runs without pruning, the second computation, the runs without symmetry, and what the checks do not cover |
| `uk.cpp` | A003192 | `a003192.cpp.txt` | the program, which begins with a full description of the method; put your name in its author line first |
| `results/path_14x14_open_135.svg` | A003192 | `a003192_14x14.svg` | picture of a 135-move path (optional) |
| `results/b157416.txt` | A157416 | `b157416.txt` | the b-file, now n = 1..14 (replaces n = 1..10) |
| `results/a157416_paths.txt` | A157416 | `a157416_tours.txt` | an optimal closed tour for each n = 4..14 |
| `results/path_14x14_closed_126.svg` | A157416 | `a157416_14x14.svg` | picture of a 126-move tour (optional) |

The notes, the program and the checker serve both sequences.  They are
uploaded once, to A003192, and A157416 links to them there.

Before uploading, `python3 verify_path.py results/a003192_paths.txt
results/a157416_paths.txt` should print 23 lines starting with `ok` (12 paths,
11 tours) and nothing else.

Not for upload: the run logs in `logs/` (1.6 MB, full of local file names).
The notes file sums them up; keep the logs in case an editor asks for details.

---------------------------------------------------------------------------

## A003192 — Length of uncrossed knight's path on an n X n board

**DATA** (five new terms)

```
0, 0, 2, 5, 10, 17, 24, 35, 47, 61, 76, 94, 113, 135
```

**COMMENTS** (add)

```
a(10)-a(14) were computed by a row-by-row transfer ("profile") dynamic program. Each two-row knight move is cut at its midpoint, so that all pieces of the path between two consecutive row lines are segments whose left-to-right order must be preserved (an idea of Derek Kisman); a state records which edges cross a row line and the non-crossing matching that connects them above it. States are pruned with an admissible bound obtained from a relaxed problem that ignores connectivity. The program reproduces every previously known value for m X n boards (Knuth's values in the Example section; Kisman's values for boards with a side <= 9, see the Khovanova link) and outputs optimal paths, which were verified independently. The upper bounds were checked further: a(10) and a(11) were also obtained without any pruning (up to 7699637248 states); a(10)-a(14) were confirmed with the program's use of the board's mirror symmetry switched off; and for a(11)-a(14) the tables of the relaxed problem (up to 30142643299 entries) were computed a second time with a different implementation of the row step, with identical results. The values 61, 76, 94, 113 and 135 coincide with the lengths of the longest paths found previously, which are thereby proved optimal: 61, 76, 94 and 113 by Robin Merson in 1990 and 135 by Alexander Fischer in 2006 (see the Jelliss link); Chernov's database also credits paths of all five lengths to Bernard Lemaire, 1976-1980. Details are in the notes in the Links section. - _Your Name_, Nov 25 2026
```

**LINKS** (the b-file link replaces the old one and stays first; put the others
in alphabetical order of author among the existing links)

```
_Your Name_, <a href="/A003192/b003192.txt">Table of n, a(n) for n = 1..14</a>
_Your Name_, <a href="/A003192/a003192_paths.txt">Optimal paths for n = 3..14</a>
_Your Name_, <a href="/A003192/a003192_notes.txt">How a(10)-a(14) of A003192 and a(11)-a(14) of A157416 were computed and checked</a>
_Your Name_, <a href="/A003192/a003192.cpp.txt">C++ program</a> used for a(10)-a(14)
_Your Name_, <a href="/A003192/a003192_check.py.txt">Python program</a> that checks the optimal paths and tours
_Your Name_, <a href="/A003192/a003192_14x14.svg">A longest uncrossed knight's path on the 14 X 14 board (135 moves)</a>
Tanya Khovanova, <a href="https://blog.tanyakhovanova.com/2023/07/the-power-of-a-computational-proof-uncrossed-knights-tours-continued/">The Power of a Computational Proof: Uncrossed Knight's Tours Continued</a>, 2023 (results of Derek Kisman for m X n boards with m <= 9).
```

**EXAMPLE** (replace the table by the one extended to 14 columns)

```
Lengths of longest uncrossed knight's paths on all sufficiently small rectangular boards m X n, with 3 <= m <= n <= 14:
......2...4...5...6...8...9..10..11..12..13..14..15
..........5...7...9..11..13..15..17..19..21..23..25
.............10..14..16..19..22..25..28..31..34..37
.................17..21..25..29..32..35..39..43..47
.....................24..30..35..39..44..49..54..59
.........................35..42..47..53..59..63..69
.............................47..55..61..67..74..81
.................................61..69..76..83..92
.....................................76..87..94.101
.........................................94.103.113
............................................113.125
................................................135
```

**PROG** (new: the entry has no programs yet)

```
(Python)
def a(n):  # depth-first search over all uncrossed paths
    sq = [(r, c) for r in range(n) for c in range(n)]
    mv = [(i, j) for i in range(n*n) for j in range(i)  # the knight moves
          if {abs(sq[i][0]-sq[j][0]), abs(sq[i][1]-sq[j][1])} == {1, 2}]
    def side(a, b, c):  # sign of the turn a -> b -> c
        (ar, ac), (br, bc), (cr, cc) = sq[a], sq[b], sq[c]
        return (br-ar)*(cc-ac) - (bc-ac)*(cr-ar)
    def cross(u, v):  # do the moves u and v cross?
        (a, b), (c, d) = u, v
        return (side(a, b, c)*side(a, b, d) < 0
                and side(c, d, a)*side(c, d, b) < 0)
    bad = [sum(1 << y for y, v in enumerate(mv) if cross(u, v)) for u in mv]
    nbr = [[] for _ in sq]
    for x, (i, j) in enumerate(mv):
        nbr[i].append((j, x)); nbr[j].append((i, x))
    def longest(i, seen, banned):  # seen: squares used, banned: the moves
        # that cross a move made; returns the most moves that can follow i
        return max((1 + longest(j, seen | 1 << j, banned | bad[x])
                    for j, x in nbr[i] if not (seen >> j | banned >> x) & 1),
                   default=0)
    return max((longest(i, 1 << i, 0) for i, (r, c) in enumerate(sq)
                if r <= c <= (n-1)/2), default=0)  # starts up to symmetry
# _Your Name_, Nov 25 2026
```

A plain exhaustive search, meant for the small terms: it gives a(1)-a(7) in
about 12 seconds and a(8) = 35 in about 45 minutes.  It is not the method
behind the new terms.  The same search on rectangles reproduces every value of
Knuth's table up to 7 X 7.  Local copy: `prog_a003192.py`; the test, for both
programs, is `test_prog.py`.

Why the crossing test is enough: a knight move passes through no other square
centre, and the only moves of a path that share a square are consecutive
ones, so two moves can meet only by crossing properly, which is what `cross`
tests.

**CROSSREFS**: unchanged (`Cf. A157416.`)

**KEYWORD**: unchanged (`nonn,walk,nice,more,hard`)

**EXTENSIONS** (add)

```
a(10)-a(14) (optimality of the paths found by Bernard Lemaire, Robin Merson and Alexander Fischer) from _Your Name_, Nov 25 2026
```

---------------------------------------------------------------------------

## A157416 — Length of maximal uncrossed cycle of knight moves on n X n board

The same program, run for closed tours, gives four more terms of the companion
sequence (it reproduces all ten known terms, and Kisman's values for 10 X N).

**DATA**

```
0, 0, 0, 4, 8, 12, 24, 32, 42, 54, 70, 86, 106, 126
```

**COMMENTS** (add)

```
a(11)-a(14) were computed with the same program as a(10)-a(14) of A003192 (a row-by-row transfer dynamic program over non-crossing connection states, pruned with a bound from a relaxation that ignores connectivity); it reproduces a(1)-a(10) and Kisman's values for boards with a side <= 10. Optimal tours were verified independently. The upper bounds were checked further: a(11)-a(13) were also obtained without any pruning (up to 28348721796 states); a(11)-a(14) were confirmed with the program's use of the board's mirror symmetry switched off; and for a(11)-a(14) the tables of the relaxed problem were computed a second time with a different implementation of the row step, with identical results. All four values coincide with the lengths of the longest tours found previously, which are thereby proved optimal: 70 and 86 by Robin Merson in 1991 (see the Jelliss link), 106 by Alex Chernov in 2011 and 126 by Derek Kisman in 2018 (see Chernov's link). Details are in the notes in the Links section. - _Your Name_, Nov 25 2026
```

**LINKS** (the b-file link replaces the old one and stays first; put the
others in alphabetical order of author among the existing links; the notes,
program and checker are the files uploaded to A003192)

```
_Your Name_, <a href="/A157416/b157416.txt">Table of n, a(n) for n = 1..14</a>
_Your Name_, <a href="/A157416/a157416_tours.txt">Optimal closed tours for n = 4..14</a>
_Your Name_, <a href="/A003192/a003192_notes.txt">How a(11)-a(14) were computed and checked</a> (notes shared with A003192)
_Your Name_, <a href="/A003192/a003192.cpp.txt">C++ program</a> used for a(11)-a(14)
_Your Name_, <a href="/A003192/a003192_check.py.txt">Python program</a> that checks the optimal tours
_Your Name_, <a href="/A157416/a157416_14x14.svg">A longest uncrossed knight cycle on the 14 X 14 board (126 moves)</a>
George Jelliss, <a href="http://www.mayhematics.com/t/2n.htm">Non-Intersecting Paths</a> (the same page as in A003192).
Tanya Khovanova, <a href="https://blog.tanyakhovanova.com/2023/07/the-power-of-a-computational-proof-uncrossed-knights-tours-continued/">The Power of a Computational Proof: Uncrossed Knight's Tours Continued</a>, 2023 (results of Derek Kisman).
```

(Leave out the picture line if you do not upload the picture.)

The entry's existing link to Chernov's site (`http://ukt.alex-black.ru/`) is
dead: the site stopped answering in 2022 (the last good archived copy is from
January 2022) and its name no longer resolves.  Change that link to the
archived copy A003192 already links to (identical tables):

```
Alex Chernov, <a href="https://web.archive.org/web/20210416192956/http://ukt.alex-black.ru/">Uncrossed Knight's Tours</a>.
```

**EXAMPLE** (extended table)

```
Lengths of longest uncrossed knight cycles on all sufficiently small rectangular boards m X n, with 3 <= m <= n <= 14:
......0...0...4...6...6...6...6..10..10..10..10..14
..........4...6...8..10..12..14..16..18..20..22..24
..............8..12..14..18..20..22..24..28..30..34
.................12..18..22..24..28..32..36..38..42
.....................24..26..32..36..42..44..48..54
.........................32..36..42..46..52..58..64
.............................42..50..56..60..68..74
.................................54..64..70..78..84
.....................................70..80..86..94
.........................................86..96.106
............................................106.116
................................................126
```

**PROG** (new: the entry has no programs yet)

```
(Python)
def a(n):  # depth-first search over all uncrossed knight cycles
    sq = [(r, c) for r in range(n) for c in range(n)]
    mv = [(i, j) for i in range(n*n) for j in range(i)  # the knight moves
          if {abs(sq[i][0]-sq[j][0]), abs(sq[i][1]-sq[j][1])} == {1, 2}]
    def side(a, b, c):  # sign of the turn a -> b -> c
        (ar, ac), (br, bc), (cr, cc) = sq[a], sq[b], sq[c]
        return (br-ar)*(cc-ac) - (bc-ac)*(cr-ar)
    def cross(u, v):  # do the moves u and v cross?
        (a, b), (c, d) = u, v
        return (side(a, b, c)*side(a, b, d) < 0
                and side(c, d, a)*side(c, d, b) < 0)
    bad = [sum(1 << y for y, v in enumerate(mv) if cross(u, v)) for u in mv]
    nbr, idx = [[] for _ in sq], {}
    for x, (i, j) in enumerate(mv):
        nbr[i].append((j, x)); nbr[j].append((i, x)); idx[i, j] = idx[j, i] = x
    def longest(s, i, seen, banned, k):  # longest cycle that closes the path
        # s -> ... -> i of k moves; seen: squares used, banned: the moves that
        # cross a move made
        x = idx.get((i, s))
        best = k + 1 if k > 2 and x is not None and not banned >> x & 1 else 0
        for j, y in nbr[i]:
            if not (seen >> j | banned >> y) & 1:
                best = max(best, longest(s, j, seen | 1 << j, banned | bad[y],
                                         k + 1))
        return best
    return max([0] + [longest(i, i, 1 << i, 0, 0) for i, (r, c) in
                      enumerate(sq) if r <= c <= (n-1)/2])  # up to symmetry
# _Your Name_, Nov 25 2026
```

The search of the A003192 program, closing a path into a cycle whenever its
last square is a knight's move from its first and that move crosses no other
move: a(1)-a(7) in about 10 seconds.  The same search on rectangles
reproduces every value of Knuth's table up to 7 X 7.  Local copy:
`prog_a157416.py`; the test, for both programs, is `test_prog.py`.

**CROSSREFS**: unchanged (`Cf. A003192.`)

**KEYWORD**: unchanged (`nonn,more,hard`)

**EXTENSIONS** (add)

```
a(11)-a(14) (optimality of the tours found by Robin Merson, Alex Chernov and Derek Kisman) from _Your Name_, Nov 25 2026
```

---------------------------------------------------------------------------

## Notes for the submitter

* `uk.cpp` has an author line with the placeholder `_Your Name_` (line 4).
  Put your name there before uploading it as `a003192.cpp.txt`, and add a word
  on how it was written if you like.
* The OEIS asks contributors to say how new terms were obtained and to take
  responsibility for them; the comments above do the former.  If you want to
  mention that the program was written with the help of an AI assistant, the
  usual place is the comment or the pink-box discussion with the editors.
* `uk.cpp` is too long for the PROG section, which is why it goes in as a file
  linked from LINKS.
* Keyword `more` stays for both sequences: a(15) is open, and out of reach for
  this program as it stands (see "Limits" in `README.md`).
* The dates in the signatures above are placeholders for the day you submit.
* The OEIS rules for file names and formats quoted above are from
  https://oeis.org/SubmitB.html ("Uploading other files associated with a
  sequence").
