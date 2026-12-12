# A402657 — submission notes (draft of Dec 2-4 2026; a(12)-a(18) are in OEIS since Dec 3 2026; a(19) is not; a(20) was computed on Dec 10 2026 and is not checked yet)

**Status, checked Dec 9 2026:** the entry now has DATA up to a(18), the line "a(12)-a(18) from
_Jeff Sponaugle_, Dec 03 2026" and the Python program (rev #13, Dec 3 2026): that is version 1 of
the edit below. Not in the entry: a(19) and the optional COMMENTS and LINKS. What is left to
submit is therefore a(19) at most (section 3, "To add a(19) to the entry as it is now").

**a(20) = 95972202116304183867434** was computed on Dec 9-10 2026 (section 3a). It is one run of the main
program and nothing has confirmed it yet; its checks were started on Dec 10 and take two to three days.
It should not be submitted before they are in.

Text meant for OEIS is in code blocks so it can be
pasted as is (field contents for the edit form, no `%S A402657` prefixes).

## 1. The live entry

[A402657](https://oeis.org/A402657), "Number of ways to tile an n X n square with
rectangles of integer side lengths so that both the widths and the heights weakly
decrease from left to right along every row and from bottom to top along every column."
Offset 1; keywords nonn, more; author Seiichi Manyama, Nov 22 2026.

Live entry (rev #13, Dec 3 2026; checked Dec 9 2026):

```
1, 6, 30, 294, 2263, 31579, 333719, 5560499, 79559303, 1481486670, 25328894911, 556185539633, 10917425194188, 260523318894904, 5976336218659988, 155834482337099433, 3934455775269810194, 112611826378097335196
```

It has an EXAMPLE (the 6 tilings for n = 2), the Python program of section 3, CROSSREFS
(A182275, A401435, A402607) and the EXTENSIONS line "a(12)-a(18) from _Jeff Sponaugle_,
Dec 03 2026"; no comments and no links. Before this edit (rev #9, Nov 22 2026) it had the
11 terms up to 25328894911.

## 2. What to change

| field | action | status |
|---|---|---|
| DATA | add a(12)..a(18); a(19) as well if it should go in while four of its 190 classes are unchecked | a(12)..a(18) in OEIS since Dec 3 2026; a(19) is your decision (section 3) |
| EXTENSIONS | credit line | in OEIS for a(12)-a(18); a second line if a(19) is added |
| PROG | short Python program (brute force from the definition) | in OEIS since Dec 3 2026 |
| COMMENTS | the two-neighbour form of the condition; the bottom-left rectangle and the mirror symmetry | optional; not in the entry |
| LINKS | the C program | optional; not in the entry; needs this directory pushed to GitHub first |
| DATA, later | a(20) | computed Dec 10 2026, checks running (section 3a); not to be submitted yet |
| KEYWORD | leave `more` | a(21) would be about seven times the work of a(20), which took 19 hours on the two machines used here (README.md) |

## 3. Proposed edit (paste-ready)

a(19) = 3118460345914669720220 was computed on Dec 3 2026 in the same way as a(17) and a(18). It is checked
nearly, but not quite, to the same standard (README.md, "How the new terms were checked"). Of its 190 class
values T(19,w,h) with w >= h:

- 146, which make up 78.9% of a(19), are confirmed by the second program;
- 40 (17.0%) are confirmed by the main program counting their mirror images T(19,h,w);
- 4 (4.1%: the classes 7 x 7, 8 x 8, 9 x 9 and 10 x 10) rest on one run of the main program each. The second
  program would need a machine with about a terabyte of memory for them.

Two versions of the edit were drafted. Version 1 stops at a(18), where the second program confirms every term
in full; it is the one that went into the entry on Dec 3 2026. Version 2 includes a(19) and says in its
discussion note what was and was not checked. It was suggested to wait with a(19) until those four classes have
been run a second time (by the second program on a large machine, or at least by the main program again on the
other machine with different batches). The texts of both versions are kept below as they were drafted.

**To add a(19) to the entry as it is now**, three things are needed: the DATA line of version 2, a second
EXTENSIONS line under the existing one, and a discussion note.

EXTENSIONS (second line, to add under "a(12)-a(18) from ..."; the date is the day of the edit)

```
a(19) from _Jeff Sponaugle_, Dec 09 2026
```

Discussion note for an edit that adds only a(19)

```
a(19) was computed like a(16)-a(18): by the row-by-row transfer matrix program, as Sum_{k} T(19,k,k) + 2*Sum_{h<w} T(19,w,h), where T(n,w,h) = T(n,h,w) is the number of tilings whose bottom left rectangle is w X h; only the 190 classes with w >= h were counted, each in a run of its own. It is a little less thoroughly checked than the earlier terms. The second, independently written program gives the same T(19,w,h) for 146 of the 190 pairs w >= h, which make up 78.9% of a(19) (T(19,6,6) as the sum of 36 parts, one for each size of the second rectangle of the bottom row). For 40 more pairs (17.0%) the first program also counted T(19,h,w), which equals T(19,w,h). The four values T(19,k,k) with k = 7..10 (4.1% of a(19)) were counted by the first program only; it counted them twice, the second time with a seventh of the memory, so that the layers of states were built in 16 to 236 batches where 1 to 14 had been enough, and gave the same four values.
```

## 3a. a(20) (computed Dec 10 2026; checks running, nothing to submit yet)

a(20) = 95972202116304183867434 comes from the 210 classes T(20,w,h) with w >= h in the same way as a(17) to
a(19): 19 hours 28 minutes on the two machines, 7.67e12 rows of the transfer matrix. So far it rests on that
one run (all 210 class values were read from the logs a second time and added up again). The checks started on
Dec 10 2026 at 19:22 UTC and are planned as follows (README.md, "a(20)"):

- second program: 132 classes, 52.5% of a(20) (every class up to 5 rows tall, 15 x 6 to 20 x 6, and those
  13 or more rows tall; 8 x 5, 7 x 5, 6 x 5 and 5 x 5 as sums of parts);
- mirror images T(20,h,w) by the main program: 71 classes, 41.0%;
- nothing: the seven classes k x k with k = 6..12, 6.5% of a(20).

The EXTENSIONS line and the discussion note for a(20) will be written when the checks are in, with what was
actually confirmed. The DATA line would then be (it needs a(19) in the entry first, or in the same edit):

```
1, 6, 30, 294, 2263, 31579, 333719, 5560499, 79559303, 1481486670, 25328894911, 556185539633, 10917425194188, 260523318894904, 5976336218659988, 155834482337099433, 3934455775269810194, 112611826378097335196, 3118460345914669720220, 95972202116304183867434
```

(256 characters, just inside the usual limit of about 260.)

## 3b. Earlier drafts of the texts (versions 1 and 2)

DATA (version 1: a(12)..a(18), all fully checked; in OEIS)

```
1, 6, 30, 294, 2263, 31579, 333719, 5560499, 79559303, 1481486670, 25328894911, 556185539633, 10917425194188, 260523318894904, 5976336218659988, 155834482337099433, 3934455775269810194, 112611826378097335196
```

(207 characters.)

DATA (version 2: with a(19))

```
1, 6, 30, 294, 2263, 31579, 333719, 5560499, 79559303, 1481486670, 25328894911, 556185539633, 10917425194188, 260523318894904, 5976336218659988, 155834482337099433, 3934455775269810194, 112611826378097335196, 3118460345914669720220
```

(231 characters.)

EXTENSIONS (version 1; in OEIS with the date Dec 03 2026)

```
a(12)-a(18) from _Jeff Sponaugle_, Dec 02 2026
```

EXTENSIONS (version 2, as drafted before version 1 went in; superseded by the second line given above)

```
a(12)-a(19) from _Jeff Sponaugle_, Dec 02 2026
```

PROG (in OEIS since Dec 3 2026)

```
(Python)
# brute force from the definition; a(8) takes a few minutes
def A402657(n):
    W = [[0]*n for _ in range(n)]  # W[y][x], H[y][x]: width and height of the rectangle covering cell (x, y), 0 if not yet covered; y = 0 is the bottom row
    H = [[0]*n for _ in range(n)]
    def fits(x, y, w, h):
        for j in range(y, y+h):
            if x and W[j][x-1] and (W[j][x-1] < w or H[j][x-1] < h): return False
            if x+w < n and (W[j][x+w] > w or H[j][x+w] > h): return False
        return y == 0 or all(W[y-1][i] >= w and H[y-1][i] >= h for i in range(x, x+w))
    def count(x, y):  # (x, y): lowest, then leftmost, cell that may still be uncovered
        while y < n and W[y][x]:
            x += 1
            if x == n: x, y = 0, y+1
        if y == n: return 1
        c, w = 0, 1
        while x+w <= n and not W[y][x+w-1]:
            for h in range(1, n-y+1):
                if fits(x, y, w, h):
                    for j in range(y, y+h):
                        for i in range(x, x+w): W[j][i], H[j][i] = w, h
                    c += count(x, y)
                    for j in range(y, y+h):
                        for i in range(x, x+w): W[j][i] = H[j][i] = 0
            w += 1
        return c
    return count(0, 0)
print([A402657(n) for n in range(1, 8)]) # _Jeff Sponaugle_, Dec 02 2026
```

COMMENTS (optional)

```
Equivalently: for every rectangle B of the tiling, the rectangle covering the cell to the left of B's top left cell and the rectangle covering the cell below B's bottom right cell (where these cells exist) are both at least as wide and at least as tall as B. The other neighbors on the left and below then satisfy the condition as well, by induction down B's left side and leftward along its bottom side. - _Jeff Sponaugle_, Dec 02 2026
```

COMMENTS (optional, second comment: the basis of the computation from a(16) on)

```
The rectangle in the bottom left corner is at least as wide and at least as tall as every other rectangle of the tiling. Let T(n,w,h) be the number of tilings counted by a(n) in which it is w X h. Reflection in the diagonal through that corner gives T(n,w,h) = T(n,h,w), so a(n) = Sum_{k=1..n} T(n,k,k) + 2*Sum_{1<=h<w<=n} T(n,w,h). - _Jeff Sponaugle_, Dec 02 2026
```

LINKS (optional; only after `A402657/` is pushed)

```
Jeff Sponaugle, <a href="https://github.com/jeffsponaugle/Mathpub/tree/main/A402657">C program for A402657</a> (row-by-row transfer matrix).
```

Discussion note for the edit (version 1)

```
a(12)-a(18) were computed with a row-by-row transfer matrix (multithreaded C program; the state is the list of blocks of the current row, with the heights of unfinished rectangles kept as ranges). a(16)-a(18) use the symmetry T(n,w,h) = T(n,h,w) of the number of tilings whose bottom left rectangle is w X h: only the classes with w >= h were counted, each in a run of its own. Checks: the program reproduces a(1)-a(11); for n <= 14 two differently organized ways of summing the matrix agree, brute force from the definition agrees for n <= 10 and, with the bottom row prescribed, for 24 random bottom rows at n = 12..14, and the full matrix T(n,w,h) is symmetric and adds up to a(n); a(15) and a(16) were also obtained by one count of everything, without the symmetry. A second program, written independently from the definition with a different state (heights fixed when a rectangle starts, one entry per column), gives the same a(12)-a(15) and the same T(n,w,h) for every w >= h at n = 16, 17 and 18. For n = 16 and n = 17 all classes with w < h (120 and 136) were counted as well, and each equals its mirror image.
```

Discussion note for the edit (version 2)

```
a(12)-a(19) were computed with a row-by-row transfer matrix (multithreaded C program; the state is the list of blocks of the current row, with the heights of unfinished rectangles kept as ranges). a(16)-a(19) use the symmetry T(n,w,h) = T(n,h,w) of the number of tilings whose bottom left rectangle is w X h: only the classes with w >= h were counted, each in a run of its own. Checks: the program reproduces a(1)-a(11); for n <= 14 two differently organized ways of summing the matrix agree, brute force from the definition agrees for n <= 10 and, with the bottom row prescribed, for 24 random bottom rows at n = 12..14, and the full matrix T(n,w,h) is symmetric and adds up to a(n); a(15) and a(16) were also obtained by one count of everything, without the symmetry. A second program, written independently from the definition with a different state (heights fixed when a rectangle starts, one entry per column), gives the same a(12)-a(15) and the same T(n,w,h) for every w >= h at n = 16, 17 and 18. For n = 16 and n = 17 all classes with w < h (120 and 136) were counted as well, and each equals its mirror image. a(19) is a little less thoroughly checked than the other terms. The second program gives the same T(19,w,h) for 146 of the 190 pairs w >= h, which make up 78.9% of a(19) (T(19,6,6) as the sum of 36 parts, one for each size of the second rectangle of the bottom row). For 40 more pairs (17.0%) the first program also counted T(19,h,w), which equals T(19,w,h). The four values T(19,k,k) with k = 7..10 (4.1% of a(19)) were counted by the first program only; it counted them twice, the second time with a seventh of the memory, so that the layers of states were built in 16 to 236 batches where 1 to 14 had been enough, and gave the same four values.
```

## 4. Why the comment is true

Necessity is clear: the two cells named are neighbours of cells of B. Sufficiency: let
A_1, ..., A_k be the rectangles along B's left side from bottom to top, so A_k covers the
cell left of B's top left cell. The cell below A_k's bottom right cell is in the same
column and, if it is still next to B, belongs to A_(k-1); so the condition for A_k gives
A_(k-1) >= A_k >= B in both dimensions, and so on down. The rectangles along B's bottom
side are handled the same way from right to left, with "left of the top left cell" in
place of "below the bottom right cell". Every horizontally or vertically adjacent pair of
cells in different rectangles is covered by one of these two cases.

## 5. Before submitting

- Re-check the live entry for edits by others (rev #13 of Dec 3 2026 when checked on Dec 9).
- If the LINKS line is wanted: commit and push `A402657/` first.
- The signature dates in the optional COMMENTS say Dec 02 2026; change them to the day of the edit.
- For a(19): the DATA line of version 2, the second EXTENSIONS line and the a(19)-only discussion note
  (section 3). Versions 1 and 2 of EXTENSIONS and of the discussion note describe the edit as a whole and are
  no longer the ones to paste.

## 6. Related entries with few terms

[A401435](https://oeis.org/A401435) (same author, same day: widths only have to decrease
along rows, heights only along columns) had 7 terms; it has its own program and notes in
`../A401435/`. [A402607](https://oeis.org/A402607) (squares instead of rectangles) already
has a b-file to n = 35.
