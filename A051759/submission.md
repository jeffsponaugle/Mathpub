# OEIS A051759: edit to submit

Each box below matches one field on the A051759 **Edit** page. Paste the box contents into the matching field. In fields that already have lines (Comments, Links, Extensions), keep the existing lines and add the new ones after them.

## Status of the new terms

| n | queens | a(n) | labeled solutions | verification |
|---|---|---|---|---|
| 10 | 22 | 39302 | 314356 | full search without symmetry reduction; agrees with A051569 |
| 11 | 24 | 2652241 | 21213456 | two runs, with and without symmetry reduction |
| 12 | 28 | 59 | 324 | two runs, with and without symmetry reduction |
| 13 | 30 | 13697 | 109176 | two runs, with and without symmetry reduction |

The search uses the definition of attack in the first comment below. With that definition it reproduces every previously known term (n = 2..9). It also reproduces the known terms of the k = 2 sequences A051758 / A051568 and the k = 4 sequence A051571 (through n = 9).

---

## DATA

Replaces the existing data line.

```text
1, 2, 4, 31, 307, 2, 9, 755, 39302, 2652241, 59, 13697
```

## COMMENTS

Add these two lines after the existing comment.

```text
A queen attacks another queen if both are on the same row, column or diagonal and no other queen is between them. - _Jeff Sponaugle_, Nov 07 2026
If N queens each attack exactly 3 others, then 3*N = 8*N - 2*E, where E is the number of lines (rows, columns and diagonals in both directions, 6*n-2 in all) that contain a queen, since a line containing j queens accounts for 2*(j-1) attacks and each queen lies on 4 lines. So N = 2*E/5 <= 2*floor((6*n-2)/5), the bound in A051756, and when N attains this bound (verified for n <= 100, see A051756) exactly s = (6*n-2) mod 5 lines are empty in every solution. As n increases, s cycles through 0, 1, 2, 3, 4, which accounts for the irregular growth of this sequence. When s = 0 (n == 2 (mod 5)), every line contains a queen, including the four one-cell diagonals at the corners, and a(n) is small (a(7) = 2, a(12) = 59). - _Jeff Sponaugle_, Nov 07 2026
```

## EXAMPLE

```text
a(3) = 2: the two solutions with A051756(3) = 6 queens on a 3 X 3 board are
  Q Q Q   Q Q Q
  Q . .   . . .
  Q . Q   Q Q Q
In each, exactly (6*3-2) mod 5 = 1 of the 16 lines is empty: an antidiagonal in the first, the middle row in the second.
a(7) = 2: the two solutions with A051756(7) = 16 queens on a 7 X 7 board are
  Q Q Q . Q . Q   Q Q Q . . Q Q
  . . . . . . Q   . . . Q . . .
  . . . Q . . .   . . . . . . Q
  Q . . . . . Q   Q . . . . . Q
  . . . Q . . .   Q . . . . . .
  Q . . . . . .   . . . Q . . .
  Q . Q . Q Q Q   Q Q . . Q Q Q
Here (6*7-2) mod 5 = 0, so every row, column and diagonal contains a queen. - _Jeff Sponaugle_, Nov 07 2026
```

## PROG

Tested: it prints `[1, 2, 4, 31, 307, 2, 9]` in about 50 seconds. No line is longer than 80 characters.

```text
(Python)
def a(n):  # exhaustive search; about a minute for n = 8
    L = 6*n - 2  # rows, columns and diagonals
    N = 2*(L//5)  # A051756(n) (this bound is attained for n <= 100)
    s = L - 5*N//2  # number of empty lines: 3*N = 8*N - 2*(L - s)
    cells = [(r, c) for r in range(n) for c in range(n)]
    ln = [(r, n+c, 3*n-1+r-c, 4*n-1+r+c) for r, c in cells]
    end = {l: i for i, ls in enumerate(ln) for l in ls}  # last cell of line
    # last[l]: last queen placed on line l; deg[q]: queens q attacks so far;
    # opn[q]: lines on which q is still last and which have cells to come
    last, deg, opn, Q, sols = [-1]*L, [], [], [], set()
    sym = [lambda r, c: (r, c), lambda r, c: (c, n-1-r),
           lambda r, c: (n-1-r, n-1-c), lambda r, c: (n-1-c, r),
           lambda r, c: (r, n-1-c), lambda r, c: (n-1-r, c),
           lambda r, c: (c, r), lambda r, c: (n-1-c, n-1-r)]
    def go(i, empty):
        if i == n*n:
            if len(Q) == N:
                sols.add(min(tuple(sorted(f(*q) for q in Q)) for f in sym))
            return
        ls = ln[i]
        nb = [last[l] for l in ls if last[l] >= 0]
        if len(Q) < N and len(nb) <= 3 and all(deg[p] < 3 for p in nb):
            saved = [last[l] for l in ls]  # put a queen on cell i
            for p in nb:
                deg[p] += 1; opn[p] -= 1
            Q.append(cells[i]); deg.append(len(nb))
            opn.append(sum(end[l] > i for l in ls))
            for l in ls:
                last[l] = len(Q) - 1
            if deg[-1] + opn[-1] >= 3:
                go(i+1, empty)
            for l, v in zip(ls, saved):
                last[l] = v
            Q.pop(); deg.pop(); opn.pop()
            for p in nb:
                deg[p] -= 1; opn[p] += 1
        closing = [l for l in ls if end[l] == i]  # leave cell i empty
        e = empty + sum(last[l] < 0 for l in closing)
        ps = [last[l] for l in closing if last[l] >= 0]
        for p in ps:
            opn[p] -= 1
        if e <= s and all(deg[p] + opn[p] >= 3 for p in ps):
            go(i+1, e)
        for p in ps:
            opn[p] += 1
    go(0, 0)
    return len(sols)
print([a(n) for n in range(2, 9)])
# _Jeff Sponaugle_, Nov 07 2026
```

## LINKS (optional)

First upload `a051759.c.txt` (in this folder) using the file-upload link on the edit page. It is the C program that computed the new terms, with an explanatory header. If the OEIS gives the file a different name, change the `href` to match.

```text
Jeff Sponaugle, <a href="/A051759/a051759.c.txt">C program</a> (exhaustive search; also counts placements where each queen attacks exactly K others for other K)
```

## EXTENSIONS

Add after the existing line `a(8)-a(9) from _Sean A. Irvine_, Oct 01 2021`.

```text
a(10)-a(13) from _Jeff Sponaugle_, Nov 07 2026
```

## KEYWORDS

Suggest adding `hard` and keeping `more`. Extrapolating the run times, a(14) would need roughly 7,000-8,000 CPU-hours.

```text
nonn,nice,hard,more
```

## Note for the editors (submission comment)

```text
Extended with a(10)-a(13) by exhaustive search (C program in the new link). a(11), a(12) and a(13) were each computed twice, with and without symmetry reduction; the runs without it also give the numbers of labeled solutions, 21213456, 324 and 109176. a(10) = 39302 comes from a search without symmetry reduction (314356 labeled solutions) and agrees with A051569. The Python program reproduces a(2)-a(8). A051569 has 304 at n = 6, where exhaustive search gives 307, as in this sequence.
```

---

## Related sequences (separate edits)

### A051570: same as A051759 starting at n = 3 (offset 3)

```text
2, 4, 31, 307, 2, 9, 755, 39302, 2652241, 59, 13697
```
```text
a(11)-a(13) from _Jeff Sponaugle_, Nov 07 2026
```

### A051569: Gardner's version (has 304 for n = 6)

Leave the DATA unchanged. It records the values taken from Gardner, and copying A051759's data would make it a duplicate. Add the comment, and optionally the note to the editors. Renaming the entry or marking it `dead` is the editors' decision.

Comment:
```text
a(6) = 304 here, but an exhaustive search gives 307, as in A051759. - _Jeff Sponaugle_, Nov 07 2026
```

Note to the editors (optional):
```text
An exhaustive search (see A051759) gives 307 for n = 6, and agrees with all other terms here. Since a(6) = 304 is presumably the value printed in the Gardner references, perhaps this should become "Erroneous version of A051759" with keyword dead, as the existing editor's note already suggests. I have not added the new terms a(11)-a(13) here.
```

### A051758: k = 2, offset 2 (current data ends at n = 9)

```text
1, 4, 2, 1, 1, 5, 2, 15, 3, 37, 5, 83, 9, 177, 17, 367, 33
```
```text
a(10)-a(18) from _Jeff Sponaugle_, Nov 08 2026
```

Comment (optional): a conjecture. The two formulas fit every term from n = 5 (odd) and n = 8 (even) onward. The even formula predicted a(18) = 33 before that term was computed. They hold for A051568 too, which uses the same n.
```text
Conjecture: a(n) = 3*2^((n-3)/2) - n for odd n >= 5, and a(n) = 2^((n-8)/2) + 1 for even n >= 8. The even formula predicted a(18) = 33 before it was computed. - _Jeff Sponaugle_, Nov 08 2026
```

### A051568: k = 2, offset 3 (current data ends at n = 11)

```text
4, 2, 1, 1, 5, 2, 15, 3, 37, 5, 83, 9, 177, 17, 367, 33
```
```text
a(12)-a(18) from _Jeff Sponaugle_, Nov 08 2026
```

k = 2 verification: n = 10 and 11 agree with A051568, and n = 12, 13 and 14 were each computed twice (labeled counts 40, 664, 72). n = 15 to 18 have been computed only once so far.

### A051755: maximum number of queens for k = 2 (2n-2)

Optional. The entry's terms (to n = 1000) follow the pattern 3, then 2n-2. The proof in its comments is for the knot-theory interpretation, not for the queens problem in its name. For queens, the simple counting bound is only 2n-1, so this comment records how far 2n-2 has been confirmed. Skip it if you know of a general proof for the queens case.

Comment:
```text
Counting attacks along lines gives a(n) <= 2*n-1: a line containing j >= 1 queens accounts for 2*(j-1) attacks, and each queen lies on 4 of the 6*n-2 rows, columns and diagonals, so 2*N = 8*N - 2*E, where E <= 6*n-2 is the number of lines containing a queen. The bound is attained for n = 2. An exhaustive search shows that 2*n-1 queens are impossible for 3 <= n <= 18, so a(n) = 2*n-2 for these n (placements of 2*n-2 queens exist, see A051758). - _Jeff Sponaugle_, Nov 08 2026
```

Note to the editors (optional):
```text
The proof in the comments and the MathOverflow link concern the knot interpretation (Ohyama's bound c(K) >= 2b(K) - 2). I found no proof in the entry that the queens maximum is 2n-2 for all n, so the new comment records how far it has been checked by exhaustive search. Each case 3 <= n <= 18 was searched twice, with and without symmetry reduction. As a control, the same search finds the 3-queen solution for n = 2.
```

---

Signature dates should be the day you submit; adjust them if needed. These texts and programs were drafted with Claude (an AI assistant). Review them before submitting, and check the OEIS's current guidance on AI-assisted contributions.
