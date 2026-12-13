# A088202 — what could be submitted to OEIS (status 2026-11-09)

Live entry checked 2026-11-09: 26 terms, revision #72 (2026-01-25), comment
"a(27) is the first open case", keywords `nonn,more,hard`.

## ⚪ Data — nothing to submit

a(27) is still open (27 or 28), and OEIS data must be consecutive, so no term
can be added. If a(27) is ever settled, **a(27)…a(32) can go in together**:

| n | a(n) | source |
|---|------|--------|
| 28 | 28 | Vasquez, J. Heuristics 10 (2004); C. R. Acad. Sci. Paris 342 (2006) |
| 29 | 29 | n coprime to 6 |
| 30 | 30 | Vasquez & Vimont, IWOCA 2017 (LNCS 10765) |
| 31 | 31 | n coprime to 6 |
| 32 | 32 | Vasquez 2004/2006 |

The next blockers after that are a(33) and a(34) (both open).

## 🟡 Optional comment / links (editorial, no new terms)

The entry does not mention what is known beyond n = 26 and does not cite the
two papers that established it. A possible %C addition:

> a(27) is 27 or 28. Beyond that, a(28) = 28 and a(32) = 32 (Vasquez),
> a(30) = 30 (Vasquez and Vimont, 2017), and a(n) = n for n coprime to 6,
> so a(28)..a(32) = 28..32.

Possible %H / %D additions:

* M. Vasquez, Coloration des graphes de reines, C. R. Acad. Sci. Paris,
  Ser. I 342 (2006), 157-160.
  <https://www.numdam.org/item/10.1016/j.crma.2005.11.022.pdf> (open access)
* M. Vasquez and Y. Vimont, On solving the queen graph coloring problem,
  IWOCA 2017, LNCS 10765 (2018), 244-251. doi:10.1007/978-3-319-78825-8_20

## 🟡 New values found here (comment-worthy, not data)

n-colourings of the n × n queen graph for **n = 36, 40, 44, 48**, each
symmetric under both axial reflections, found with `qklein` and checked with
`verify.py` (`results/queen36.txt` … `queen48.txt`). None of these sizes is
covered by the product construction (it needs a factor coprime to 6 times a
size already known to work). A literature search in Nov 2026 (OEIS, arXiv,
the Vasquez / Vasquez–Vimont papers and what cites them) found no n-colouring
claimed for any n > 32 apart from n coprime to 6 and products such as 60; the
search looked explicitly for 33–40, so treat 44 and 48 as "new as far as I
can tell" and re-check before submitting.

Possible %C wording:

> a(n) = n also for n = 36, 40, 44 and 48 (colourings symmetric under both
> axial reflections, found by computer search). - _Jeff Sponaugle_, Nov 2026

**Before submitting**: decide whether to attach the four colourings as an
a-file (they are small text grids), and re-run `make verify`.

## 🔵 Future (needs compute or ideas)

* a(27): see README, "Why 27 is hard". Not a matter of more CPU with the
  present method.
* a(34), a(38), a(42): `./qklein -n 34` (Klein orbits + three mirror pairs).
  n = 26 took 4–8 CPU-minutes on the lucky seeds (2 of 8); n = 30 and 34
  were not found in about 3 CPU-hours each; probably days on 12 cores.
* a(52), a(56), a(64): `./qklein -n 52` etc.; n = 44 took 4 min, n = 48
  4–8 min on 2 of 4 seeds, n = 52 was not found in 20 CPU-minutes.
* a(33), a(45): only 90° rotation orbits available (`./qclass -n 33` would
  need the wide masks ported); n = 25 already fails in 10 CPU-minutes.
