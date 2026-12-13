# Hand edits for submissions.md.  tools/submissions.py writes the generated document to
# submissions_auto.md and then merges this file into it, giving submissions.md (hand content is marked).
# A directive line starts with "@@"; the block after it (up to the next directive) is applied to the first
# line of the generated document that matches:
#   @@ replace-line <prefix>    replace the line that starts with <prefix>
#   @@ replace-re <regex>       replace the line that matches <regex> (re.search)
#   @@ insert-after <prefix>    insert the block after the line that starts with <prefix>
#   @@ insert-before <prefix>   insert the block before the line that starts with <prefix>
# A directive whose line is not found is reported and its block is kept at the end, under "Unplaced hand edits".
# Lines before the first directive (like these) are comments.
#
# Hand edits of Oct 31 2026 (updated Nov 05: A060792 published Nov 04, #135): A060792 (its length-119 terms are Richard Jones's, which our log cannot certify, so
# the generator still computes 3^117), and the World!Of Numbers comparison of the b-files (section 3).
# Nov 10 2026: the searches were closed out (status note); the (2,3) appendix row has the "Also searched" column.

@@ replace-line | A060792 | 2, 3 |
| A060792 | 2, 3 | 🟢 a(18)-a(26) in the b-file (1..26) | 🟢 a(27) > 2^200 (lengths 121, 123, 125 by dbpal, 119 by Jones) ✋ | — | — |

@@ insert-before Re-run `python3 tools/submissions.py --refresh`
**🟢 A060792** ✋ — published Nov 04 2026 (#135): the b-file for n = 1..26 and the comment
`a(27) > 2^200` (base-3 lengths 121, 123 and 125 searched by dbpal, 119 by Richard Jones; even lengths hold no
term). The older bound comments were removed in the same revision. Nothing left to do.

@@ replace-line | 2, 3 | 3^117
| 2, 3 | 3^117 (about 6.66*10^55); with Richard Jones's length 119 everything below 3^126, and by parity below 2^200 ✋ | complete: 121, 123, 125 | 352.33 |

@@ insert-after * 🟢 **Done (published):**
* ✋ **Searches:** all runs were closed out on Nov 10 2026; nothing is running. Lengths searched beyond the
  bounds, including partly searched ones that count toward no bound yet, are listed in Appendix A.

@@ insert-before Proposed `%H` lines (the 🔴 ones):
**World!Of Numbers check** ✋ (Oct 31 2026). Every b-file was compared with Patrick De Geest's lists
(nobase10.htm for base 10 and base x, nobase10pg3.htm for pairs of bases up to 9). Below each dbpal bound the lists
agree term for term. Seven b-files now continue with the terms the site has beyond our bounds; the site's
contributors (guestbook) state those lists complete to the bound given, and every added term was re-checked here
to be palindromic in both bases. A182233 stops at 6^74: the site's entries [198]-[201] are four copies of one number, so
three terms of base-6 length 75..77 are missing there. In 18 sequences our b-files go beyond the site, which stops
at 10^40 for them (table below). A249155, A249157 and A249158 are not on the site.

Terms in our b-files that World!Of Numbers does not list (all above the site's stated bound, so they extend its lists):

| Sequence | Bases | Terms not on the site | Indices | Decimal digits | Site's list complete below |
|---|---|---|---|---|---|
| A029731 | 10, 16 | 62 | 165..226 | 41..57 | 10^40 |
| A029804 | 8, 10 | 41 | 152..192 | 41..55 | 10^40 |
| A029961 | 4, 10 | 41 | 122..162 | 41..55 | 10^40 |
| A029963 | 6, 10 | 55 | 183..237 | 41..55 | 10^40 |
| A029964 | 7, 10 | 27 | 129..155 | 41..47 | 10^40 |
| A029965 | 9, 10 | 48 | 126..173 | 41..51 | 10^40 |
| A029966 | 10, 11 | 78 | 120..197 | 41..55 | 10^40 |
| A029967 | 10, 12 | 67 | 135..201 | 41..55 | 10^40 |
| A029968 | 10, 13 | 41 | 137..177 | 41..53 | 10^40 |
| A029969 | 10, 14 | 63 | 139..201 | 43..57 | 10^40 |
| A029970 | 10, 15 | 94 | 113..206 | 41..60 | 10^40 |
| A249156 | 5, 7 | 1 | 152..152 | 41..41 | 10^40 |
| A259376 | 4, 6 | 20 | 117..136 | 42..50 | 10^40 |
| A259383 | 5, 8 | 2 | 119..120 | 41..41 | 10^40 |
| A259384 | 6, 8 | 34 | 130..163 | 41..50 | 10^40 |
| A259385 | 2, 9 | 4 | 98..101 | 48..53 | (not stated) |
| A259387 | 4, 9 | 1 | 121..121 | 41..41 | 10^40 |
| A259389 | 6, 9 | 54 | 120..173 | 41..55 | 10^40 |


