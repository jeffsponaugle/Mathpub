# OEIS submission status — A045875 and companions

Last verified against oeis.org **2026-10-19** (A045875 rev #54, A215732
rev #46, both unchanged since 2026-09-26). Atom checkpoints re-checked the
same day: search still paused, frontiers unchanged since 2026-09-27.

Legend: ✅ published, nothing to do · 🔴 action needed · ⏸️ paused / waiting

## Status at a glance

| item | status |
|---|---|
| A045875 a(18) = 1973572199 (term + extension credit) | ✅ published |
| A045875 a(19) = 3238684956 (term + extension credit) | ✅ published |
| A215732 a(18) = 4, a(19) = 9 (run digits + credits) | ✅ published |
| **A045875 comment: `a(20) > 4033865312`** | 🔴 **not yet submitted** |
| a(20) search itself | ⏸️ paused at the bound above (resume: RESUME-A20.md) |
| A215733/34/35 (powers of 3, 5, 6) | ✅ unaffected by this work |

## 🔴 The one pending submission: a(20) lower bound

A045875 records bounds for the next unknown term as comments (existing:
`a(9) > 20000`, `a(11) > 250000`, `a(15) > 10297974`, `a(17) > 107000000`).
Draft line, OEIS format (set the date to the day you submit):

```
a(20) > 4033865312. - _Jeff Sponaugle_, Oct 19 2026
```

This bound is the proven contiguous frontier (every m below it searched or
covered by run-containment; full ledger in README.md). It is current as of
2026-10-19 — the search has been paused since 2026-09-27, so nothing newer
exists.

**If the search resumes before you submit**: the bound improves only after
the gap [4,033,865,312 – 4,046,000,000] closes (atom2's first resumed leg);
from then on the lowest active frontier is quotable. Check with:

```bash
ssh jbs@10.1.30.36 'tr "\r" "\n" < A045875/a20-*.log | grep steps/s | tail -1'
ssh jbs@10.1.30.37 'tr "\r" "\n" < A045875/a20-*.log | grep steps/s | tail -1'
```

## ✅ Already published (verified, no action)

- **A045875** DATA ends `..., 356677212, 1973572199, 3238684956`;
  extensions `a(18) from Jeff Sponaugle, Sep 24 2026` and
  `a(19) from Jeff Sponaugle, Sep 26 2026` are present.
- **A215732** DATA ends `..., 1, 4, 1, 4, 9` — run digits for n=18 ('4')
  and n=19 ('9'), extensions credited.

## ⏸️ When a(20) is eventually found (future checklist)

1. 🔲 A045875: new DATA term + `a(20) from _Jeff Sponaugle_, <date>`
2. 🔲 A215732: the run's digit + matching extension
3. 🔲 A045875: fresh `a(21) > <m>` comment (free bound if the found run is
   exactly 20; otherwise the run length tells you which terms it settles)
4. 🔲 Independent GMP verification first (`verify_a18 <m> <offset> <len> <digit>`
   on atom1), as was done for a(18) and a(19)

## Supporting details (if an OEIS editor asks)

- **a(18) = 1973572199**: 2^m has 594,104,431 digits; exactly 18
  consecutive '4's at digit offsets 394,539,910..394,539,927 from the least
  significant digit. Context: `...04265984511(4^18)35479973487...`
- **a(19) = 3238684956**: 2^m has 974,941,319 digits; exactly 19
  consecutive '9's at offsets 875,306,593..875,306,611 from the least
  significant digit. Context: `...73365556368(9^19)4732931778...`
- The exact run lengths are what justify the free bounds a(19) > a(18) and
  a(20) > a(19) at the time of each find.
- **Method**: incremental doubling of the full decimal expansion in base
  10^9 (carries are local, so the pass parallelizes), run detection via the
  aligned-repdigit-limb filter (any run of >= 17 digits contains a limb
  equal to d*111111111), on NVIDIA GB10 GPUs batching 28 doublings per
  memory pass. Every exponent below each reported value was searched in
  logged, checkpointed runs; each find was re-verified by an independent
  direct GMP computation of 2^m. Code and provenance: README.md and
  RESULTS.md in this repository.
