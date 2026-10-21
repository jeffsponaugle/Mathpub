# Space groups: A004029 and its relatives

How many crystallographic space groups are there in n dimensions? This
project recounts them in dimensions 1–6 with two independent C/C++
implementations, and uses the same machinery for three things beyond that:

- **three new OEIS terms in dimension 6**, all now published;
- **rigorous lower bounds in dimension 7**, where every term is unknown;
- **a bug in CARAT**, the package behind the published 5- and 6-dimensional counts.

| Result | Value | Status |
|---|---|---|
| [A395859](https://oeis.org/A395859)(6), enantiomorphic pairs of 6-dim space groups | **7052** (was "7045 ≤ a(6) ≤ 7052") | in OEIS since Oct 6 2026 |
| [A006227](https://oeis.org/A006227)(6), 6-dim space groups counting enantiomorphs | **28,934,967** | in OEIS since Oct 6 2026 |
| [A307288](https://oeis.org/A307288)(6), 6-dim arithmetic classes counting enantiomorphs | **85,338** | in OEIS since Oct 10 2026 |
| [A004029](https://oeis.org/A004029)(7), 7-dim space groups | **≥ 12,540,299,110** (probably ≈ 1.27×10¹⁰) | not yet submitted |
| A004029(n) in general | **≥ A000273(n)** (digraphs), so a(7) ≥ 882,033,440 | not yet submitted |
| [A006227](https://oeis.org/A006227)(7) / [A395859](https://oeis.org/A395859)(7) | ≥ 12,540,769,790 / ≥ 470,680 | not yet submitted |
| [A004027](https://oeis.org/A004027)(7) / [A004028](https://oeis.org/A004028)(7), arithmetic / geometric classes | ≥ 1,431,317 / ≥ 38,074 | not yet submitted |

All previously known terms of A004029, A004027, A006227, A395859 and A307288
(n ≤ 6) are reproduced exactly. Submission texts and the OEIS history are in
[submissions.md](submissions.md).

---

## 1. The problem

### What is counted

A **space group** (crystallographic group) is a discrete group of isometries
of ℝⁿ with a compact fundamental domain: the symmetry group of an
n-dimensional crystal pattern. Two space groups are of the same **type** if
they are conjugate by an affine map; by Bieberbach's second theorem this is
the same as being isomorphic as abstract groups.

[A004029](https://oeis.org/A004029)(n) is the number of types:
1, 2, 17, 219, 4783, 222018, 28927915 for n = 0…6.

- **n = 1:** 2 types (translations only, or translations plus reflections).
- **n = 2:** the 17 wallpaper groups.
- **n = 3:** 219. Crystallographers list 230, because they count the 11
  mirror-image (enantiomorphic) pairs such as P4₁/P4₃ twice.
- **n = 4:** 4783 (Brown, Bülow, Neubüser, Wondratschek & Zassenhaus 1978,
  corrected in 2002).
- **n = 5, 6:** 222,018 and 28,927,915 (Plesken & Schulz 2000, with the C
  package CARAT; a(6) was corrected in 2009).

### Related counts

| Sequence | Counts | Relation |
|---|---|---|
| [A006227](https://oeis.org/A006227) | space groups up to *orientation-preserving* affine maps (mirror pairs count twice) | A004029 + A395859 |
| [A395859](https://oeis.org/A395859) | enantiomorphic pairs | A006227 − A004029 |
| [A004028](https://oeis.org/A004028) | geometric crystal classes (point groups up to GL_n(ℚ)) | |
| [A004027](https://oeis.org/A004027) | arithmetic crystal classes (point groups up to GL_n(ℤ)) | |
| [A307288](https://oeis.org/A307288) | arithmetic classes counting enantiomorphs | A004027 + chiral classes |
| [A000273](https://oeis.org/A000273) | unlabeled digraphs | lower bound for A004029 (§3.5) |

The two formulas follow from an index-2 argument. Orientation-preserving
maps form a subgroup of index 2 in all affine maps. So each class under the
larger group splits into at most two classes under the smaller one, and into
exactly two when no orientation-reversing map sends the object to itself.

### Why the next term is hard

Every term needs the **complete list of finite subgroups of GL_n(ℤ) up to
conjugacy**. That classification exists only up to n = 6 (CARAT's tables:
7103 geometric and 85308 arithmetic classes), so even A004028(7) and
A004027(7) are unknown. Counting space groups for a known list is the easy
part; the list itself is the research problem.

---

## 2. The structure that makes counting possible

**Bieberbach.** The translations of a space group R form a lattice L ≅ ℤⁿ,
and the **point group** G = R/L is a finite group acting on L, i.e. a finite
subgroup of GL_n(ℤ). The classification has three layers:

1. **Geometric classes (Q-classes):** G up to conjugacy in GL_n(ℚ).
2. **Arithmetic classes (Z-classes):** G up to conjugacy in GL_n(ℤ).
3. **Space-group types:** within one arithmetic class, the space groups
   correspond to elements of the finite abelian group
   H = H¹(G, ℚⁿ/ℤⁿ). Two are of the same type exactly when the normalizer
   N = N_GL_n(ℤ)(G) maps one to the other (Zassenhaus). So

   **a(n) = Σ over arithmetic classes of #(N-orbits on H).**

**Mirror images.** Orientation-preserving types are orbits of
N⁺ = N ∩ SL_n(ℤ). Both counts come from one computation: let N act on
H × {+1, −1} by n·(x, s) = (n·x, det(n)·s). Then

- affine types = #orbits on H,
- orientation-preserving types = #orbits on H × {±1},
- enantiomorphic pairs = the difference.

An orbit on H that splits into two orbits on H × {±1} is exactly a mirror
pair.

**Chiral arithmetic classes.** The whole arithmetic class splits into two
classes under SL_n(ℤ) iff N ≤ SL_n(ℤ), i.e. no integral matrix of
determinant −1 maps G to itself. Equivalently, its split extension (which N
always fixes) splits, i.e. proper = 2 × affine. In odd dimensions this never
happens, because −I is always in N and has determinant −1.

---

## 3. The technique

### 3.1 Dimensions 1–6: recount everything

1. **Input:** CARAT's catalog of all Q-classes (7103 in dimension 6).
2. **Q → Z:** CARAT's `q2z` splits each Q-class into its arithmetic classes
   and returns generators of each normalizer. [src/enantio.c](src/enantio.c)
   drives this and writes every arithmetic class to a file (`enantio -k`).
3. **Counting:** [src/zverify.cpp](src/zverify.cpp), which shares no code
   with CARAT, handles each arithmetic class:
   - **G:** enumerate the whole group.
   - **H¹ from the full Cayley graph, with no presentation.** The cocycle
     values on the generators t ∈ ℚ^(nk) determine t(g) = T_g·t along a
     spanning tree; each remaining edge g → g·gᵢ requires
     (T_g + g·Eᵢ − T_{g gᵢ})·t ∈ ℤⁿ. Then
     H = {t : Ct integral} / (ker C + ℤ^(nk)), read off a Smith normal form.
   - **The normalizer's action on H:** x acts by (x·t)(gᵢ) = x·t(x⁻¹gᵢx),
     computed exactly with GMP.
   - **Orbits on H and on H × {±1}:** by breadth-first search when
     |H| ≤ 2¹⁶ (81,691 of the 85,308 classes in dimension 6). Otherwise by
     **Burnside's lemma**, averaging the number of fixed points over the
     finite image of N (140 classes, |H| up to 2³⁰).
   - **Self-checks:** every normalizer generator must map G to itself and
     act by an automorphism of H; G must act trivially; Burnside sums must
     be divisible.
4. **Cross-checks:**
   - [src/enantio.c](src/enantio.c) counts again using CARAT's own
     cohomology code.
   - [scripts/verify_zclass.py](scripts/verify_zclass.py) is a third, pure-Python
     implementation used to settle disagreements.
   - [scripts/renorm.sh](scripts/renorm.sh) recomputes normalizers with
     CARAT's standalone `Normalizer`.

### 3.2 Dimension 7: build what the catalog doesn't have

Almost all space groups come from point groups whose rational
representation has a **one-dimensional constituent**: 84% of a(3) and a(4),
98.3% of a(5), 98.5% of a(6). Such a 7-dimensional point group is a
6-dimensional one plus a 7th coordinate, on which it acts in one of three
ways:

- **trivially:** G₆ ⊕ 1;
- **by an extra −1:** G₆ × C₂;
- **through a sign character χ of G₆:** gᵢ ⊕ χ(gᵢ).

Every such geometric class arises this way from some G₆ in the complete 6D
catalog ([src/extend1.cpp](src/extend1.cpp)). The pipeline
([scripts/run_dim7.sh](scripts/run_dim7.sh)):

1. **Construct:** 67,706 groups, kept one per **fingerprint**
   ([scripts/dedup_q7.py](scripts/dedup_q7.py)). The fingerprint consists of
   per-conjugacy-class sizes, orders and traces of powers, the power maps,
   and the multiplicity and kernel of every sign character. Equal geometric
   classes always share a fingerprint, so nothing is counted twice:
   **38,074 distinct geometric classes**.
2. **Split and count:** CARAT's `q2z` runs fine in dimension 7, and `zverify`
   counts ([scripts/run7.py](scripts/run7.py); restartable, parallel, time
   limits).
3. **Certify distinctness** ([scripts/zdedup7.py](scripts/zdedup7.py)).
   - A **Z-fingerprint** adds GL₇(ℤ)-conjugacy invariants: elementary
     divisors of g − 1, g + 1 and of the norm of ⟨g⟩, and the coinvariants
     of the lattice and its dual. Classes with different Z-fingerprints are
     certainly different.
   - The **580,256 look-alike pairs** that remain went to CARAT's `Z_equiv`.
     None was conjugate. Two pairs where `Z_equiv` errored are dropped,
     which keeps the count conservative.
4. **Normalizer check** ([scripts/renorm7.py](scripts/renorm7.py)). A missing
   normalizer element would make a class *over*-count. For the 40,000
   largest contributors (94.9% of the total), normalizers were recomputed
   with CARAT's `Normalizer`, and counting with the union of both generating
   sets changed nothing.
5. **Final numbers:** [scripts/finalize7.py](scripts/finalize7.py).

**Validation.** Run one dimension lower (5 → 6), the same construction
produces exactly the 3,620 six-dimensional geometric classes that have a 1D
constituent: none missing, none spurious. Splitting and counting these
constructed groups reproduces the catalog's arithmetic-class and
space-group numbers for every one of them. The fingerprint also separates
all 955 five-dimensional and all 7103 six-dimensional catalog classes.

### 3.3 Why the dimension-7 numbers are lower bounds

- **Q-class distinctness** depends only on this project's code.
- **Arithmetic classes** are certified pairwise non-conjugate, by
  fingerprints plus `Z_equiv`.
- **Excluded classes** (7 of 38,074) can only lower the totals:
  - three extensions of `6-2'/group.7619`, which crash CARAT's `q2z`;
  - four tiny groups such as ⟨−I₆⊕1⟩, stopped after 15–27 minutes because
    their huge spaces of invariant forms stall CARAT's normalizer step.
- **Remaining trust point:** completeness of CARAT's normalizers, the same
  algorithm the published 6-dimensional values rely on, cross-checked on 95%
  of the total.

### 3.4 An estimate

If, as in dimensions 5 and 6, about 98.5% of all space groups have a point
group with a 1D constituent, then **a(7) ≈ 12.54×10⁹ / 0.985 ≈ 1.27×10¹⁰**.
This is a heuristic, not a bound.

### 3.5 A proof-only bound: digraphs

Take the point group of all diagonal ±1 matrices acting on ℤⁿ, the
n-dimensional analogue of Pmmm. Then H¹ ≅ (ℤ/2)^(n(n−1)): a cocycle is a
0/1 matrix with zero diagonal, whose entry (i, j) is the half-translation in
coordinate i attached to the reflection in coordinate j. The normalizer is
the signed permutation group; its sign part acts trivially and S_n permutes
rows and columns simultaneously.

So the types in this single arithmetic class are exactly the **unlabeled
digraphs on n nodes** ([A000273](https://oeis.org/A000273)): 1, 3, 16 (Pmmm …
Pnma), 218, 9608, 1540944, 882033440, … Hence **a(n) ≥ A000273(n)**, and
a(7) ≥ 882,033,440 needs no computer trust at all. `zverify` confirms these
values for n = 3…7.

---

## 4. Solutions found

### 4.1 Dimensions 0–6

`scripts/run_all.sh` recomputes everything in 2–3 minutes on a 14-core M4
Max and compares with the OEIS:

```
 n      Q       Z  chiralZ  Z+chiral      affine      proper  pairs  largest single Z-class
 0      1       1        0         1           1           1      0  1 groups (H^1 = 1)
 1      2       2        0         2           2           2      0  1 groups (H^1 = 1)
 2     10      13        0        13          17          17      0  3 groups (H^1 = 2x2)
 3     32      73        0        73         219         230     11  16 groups (H^1 = 2x2x2x2x2x2)
 4    227     710       70       780        4783        4894    111  272 groups (H^1 = 2^9)
 5    955    6079        0      6079      222018      222097     79  11456 groups (H^1 = 2^16)
 6   7103   85308       30     85338    28927915    28934967   7052  1540944 groups (H^1 = 2^30)

A004027 (Z-classes)                    ok, ok, ok, ok, ok, ok, ok
A307288 (Z-classes incl. enant.)       ok, ok, ok, ok, ok, ok, ok
A004029 (space groups)                 ok, ok, ok, ok, ok, ok, ok
A006227 (space groups incl. enant.)    ok, ok, ok, ok, ok, ok, ok
A395859 (enantiomorphic pairs)         ok, ok, ok, ok, ok, ok, ok
```

Here "affine" is A004029, "proper" A006227, "pairs" A395859 and "Z+chiral"
A307288.

**The three new 6D terms:**

- **A395859(6) = 7052 enantiomorphic pairs.**
  - The OEIS had the range 7045 ≤ a(6) ≤ 7052. Souvignier (2003) found 7052,
    but on the 2003 tables, which the 2009 correction later reduced by 7
    affine classes, and nobody had checked whether those 7 were chiral.
  - Diffing CARAT 2.0 (2003) against today's tables shows that the only
    removed geometric class is a duplicate of the hyperoctahedral group
    W(B₆) (order 46,080). It contains reflections, so its 7 types are
    achiral and 7052 stands. The direct recount gives 7052 as well.
  - The pairs come from 969 arithmetic classes in 197 geometric classes, and
    all of them from exhaustively enumerated or trivial cohomology groups.
- **A006227(6) = 28,934,967**, counted directly over all 85,308 arithmetic
  classes. It equals 28,927,915 + 7,052. Souvignier's 2003 total of
  28,934,974 double-counted the same 7 achiral types.
- **A307288(6) = 85,338 = 85,308 + 30 chiral arithmetic classes.**
  - Souvignier's Table 2 lists 85311 (+30) on the old tables; the 3 extra
    classes belong to the achiral W(B₆) duplicate.
  - His remark that exactly three geometric classes have only chiral
    arithmetic classes (C₂×S₅, PSL(2,7), C₂×PSL(2,7)) matches our classes of
    order 240, 168 and 336, with 3/3, 2/2 and 2/2 chiral.

### 4.2 Dimension 7

```
7-dim Q-classes with a 1-dim rational constituent (distinct fingerprints): 38074
  split into Z-classes:        38067   (7 excluded, see 3.3)
Z-classes counted:             1431317 (2 dropped: Z_equiv error)
space-group types (affine):    12540299110
incl. enantiomorphs (proper):  12540769790
enantiomorphic pairs:          470680
normalizer cross-check: 40000 Z-classes recomputed, 0 differences, 94.94% of the total
```

The run took about 20 minutes of wall-clock time on an M4 Max (14 cores)
plus an M5 Pro (18 cores): 4.6 CPU-hours to split and 2.2 to count. Within
it, the diagonal geometric class alone has 80 arithmetic classes and
1,846,316,952 space groups. The largest single arithmetic class is the
digraph class (882,033,440).

What would still be needed for the exact a(7) is the remaining ~1.5%: point
groups whose rational representation has no 1D constituent (constituent
dimensions 7, 5+2, 4+3, 3+2+2). Enumerating those requires subgroup lattices
of W(E₇), C₂×S₈ and C₂≀S₇ and their subdirect products, i.e. a
group-theory system such as GAP or Magma.

### 4.3 Bugs found in CARAT

- **Wrong H¹ for 10 of the 85,308 six-dimensional arithmetic classes.** When
  CARAT computes the point-group presentation on the fly (`pres()`, used by
  `Extensions` without a presentation file), the result is sometimes too
  large and sometimes too small. One example is `group.5428`, class 3: CARAT
  gives C₂×C₆ instead of C₂×C₂, and an induced map `[1 0; 0 3]` that is not
  an automorphism.
  - With the stored presentations CARAT gets all 10 right, so its published
    counts are unaffected.
  - The full list is in [submissions.md](submissions.md) §6.
- **Other failures:**
  - `q2z` segfaults on 1×1 groups;
  - in dimension 7, `q2z` fails on `6-2'/group.7619 ⊕ 1`;
  - `Z_equiv` errors on two pairs (`group.2704`/`2705` with a sign
    character).

---

## 5. Verification summary

- **Known terms:** every published term for n ≤ 6 of the five sequences is
  reproduced, including all 7103 per-class counts in dimension 6.
- **Independent implementations agree:** `zverify` (no CARAT code) agrees
  with `enantio` (CARAT's cohomology) on every arithmetic class except the
  10 CARAT-bug cases. In those, the pure-Python implementation sides with
  `zverify`.
- **Normalizers recomputed:** for all 969 pair-producing 6D classes, and for
  the 40,000 largest 7D contributors, counts are unchanged with
  independently recomputed normalizers.
- **Literature:** Souvignier (2003) Table 1 (4D: 710 (+70)) and Table 2 (6D:
  85311 (+30), 28927922 (+7052)) agree after the W(B₆) correction.
- **Deterministic:** reruns, including split runs on two machines, give
  identical results.
- **Documentation pass changed no counting code:** comments were added after
  the runs. The C/C++ sources still compile to identical assembly, and the
  Python syntax trees are identical apart from docstrings. The only
  functional edits in that pass:
  - `summarize.py` now lists the newly published a(6) terms;
  - the Makefile gained `make static`, and `make carat` generates CARAT's
    Makefile when it is missing;
  - `make clean` now removes all three tools.

  The full 1–6 regression and a 7D smoke test were rerun afterwards, with
  identical results.

---

## 6. Reproducing

```bash
git clone https://github.com/lbfm-rwth/carat.git carat    # tables at commit 65619d6
make carat          # writes carat/Makefile.local (no autotools needed) and builds CARAT
make                # enantio, zverify, extend1
scripts/run_all.sh  # dimensions 1-6, 2-3 minutes on 14 cores
scripts/run_dim7.sh # dimension 7, about 7 CPU-hours (NREPS=60 for a quick test)
```

Requirements: clang/clang++, GMP (Homebrew), python3. For other machines,
`make static` builds GMP-static copies of the tools and of CARAT's
`Normalizer` and `Z_equiv` in `dist/static/`. To spread the 7D run, split
`results/dim7/ext7_reps.tsv` and run `scripts/run7.py` on each part;
`finalize7.py` combines result directories.

## 7. Files

| Path | Role |
|---|---|
| [src/zverify.cpp](src/zverify.cpp) | Independent counter: H¹ from the Cayley graph, normalizer action, orbits on H and H × {±1}. Every reported number comes from it. |
| [src/enantio.c](src/enantio.c) | CARAT-based counter, and the driver of CARAT's Q→Z splitting (`-k` writes the arithmetic classes). |
| [src/extend1.cpp](src/extend1.cpp) | 7D constructions (`-o`), geometric-class fingerprints (`-f`) and arithmetic-class fingerprints (`-z`). |
| [src/carat_io.hpp](src/carat_io.hpp) | CARAT file reader and exact small-matrix arithmetic, shared by the C++ tools. |
| [scripts/verify_zclass.py](scripts/verify_zclass.py) | Pure-Python reference implementation for single arithmetic classes. |
| [scripts/run_all.sh](scripts/run_all.sh), [summarize.py](scripts/summarize.py) | Dimensions 1–6 end to end, with the OEIS comparison. |
| [scripts/renorm.sh](scripts/renorm.sh) | 6D normalizer cross-check. |
| [scripts/run_dim7.sh](scripts/run_dim7.sh) and its steps [dedup_q7.py](scripts/dedup_q7.py), [run7.py](scripts/run7.py), [zdedup7.py](scripts/zdedup7.py), [renorm7.py](scripts/renorm7.py), [finalize7.py](scripts/finalize7.py); [analyze7.py](scripts/analyze7.py) for progress | Dimension 7. |
| [scripts/make_carat_makefile.py](scripts/make_carat_makefile.py) | Generates CARAT's plain Makefile from its Makefile.am. |
| `results/` | Per-class result tables; `dim7_bound.txt`; the 7D runs in `run7/` and `run7_m5/`. |
| `work/` | Arithmetic-class files and case studies (several GB; regenerated by the scripts). |
| `carat/` | CARAT clone (GPL), built with `Makefile.local`. |

Every source file starts with a header describing purpose, method, usage,
output and failure modes. Every function documents its inputs, outputs and
failure modes.

## 8. References

- W. Plesken, T. Schulz, *Counting crystallographic groups in low dimensions*, Experimental Math. 9 (2000) 407–411.
- B. Souvignier, *Enantiomorphism of crystallographic groups in higher dimensions with results in dimensions up to 6*, Acta Cryst. A59 (2003) 210–220. [doi:10.1107/S0108767303004161](https://doi.org/10.1107/S0108767303004161)
- H. Brown, R. Bülow, J. Neubüser, H. Wondratschek, H. Zassenhaus, *Crystallographic Groups of Four-Dimensional Space*, Wiley 1978; corrections in Acta Cryst. A58 (2002) 301.
- J. Opgenorth, W. Plesken, T. Schulz, *Crystallographic algorithms and tables*, Acta Cryst. A54 (1998) 517–531.
- CARAT: <https://github.com/lbfm-rwth/carat> (version 2.0 tables at git `fb4b267302`).
- A. Hoshi, M. Kang, A. Yamasaki, *Multiplicative invariant fields of dimension ≤ 6*, Memoirs AMS (2023), which notes the 7104 → 7103 correction.
