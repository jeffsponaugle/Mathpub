# A401638: proof of the Blue / Green / Orange rule

Wording follows Ali's message. A column's **first cell** is its smallest label (always Blue) and its **last cell** is its largest label. "The cell immediately above" a cell is the one just before it in the same column. A layer is what Ali's message calls a sheet.

**Theorem.** In every layer n, a label L ≥ 2 is Orange if and only if L − 1 is in A175021, i.e. L − 1 is not the least positive integer with its multiset of binary run lengths. Equivalently, the Blue and Green labels are exactly 1 and the numbers L with L − 1 in A175020.

The condition does not involve n. So a label's colour class (Orange, or Blue/Green) is fixed when it is born. Everything in Ali's message follows (see the corollaries).

## Setup

In layer n, label L corresponds to the n-bit word x = L − 1. Write its runs as (r₁, …, r_k), where the first run has bit b (0 or 1). The column of x is the multiset {r₁, …, r_k}. Every run sequence occurs once with b = 0 and once with b = 1, and the two words are complements. So each column, read from its first cell to its last cell, is

  s₁ < s₂ < … < s_K  (the words starting with 0), followed by ~s_K < … < ~s₁  (their complements, which start with 1).

**Lemma 1 (order).** Compare two n-bit words that start with the same bit and have run sequences r ≠ s. Let i be the first index with rᵢ ≠ sᵢ. If run i is a run of 0s, the word with the shorter run i is larger. If run i is a run of 1s, the word with the longer run i is larger. (The shorter run switches bit first.)

So the words starting with the same bit are ordered lexicographically by run sequence, where 0-run positions count "longer = smaller" and 1-run positions count "longer = larger". It follows that:

- The **least** positive integer with a given run multiset starts with 1 and is built greedily: 1-runs take the smallest remaining length and 0-runs take the largest. Equivalently, each 1-run is ≤ every later run and each 0-run is ≥ every later run. This is A175020.
- The **largest** m-bit word with a given multiset is built greedily the other way: 1-runs take the largest remaining length and 0-runs the smallest. Call such a word a *last-cell word*; Lemma 2 explains the name.
- A column's first cell is s₁ = 0^(largest part) followed by the least arrangement of the remaining parts. Its last cell is ~s₁.

**Lemma 2 (last cells; this is in Ali's notes).** The last cell of a column in layer m is ~s₁. It starts with 1, so it has bitlength m (it is born in layer m), and it is a last-cell word. Conversely, every last-cell word of bitlength m is the last cell of its column in layer m. In any later layer that word starts with 0, so it can never be a last cell again. So **before layer n**, the labels that have been the last cell of a column are exactly the seed (x = 0) and the last-cell words of bitlength less than n.

## Proof of the theorem

Fix a column in layer n, read from its first cell to its last cell as above.

**(a) The first cell, s₁,** is Blue, and s₁ = 0^(largest part) · (least arrangement), so it is 0 or in A175020. ✓

**(b) The other cells of the first half, sᵢ with 2 ≤ i ≤ K.** Write sᵢ = 0^a · v, where v is the plain binary number formed by runs 2 … k. Let y = sᵢ₋₁ be the cell immediately above. By Lemma 1, a word with a longer first run of 0s is smaller.
- If v is the least arrangement of its multiset (v ∈ A175020), every word in the column that is smaller than sᵢ has a longer first run a′ > a. The cell immediately above is the largest of them: y = 0^(a′) · w, with a′ as small as possible and w the *greatest* arrangement of the remaining parts. That makes w a last-cell word of bitlength n − a′ < n, so y has been a last cell and sᵢ is **Green**.
- If v is not least (v ∈ A175021), the column contains 0^a · v′ for some v′ < v, which is smaller than sᵢ but larger than every word with a longer first run. So the cell immediately above has the same first run: y = 0^a · w, where w has the same multiset as v and w < v. Then w is not the greatest arrangement, hence not a last-cell word, and y ≠ 0. So y has never been a last cell and sᵢ is **Orange**.

In both cases sᵢ is Orange exactly when sᵢ ∈ A175021, since sᵢ and v are the same number.

**(c) The second half, cells ~sⱼ.**
- For ~s_K, the cell immediately above is s_K, the largest start-0 word. Its first run is the smallest part, and the rest is the greatest arrangement. So s_K is 0s followed by a last-cell word of bitlength less than n (or s_K = 0, the seed). Either way it has been a last cell, so ~s_K is **Green**. ~s_K is the least start-1 word, so it is in A175020. ✓
- If j < K, the cell immediately above ~sⱼ is ~sⱼ₊₁. It has bitlength n, so it is born in this layer and has never been a last cell. So ~sⱼ is **Orange**. It is also not the least start-1 word of its multiset (that word is ~s_K), so ~sⱼ is in A175021. ✓ ∎

## Corollaries

1. **Colours are fixed at birth.** Orange stays Orange forever and never reaches the first row.
2. **Blue stays Blue.** If s₁ = 0^a · v is the first cell of its column in layer n, then in layer n + 1 the word is 0^(a+1) · v. Here a + 1 is strictly the largest part and v is still least, so it is still the first cell of its column.
3. **Green eventually becomes Blue.** A Green x = 0^(n−m) · v becomes the first cell of its column once n − m ≥ the largest run of v, and then stays Blue.
4. **Counts.** The Green cells correspond one to one with the labels that have been a last cell before layer n: the seed plus p(k) last cells born in each layer k < n. So G(n) = A000070(n−1) and O(n) = 2ⁿ − A000070(n) = A208740(n+1).
5. **The 4^a(8b+7) observation is a theorem.** Take L = 4^a(8b+7).
   - If a = 0, L − 1 ends in binary …110: a 1-run of length at least 2 followed by a final 0-run of length 1.
   - If a ≥ 1, L − 1 ends in …1 1 0 1^(2a): a 1-run of length at least 2, then a 0-run of length 1, then a final 1-run.
   - In both cases a 1-run is followed later by a shorter run (the length-1 run of 0s), so L − 1 fails the A175020 condition. So every such label is Orange.

   The sums-of-three-squares connection is incidental. Many other families of labels are Orange for the same reason (any word with a 1-run followed later by a shorter run).

## Computation

- `full_array.c` is the brute force that keeps state across layers: it records the actual last cell of every column, layer by layer. It checks the theorem cell by cell for n ≤ 30.
- `fast_array.c` uses Lemma 2 to treat each layer independently, generates each column already sorted, and runs in parallel with OpenMP. It checks every cell and that each layer has 2ⁿ cells in strictly increasing order within columns. Its per-column output is byte-identical to `full_array.c` for n ≤ 24, and it extends the check past n = 30 on mathi.
