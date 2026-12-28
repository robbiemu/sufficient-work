# Independent review of the matrix capacity thresholds

**Supports the simultaneous-zero claims.** I found no counterexample or missing hypothesis in the threshold proof of [matrix-threshold.md](../../shared/theory/matrix-threshold.md) at SHA256 `9b07e5f51ab2bae1ebc9f307b69c9b9aa622e98db410b5874be3655669941d80`. [Inputs](inputs.sha256) also identify the [vector premise](../../shared/theory/shape-rate.md) used for the integer-rate lift. This is an AI proof audit and exact replay by OpenAI Codex. The separate formulas for the full budget range of the one-first-word examples lie outside this audit.

For a finite source and a joint sender, allow finite real books with no magnitude bound. Optimize their sizes $(a,h,q)$ with Cartesian charge $ahq$. Let $u=[m=k]$, $v=[n=k]$ and $P=(2+u)(2+v)$. The second output has rank $k$ on every draw. If the first output has rank $k$ too, approaching simultaneous zero implies exact attainment. For fixed lower rank $r$ and precisely the prescribed first row spaces $A,B$, I obtain the following least rates for a failure of attainment.

| $d=\dim(A+B)$ | Capacity | Integer bits |
|---|---:|---:|
| $r<d\le k$ | $P$ | $2+u+v$ |
| $d=r$ or $d>k$ | $2P$ | $3+u+v$ |

These are existential minima over laws. At larger integer rates the construction may change the law. The bit results hold with separate field rounding as well.

## What the limiting argument proves

Small mean loss on finite support gives small conditional loss at each positive-mass atom. Choose one triple achieving at most its conditional combined loss, then fix the split and assignment on a subsequence. All used products converge. A rank-$k$ limiting edge has a fixed nonsingular $k$-minor eventually. Normalize the corresponding shared rows to the identity. This recovers the neighboring private word by restriction. Inversion on a fixed nonsingular minor of a recovered neighbor gives the next factor. The full rank of every traversed product keeps this induction valid. When both outputs have rank $k$, the edges of both kinds cover every used word, and the limits solve all equations. For lower first rank the second edges suffice for local normalization. Left inversion then determines all local first words, including repeated occurrences.

After consistency checks within each component, the local concatenated row spaces $X_i$ are intrinsic. A global book supplies $k$ rows in $L=\bigcap_i\pi_i^{-1}(X_i)$. Each image must be all of $X_i$. Conversely, under these surjections a list of $k$ rows can generate each individual image. One nonzero minor polynomial per image and their product give a single list working for every image over the reals. Row reduction supplies the invertible component changes, including for deficient rank.

For a common block and otherwise private labels, the normalized common words are left multiples of one matrix. Their stack retains rank at most $k$ in the limit. Conversely any such stack factors through $k$ rows, and independently perturbing the left factors to invertibles preserves the second outputs by inverse changes. Private words absorb those same inverses. Equality of common row spaces permits exact invertible changes. For partial overlaps the exact linear test still applies. For example, three components imposing successive scalar ratios $2,3$ and a direct ratio $5$ conflict although every individual label spans the same line. Changing $5$ to $6$ works. The common-block approximation criterion has the stated restriction on overlaps.

## Lower bounds and matching examples

Failure needs at least two components. When $m=k$ and $a=2$, each component has one shared word, hence at most $ah$ first targets and $q$ second targets overall. A joint sender can use the shared identity and private lists. When $n=k$ and $q=2$, absorb each component's sole invertible second word into its shared words and duplicate the adjusted first list per component. Neither operation increases capacity or total rounded lengths. Thus $a\ge2+u$ and $q\ge2+v$. With $h=1$, injective local shared words identify the local first row spaces with those of the first targets. A common space gives exactness, and a sum exceeding $k$ precludes approximation. This explains the extra factor two. Taking ceilings gives the stated bit minima, and the integer witnesses use powers of two in each field.

For $r<d\le k$ the two row spaces fit in one $k$-row book word. The added $s=d-r$ directions complete each local first matrix to that common row space since $k-s\ge r$. Scaling the corresponding shared columns by $\epsilon$ and the second rows by $1/\epsilon$ keeps every second product exact. At exact simultaneous zero every used shared word must be injective, so the two first row spaces force $h\ge2$.

I checked the split exclusion for the packed and binary examples directly. There are $p$ distinct first outputs and $N=1+l(p-1)$ distinct second outputs. Their separation persists for small positive $\delta$. For $n>k$, the second row spaces differ, forcing $q=2$ by $ah\ge p$ and capacity $2p$. Then all highs share one second word, so $a\ge p-1$. This contradicts $h\ge2$ if $p>2$. At $p=2$ the unequal second column spaces force $a\ge2$. For $n=k,p\ge3$, $2N>p(l+1)$ suffices. For $n=k,p=2$, $h=2$ is the only possibility with $h\ge2$. The highs all use the same first word. Sharing a second word would make two shared matrices proportional with unequal multiplier, incompatible with their common nonzero first product. Thus $q\ge l$ and $aq\ge2l>l+1$. The required space differences hold for the packed Vandermonde extensions. In the binary examples, either the dominant spaces already span more than $k$, or they span exactly $k$ and a prescribed tail leaves that span. In either case a common full space is impossible.

For the larger threshold, choose $z$ outside the union of the two annihilators. Multiplication by $z$ recovers the vector instance from every candidate code without changing the second output or increasing any field size. A joint encoder can transfer its choices atom by atom. In the other direction, the added $r-1$ coordinates fit because $r+1\le k$. They stay fixed by the vector code's approach and upgrade. The extra target columns are independent of the original column in the factor coordinates, so the lift has rank $r$. The low and high upgraded copies of label one still agree. The vector zero-first feasibility cutoff therefore transfers at its specified small parameter. A strictly positive vector in each space permits a positive anchor normalized on coordinate one. Sufficiently small independent variations preserve strict positivity after the source change of coordinates on the finite family. Necessity follows from positivity of the first products.

## The packed corner

For the projected vector problem the first, second and private pair counts are $ah\ge2p$, $aq\ge1+l(p-1)$ and $hq\ge2(l+1)$. Distinct private types cannot share a pair by the stacked rank tests. For $n>k$ the low and high second row spaces force exactly two second words. Each group occupies two first cells together on one row, ruling out three groups in two rows of length three. For $m>k,n=k$ the two groups require distinct shared words. In split $(2,3,2)$ the two high modes force distinct second entries, and each takes two private pairs. The lows need two slots at one such entry.

At $m=n=k$, $p=3,l=2$, only three splits survive the counts under $M=18$.

* In $(2,3,3)$ first-cell saturation keeps each high first target together across modes. Different groups need four second cells on a shared row, so each row carries one high group and one low. The high pairs of proportional second words intersect. If they used the same two indices, both lows would use the third and fix identical shared matrices, contradicting saturation. Otherwise all three second words are proportional, contradicting independence of the low and high products for small $\delta$.
* In $(3,3,2)$ each private type uses a unique pair. Splitting the two first labels of one mode across second indices duplicates a second cell for each of the two groups, requiring seven cells. The modes therefore separate by second index and take one low each. The relations for the two triples of coefficients are $(6\alpha,-\alpha,-25)$ and $(18\beta,-3\beta,-25)$ with $\{\alpha,\beta\}=\{1,2\}$. A permutation and scalar preserving these signs must match the positive coefficients. The unordered negative-to-positive magnitude ratios each contain $1/6$. Equality of the remaining ratios would force $\alpha=3\beta$.
* The split $(3,2,3)$ is the square instance of the remaining case $(p,2,l+1)$ common to all four shapes. Saturation fixes each high label's first word across modes and its private pairs across groups. For $l=2$ four high types cannot fit at one first word with three second indices. Thus each first word uses two high second indices, and any two such sets meet. For $l=1$ both high types use the unique high second index with different first words. Thus a mixed row would let its low first and high second predictions stack with a high at the same private pair, contradicting [vector rank test 3](../../shared/theory/shape-rate.md#fixing-the-size-before-optimization). The lows occupy one row. Each high row carries a single group's independent first pair. The injective low shared matrix cannot map the same two first words to dependent nonzero columns.

## Independent search and replay

[check.py](check.py) uses a second exact feasibility test. In these fixtures the leading $k$-square minor $J$ of $S$ is invertible on each draw. Write $F_0,S_0$ for the first $k$ rows and $S_c$ for the first $k$ columns of $S$. The indices $U,V,W$ respectively determine $S_c J^{-1}$, $\operatorname{row}F$ and $J^{-1}S_0$. Their pairs $(U,V),(U,W),(V,W)$ determine $F,S,J^{-1}F_0$. The search prunes violations of these identities and uses the converse equality only for saturated counts. It enumerates positive splits up to capacity, allowing unused words and removing independent index renamings by first occurrence.

For a remaining assignment let $G_u$ invert the top $k$ rows of the shared word at index $u$. Repeated private labels impose equality of $G_u F_0$ or $G_u S_0$. For one row of all $G_u$ these give a homogeneous system. Every block of $k$ unknowns must project freely from its kernel, equivalent to unchanged rank on deleting the block of columns. This also suffices by the simultaneous nonzero-minor argument. The checked shared index invariant restores any extra rows by $U_u=S_c J^{-1}G_u^{-1}$. This tests arbitrary real entries.

The [output](check.txt) shows the $k=2$ square vector fixture at $M=18$ admitted 8, 10 and 8 assignments to the final test in lexicographic split order. All failed. I also checked the lifted square instances directly at $k=3,r=2$ with equal and disjoint planes. The disjoint case uses $z=(1,0,1,0)^\top$ because no coordinate alone works. Larger codes passed the same test. The alternative two-line fixtures check simultaneous zero only. The replay value $\delta=1/4096$ serves these exact checks. The universal conclusions use the proofs and their small-parameter choices.

From the project root run the following with Python 3.11. The independent check used Python 3.11.15. The [supplied checker](../../shared/theory/check_matrix_threshold.py) also matched its [transcript](../../shared/theory/check_matrix_threshold.txt) byte for byte.

```sh
set -o pipefail
d=artifacts/tc-overnight/reviews/mat-count
t=artifacts/tc-overnight/shared/theory
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
shasum -a 256 -c "$d/inputs.sha256"
python3.11 -B "$t/check_matrix_threshold.py" | diff -u "$t/check_matrix_threshold.txt" -
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
(cd "$d" && shasum -a 256 -c SHA256SUMS)
```

This supports the factor reuse and finite vector book part of [GF](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) for simultaneous zero in the stated model. General positive distortion and the broader regimes of GF remain open. [C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) still needs a charged calibration sketch comparison. A natural follow-up is to characterize approximation under partial label overlaps for three prescribed first spaces.
