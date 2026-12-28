# Independent review of bit allocation

**Verdict.** The [allocation note](../../shared/theory/bit-allocation.md) supports its two theorems and sharp cap constant under the stated finite-source decoder. The [original replay](../../shared/theory/check_bit_allocation.py) matched its [transcript](../../shared/theory/check_bit_allocation.txt) byte for byte. The [independent check](check.py) also passed. I found no material defect.

I checked the revision in [inputs.sha256](inputs.sha256) against the [GF criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) at project base `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. These results address one finite vector quantization model with reuse. The broader criterion remains open. I used Python 3.11.15 and the standard library for the replays. No timing or hardware claim is involved.

## Joint encoder

With $k\ge n_1+n_2$, the coordinate selectors and one shared index can realize every list of $2^b$ pairs. Conversely each message triple returns a single pair. Fitting conditional means places all centers in compact hulls and preserves feasibility. With centers fixed, a face of dimension at least two has a nonzero direction preserving the second cost. A constrained extreme point thus has at most one atom with two positive choices. Refitting again preserves optimality. On each such edge the two receiving centers contribute terms of the form $ps\|x-c\|^2/(p+s)$ when their base mass $p$ is positive. An empty base contributes zero. Clearing the positive interior denominators gives degree at most two. Concavity puts the minimum on each feasible interval at its ends. This covers empty centers and an identically tight edge.

In the three-atom example the eight deterministic assignments give minimum $1/6$ at $B=1/9$. The saved script samples edge fractions. The independent check certifies the continuum using binary within-center variance. For each of the twelve edges, on each half, one loss is at least $1/9$ at both ends and strictly larger at one. Concavity makes it strictly larger throughout the open half. The only surviving midpoints split $(0,1)$ equally with the other two atoms assigned apart. The two labelings both give $(1/9,1/9)$. At least one of the deterministic pairs $(0,1/6)$ and $(1/6,0)$ beats this point under any nonzero nonnegative linear price on the unconstrained loss set.

## Separate encoders and packed words

I read $b$ as an integer, positivity as entrywise positivity of the source matrices on the listed draws, and independence as linear independence of each pair of target columns. The allocation and real books are fixed across draws. Input-independent shared coins allow mixtures of whole local tables. Along an approaching sequence, a subsequence fixes the allocation and the mixture weights converge. Every rule with positive limiting mass has vanishing first error and bounded predictions on the finite support. After taking limits, at least one such rule has second error at most $B$ by nonnegativity. This step also handles rules whose probabilities vanish while their costs grow.

Write $p=2^{b-2}$. The repeated $f_1$ forces $r\ge p$, and the high pair forces $h\ge2$. If $q\ge2$, packing forces $(p,2,2)$. The repeated $f_2$ then forces $J$ onto the row of $L$. Under exact first output the high words form a basis and the common low matrix sends both onto the line of $g$. The squared distance from $2z$ to this line is 2. The low mass $1/2$ forces $D_2\ge1$. The construction reaches equality, while $D_2=0$ and $D_1=25\epsilon^2/2$ are feasible for every $\epsilon>0$.

For $q=1$, taking the two common high words as a basis is valid eventually because the high limiting first matrix has determinant $3\det[g_i,z]>0$. Its inverse bounds the single word's coordinates $(x,y)$. With the note's $t,s$, the high mean residual bound gives $|t|<\sqrt{10}$ and $|t+2s|<\sqrt{2}$. Hence $y>25$ and $x<-46$. The low matrices each have bounded outputs on a pair of directions independent in the limit, so they have finite subsequential limits. Two singular limits already cost at least 1.

At three bits $p=2$ and separate low rows leave room for at most two first words. At four bits $(5,3,1)$ fits the packed bound, so the third word needs checking. In general $r>p$ implies $h\le3$. An invertible $L$ forces the third word to tend to $2e_1$, and an invertible $J$ forces $e_2/2$. These requirements cannot hold together. Solving for the other row gives coefficients $t$, $t/2+y$ or $t+2y$ along $g$. The latter two exceed 23. In the first case the singular row and highs alone cost at least
$$
 \frac{2(t-3)^2+2}{4}+\frac{t^2}{10}
 =\frac54+\frac35(t-5/2)^2 .
$$
The probe enumerates first maps after fixing the forced row and column labels for $3\le b\le7$. It solves the two scalar row equations for each candidate invertible low row. The general exclusion follows from the argument above.

The [singleton argument](../../shared/theory/positive-vectors.md#where-closure-returns) applies at $b\le2$. With one matrix, use the identity and the limiting outputs. With one private word, shared slots give convergent invertible row transitions from the independent paired columns. Each connected component can normalize the singleton to the same coordinate vector since other slots are disjoint across components. This proves sharpness for simultaneous zero only. On the given law $2p$ distinct output pairs require and suffice for $b-1$ joint bits. The extra-bit local construction uses $(p+1,4,1)$ and fits even separately rounded field lengths.

## Entry cap

For fixed $b$ and $0\le B<1$, separation fixes the eventual split. Each of $2p$ distinct first targets must occupy a distinct nearby cell. There are exactly $2p$ cells. Each draw uses its designated cell with probability tending to one, so by a finite union bound some local table realizes the whole layout. The low columns each have mass tending to $1/4$. Projecting their errors onto $(-1,1)$ gives $D_1\ge(1-o(1))\|y\|^2/8$. Projecting $v$ away from $u$ gives limiting squared length $6^2/5$, since their limiting determinant is 6. For the nearest low second word, $Uw$ stays bounded by the budget and the low mass. Cancellation of the first book is valid since $u,v$ span the plane. The cap gives $|e_2^\top H w|\le2A^2$, forcing $\liminf A^2|\beta|\ge1-\sqrt B$. This yields the coefficient $36/(5\cdot8)=9/10$.

Expanding the [change of coordinates](../../shared/theory/positive-uniform.md#filling-both-capped-entries-of-the-high-product) gives low second word $(A-9/(10A), A-69/(10A))$ and high second word $(90/A,90/A)$. Both fit for $A\ge10$. The upper construction has $\beta=(1-\sqrt B)/(A^2-18)$ and $D_1=9\beta^2/10$. The independent probe checks 27 rational combinations. The limit is pointwise in the budget and rate. Precision and book storage are separate from the message bound.

## Reproduction

Run from the project root and compare the [independent transcript](check.txt). Both diffs should be empty.

```sh
set -o pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
r=artifacts/tc-overnight/reviews/allocation
t=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$t/check_bit_allocation.py" | diff -u "$t/check_bit_allocation.txt" -
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
```
