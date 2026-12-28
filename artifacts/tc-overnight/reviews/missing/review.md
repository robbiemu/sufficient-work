# Independent review of prescribed missing budgets

**Verdict — supports the fixed-routing theorem and both entry-cap bounds.** On one finite source the assignments select exactly the stated subsets of unattained infima. I found no outstanding proof gap in [the revised argument](../../shared/theory/missing-budgets.md). This Codex model review used base `40977a9` and draft SHA-256 `cab341e4df2fd04d2501a718cc64d86d0cbceee9e24f03cd7fb4f290224ba7bd`. The [input hashes](inputs.sha256) include the associated program and transcript.

## What stays fixed

Number the atoms consecutively in list order, followed by the small rows. For atom $\gamma$, the three squared input lengths are $2\gamma^2,\gamma^{-2},\gamma^{-2}$. Each separate encoder can recover the atom and apply its map. Multiplication cancels the scaling. Only the first private map changes. Permuting equally probable main positions preserves every triple of transmitted labels and its probability. Each pair of a shared label and its task's private label determines one unit target, so both residual variances vanish. The uncompressed law stays fixed. The joint law of the inputs **with** the labels changes.

The three fields cost $\lceil\log_2(2t+1)\rceil+\lceil\log_2 N\rceil+1$ bits per use. The $t$ choices specify a public assignment once, given the numbered source. The books contain $6(2t+1)+2N+4$ real entries of unrestricted precision. One large neighborhood sees all first slots and $b$. Each small row intersects it in one slot and also sees the isolated $z$. This passes the [forest graph and frequency checks](../../shared/theory/forest.md#precheck) and [spare-slot count](../../shared/theory/routing-count.md#model-and-precheck). Strict positivity fails and the generic attainment result allows exceptional mean tables.

Let $M$ list the main first targets in slot order and let $V$ contain their private vectors. Each orthonormal triple contributes $I$ to $MM^\top$, giving $\operatorname{diag}(2t+2,2t,2t+1)$ after adding the three final columns. Thus the two weighted output matrices and all small energies are unchanged. The inner product of a designated shared column with a final $e_0$ switches between zero and one. This explains which information the output spectra omit. The example strengthens the [single missing point](../../shared/theory/signed-forest.md#a-single-missing-optimum-in-the-interior) and [equal-Gram comparisons](../signed-face/review.md#independent-stress-tests) by fixing the source and all individual conditional lengths.

## A direct loss identity

For $B\ge0$, put $b'=\min(B,1/2)$ and let $P$ project onto any plane containing the main shared range. Set $q=\|Pe_1\|^2$, $a=\|(I-P)e_0\|^2$ and let $R$ be the sum of the small first errors squared with their masses. The main first projection residual is $(2t+q+a)/(2N)$ by the diagonal matrix above. Subtracting the claimed value gives the exact decomposition
$$
\epsilon=D_1-\frac{2t+1-2b'}{2N}
=\frac{a+\|U_S V-PM\|_F^2}{2N}+R+\frac{b'-(1-q)/2}{N}.
$$
The last term is nonnegative since $(1-q)/2\le D_2\le B$ and $q\ge0$. On $[0,1/2]$ its numerator includes both second-budget slack and the loss above projection. This recovers the price $1/N$ and the tail floor $t/N$.

Attaining the first value at $0<B<1/2$ forces $D_2=B$ and exact small predictions on both tasks. The projected main first predictions span the entire plane since $M$ has rank three. Thus $U_S$ is injective. The plane contains $e_0$ and a unit direction $(0,x,y)$ with $x^2=1-2B$ and $y^2=2B$. One signed coefficient $c_i x+\sigma s_i y$ vanishes precisely at $B=h_i$. Changing the sign of $y$ exchanges the blocked slots. When enabled, either plane therefore forces a zero private vector whose small image must equal $e_0$. When disabled, that zero can occur at an unshared slot. Other unshared zeros are harmless, including coincidences at complementary budgets.

In the proposed books each nonzero shared vector is a multiple of one private axis and is independent of $z=u+v$. This permits exact two-column interpolation. Replacing a blocked coefficient by $\delta$ costs exactly $\delta^2/(2N)$ and preserves the second loss. At zero and throughout the tail all enabled coefficients are nonzero since $c_i,s_i>0$. These witnesses establish sharpness and the full attainment classification. Negative budgets are infeasible.

## Entry cap

Rescaling the shared words down by $A$ and private words up by $A$ leaves products unchanged. After moving each enabled coefficient to magnitude at least $A^{-2}$, the reciprocal entries have magnitude at most $A$ and every other entry also fits. For $x,y\ge0$ the smaller absolute coefficient times $c_i x+s_i y$ equals $2|h_i-b'|$. The multiplier is at most one. Only $2t$ corrections can contribute, each with mass $1/(2N)$, giving (2). This construction proves feasibility even at $A=1$. Compactness then gives a minimum.

For (3) assume $B\le1/2$ and $\epsilon<1/(32N)$. Write $r=\sqrt{2N\epsilon}<1/4$. For every unit $u$ in the plane,
$$
 \|V^\top U_S^\top u\|\ge \|M^\top u\|-r\ge\sqrt{2t}-r>1.
$$
Since $\|V\|_F\le\sqrt{2N}A$, $U_S$ has rank two and least singular value at least $1/(\sqrt{2N}A)$. Each small first image has length at least $1-\sqrt{4t\epsilon}>1/2$. Since $\|U_T\|_F\le\sqrt6 A$, every shared first vector has length at least $1/(2\sqrt6 A)$ and its main image has length at least $C A^{-2}$ with $C=1/(2\sqrt{12N})$.

Use the orthonormal basis $p=Pe_0/\|Pe_0\|$ and $(0,x,y)$. Then $q=p_1^2+x^2$ and $p_1^2+p_2^2=a\le r^2$. The difference
$$
 y^2/2-B=p_1^2/2-\bigl(B-(1-q)/2\bigr)
$$
has magnitude at most $N\epsilon$ because both subtracted quantities lie in $[0,N\epsilon]$. For the signed coordinate of smaller magnitude the denominator $c_i|x|+s_i|y|$ is at least $\eta$. Its projected length is therefore at most $r+(2|B-h_i|+2N\epsilon)/\eta$. Adding the prediction deviation $r$ and using $\epsilon\le\sqrt\epsilon$ gives exactly the claimed $L$. The other case already costs at least $1/(32N)$. This proves (3). For a fixed list and large $A$, the guaranteed positive radius is $C\eta/(2A^2)$ at each enabled point and the outer radius is $1/(2A^2)$. The center gap has order $A^{-4}$.

## Two boundaries

* With $t=1$, $c=3/5$, $s=4/5$, the seven-bit, forty-entry example has $h=9/50$ and $F(h)=11/75$. At $A=2$ the proposed repair gives excess $1/288$. Keeping every other entry fixed, shrink just the repaired private vector by $72/73$. The small first prediction becomes $(72/73)e_0$ and the second loss stays at $h$. The new excess is $(72/73)^2/288+(1/73)^2/4=1/292$. The displayed upper witness can be improved. The exact capped minimum remains undetermined.
* If the label law may change, the same field capacities suffice for zero losses at cap one. Select $[e_0,e_1]$ whenever the first target is $e_0$, and $[e_2,e_1]$ otherwise. Use first coordinates $(1,0)$ in the former case and $(f_2,f_1)$ in the latter. The second coordinates are always $(0,1)$. The original local inputs identify all required choices. This uses at most two shared labels, $N$ first labels and one second label.

The [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) describes the broader scope of Sao et al.'s Open Problem 4. This supports an obstruction and sharp converse for a particular vector quantizer with shared factors and fixed encoders. The broader criterion remains open. The linear scan counts real operations without a precision or timing guarantee.

## Reproduction

The [original program](../../shared/theory/check_missing_budgets.py) matched its [transcript](../../shared/theory/check_missing_budgets.txt) on 960 capped constructions over 16 masks, including 160 at missing budgets. It checks the other plane for forced zeros and evaluates the displayed feasible books. Its gap checks concern those books.

The [independent program](check.py) imports only Python's standard library. It reconstructs the factors, checks the labels and both plane orientations, and computes the small decoders by matrix inversion. The [transcript](check.txt) covers 14 masks, 236 uncapped cases including 34 blocked orientations, 708 capped cases, and 24 further cases with tilted planes, imperfect small products and slack. Half of the last group use nonorthogonal shared columns. Rational upper estimates of (3) use integer lower bounds on the square roots in the denominators. The examples check the estimates on particular feasible codes. The all-code conclusion follows from the proof.

Run from the project root with Python 3.11. Both transcripts matched on 3.11.15.

```sh
set -o pipefail
d=artifacts/tc-overnight/reviews/missing
t=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3.11 -B "$t/check_missing_budgets.py" | diff -u "$t/check_missing_budgets.txt" -
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
```
