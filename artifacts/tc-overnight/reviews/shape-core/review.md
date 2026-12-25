# Independent review of the bit threshold and budget frontier

**Verdict** I support the integer threshold and the all-budget table in [shape-rate.md](../../shared/theory/shape-rate.md) at SHA-256 `af4434e1e932bff75d6432bd95db0f6af4315f88ad23066591b4c64cc713de0d`. I found no missing shape, allocation or assignment in these arguments. This is an independent Codex model review on base `40977a9`. The [input list](inputs.sha256) identifies the revision and replay files.

The sharp statement concerns a joint sender, finite support, $k\ge2$, $m,n\ge k$, a nonzero vector target and a rank-$k$ second target on each atom. The decoder uses one fixed allocation of three finite real books and charges their full Cartesian product. The first rate where both losses can approach zero without reaching it is
$3+\mathbf1_{m=k}+\mathbf1_{n=k}$. The positive input examples can depend on the rate. They use signed decoder entries and also admit separate senders.

## Below the threshold

For a sequence with total mean error tending to zero, select a triple at most as costly as the conditional mean at each atom. Finitely many splits and assignments allow one constant subsequence. Each used prediction converges because every retained atom has fixed positive mass.

Here is the detail that secures the change of coordinates throughout a component. Choose one edge with limit $S$ and $k$ rows $I$ and columns $J$ making $S[I,J]$ invertible. Normalize its shared matrix on $I$ to the identity. Its incident word converges to $S[I,:]$. The normalized shared matrix converges to $S[:,J]S[I,J]^{-1}$. All other incident words converge by reading rows $I$, and the full rank of each limiting product forces their ranks to be $k$. Repeat by inverting fixed row or column minors along a tree. Edges outside this tree impose no extra choices since all products converge in those same coordinates. Every first word used in this component has a unique finite limit by left inversion, nonzero by hypothesis.

One connected component suffices. With a singleton first book, send each component's nonzero first vector to the same basis vector by an invertible coordinate change. A singleton shared or second book already connects all used edges. The two remaining reductions rely on joint access.

- If $r=2$ and there are two components, each second index sees one shared matrix. At $m=k$ the identity and private lists of lengths $rh,q$ suffice.
- If $q=2$ and there are two components, each shared matrix sees one second index. At $n=k$ absorb that invertible word $W$ into its shared matrices, replacing each component's first list by $W^{-1}v$. This gives sizes $r,hq,1$.

Both operations preserve Cartesian capacity. Subadditivity of the ceiling of a sum suffices for fieldwise lengths. Escaping these reductions needs capacity at least 8, 12 or 18 according to the number of shape equalities. The preceding power of two in each case is strictly smaller.

## Positive examples and perturbations

The first coordinates of the high first targets are 2 and 5. Each high target starting at 2 differs from $2g$ in coordinate two. Within either high type the varying coordinate identifies $i$. The mode and group of a high second matrix are visible in its second and first columns. The low second matrix at zero perturbation has lower rank. All stated target counts follow. The positive change of basis preserves labels because it is invertible. Each transformed shared entry is at least $1-3/11$. The only initially negative private entry, $-3\delta/5$, gains $(4+3\delta/5)/(10k)$. The four first inputs are distinct, including for the three-word upgrade.

The high right coefficients $f_j/\lambda$ are distinct. At $n=k$ their low images at zero perturbation have multipliers $7/\lambda$ or $17/\lambda$, excluding 1 and 2. At $n>k$ the vector $e_{k+1}-e_1$ changes the low output by $-3g$ while fixing the high output. This supplies exactly one extra dimension to the second stack and permits fitting the appended first column. For $m>k$ the first two projected coordinates fix the coefficients of $x_i,y$ and the third separates the planes and excludes $g$.

The new directions $c,w$ are orthogonal to the old column and row spaces. The stacked low first column is also orthogonal to the new left direction. The new singular values are therefore exactly $\sqrt2\delta$ and $2\delta$. The latter is crucial for excluding a common private pair under the strict combined sum bound. In every other stack the possible double count costs less than $2\sqrt2\delta$ in norm and one nominal low correction costs $\sqrt2\delta$. These fit strictly inside the prescribed margin. Distinct target separations also survive this slack.

## Why the assignments matter

Let $L,E'$ be sums over the equally weighted draws. Under $L+E'<4\delta^2$, the three cell counts force $r\le p$ and $h\ge2$. For $m>k$ the horizontal stacks force $r=p$ and each high row needs $d$ second words. At $d=3$ this gives $q\ge3$ and $hq=8$, hence $h=2,q=4$. For $n>k$, the second stacks reserve at least one word for the lows, so $q\ge2$. The inequality $rh\ge2p$ then forces $q=2$. At $m=k<n$, this gives $r\ge p-1$ and $h<3$.

For $m=n=k$, $h(3p-2)\le8p$. Powers of two $p\ge8$ give $h<3$. At $p=4$ the only additional candidate $h=3$ needs $rq=10$ with $r,q\ge3$, impossible. Thus in every case the sizes are $p,2,d+1$. The first cells and the private pairs are both saturated. Each first target or private type has one cell across all its occurrences.

A low and a high sharing a row force an overlap of private second indices. For $d=3$ the high uses three of four and at least two occur on highs with the low's first word. For $d=1$ both high types use the sole high second word. The mixed stack would have rank at most $k$ in prediction. In the nominal stack, a common right coefficient would force the top first column to be a multiple of a high first vector. This is incompatible with the line of $g$. The lows therefore occupy one row together. Two different high groups would need six second words for $d=3$, or two distinct high words for $d=1$. Each remaining row carries an independent pair.

**Small boundary case.** At $m=n=k=2$, $p=4$, give each $j$ its own first word and each mode its own second word, reserving one second word for the lows. Start with one row per group and the low pair together. Swap the low $j=2$ cell with the entire first high group's $j=2$ cell across its modes. No second cell now serves conflicting targets. Yet on mode 1 the two mixed rows would require the stack $[H_1,g]$ above $[H_1,H_1f_1]$ to have rank at most two. Its rank is three. The [independent enumeration](check.py) finds 2,304 assignments after saturation and relabeling shared and second indices, 28 after second-cell consistency, and 16 after the mixed stack test. All 12 rejected at the last step split the lows. The survivors satisfy necessary conditions only.

At zero first error the independent high pair forces independent first words. The low row maps them to a line, losing rank. Each low second error then costs at least $2\delta^2$. With randomization and zero first error every used triple on a positive atom predicts the first target exactly. Selecting the cheapest such second prediction on each atom suffices for the joint exclusion. The approaching code has sums $(20\epsilon^2,0)$, and the truncated code has $(0,4\delta^2)$. This proves the switch at $B_*=4\delta^2/N$, including equality and budget zero. Negative budgets are infeasible.

## Checks and limits

The [transcript](check.txt) reports all nonsingleton graphs below threshold, split tests through eight bits, and assignment counts after saturation, second-cell consistency, shape restrictions and mixed stack exclusion. The eight exact fixtures use $k=2,4$ and all four shape cases. For nominal matrices the script verifies common denominator $D=4p$ and Frobenius bound $C=100(m+n+1)$. A nonzero minor of order $j$ has magnitude at least $D^{-j}$. Hence $D^{-(k+1)}C^{-k}$ suffices for all required positive singular values and target separations. The script uses its own perturbation, integer elimination, positive input and label checks, and both endpoint and next-bit constructions. The [author's replay](../../shared/theory/check_shape_rate.py) also matched its [recorded output](../../shared/theory/check_shape_rate.txt) byte for byte. Both checks used Python 3.11.15 and the standard library. Run from the project root.

```sh
set -o pipefail
review=artifacts/tc-overnight/reviews/shape-core
theory=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
python3.11 -B "$theory/check_shape_rate.py" | diff -u "$theory/check_shape_rate.txt" -
```

The proof supplies the universal quantifiers. My verdict covers the threshold, unrestricted budget table and next-bit upgrade. Entry caps and exact minimum Cartesian capacity have separate proof obligations. The two joint reductions do not establish the corresponding sharp threshold for separate senders. Positive-valued optima and two multicolumn products remain open here. The result alone provides neither the calibration sketch cost comparison in [C](../../../../investigation/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) nor the gradient cutoff guarantee in [T](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md). A follow-up is whether the joint threshold changes when both outputs have at least two columns.
