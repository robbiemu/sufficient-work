# Independent review of weighted principal planes

**Verdict.** The [weighted-plane note](../../shared/theory/weighted-planes.md) supports formula (2) for every feasible deterministic budget in Cases A and B. Both cases use common reducing planes and opposite scale orderings. Case A requires equal folds and no cheaper positive remainder directions. Case B requires two strictly ordered folds, a zero remainder and the comparisons in (1). The conditional randomized frontier is the stated chain of chords. I found no failing case under the stated hypotheses. I checked the arguments directly against the [pinned inputs](inputs.sha256).

This is partial progress on the [settlement criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The result prices shared-factor reuse for two products under product-unbiased, in-range adjacent ternary rounding with unrestricted admissible couplings. The fixed scalar format charges $2k(m+n_1+n_2)$ bits, counting the shared weight once. Mixing two supplied transform sets adds one mode bit. Real transforms and their application are free. General unequal folds, biased products, overload, other codebooks and a finite total budget including those transforms remain outside the conclusion.

## Geometry and accounting

* For each integer output $Z$, $\mathbb E Z^2\ge|\mathbb E Z|$. Subtracting the Frobenius term uses product unbiasedness. Splitting the entries by a **coordinate** projection $Q$ preserves this lower bound. For $M=F\Sigma J^\top$ and $K=F^\top P_QF$, the projected singular values are those of $\sqrt K\Sigma$, up to zeros. Nuclear norm dominates trace even when the two factors do not commute. Applying this to both projections gives (4). Unmatched dimensions have zero folded cost.
* I checked the [angular motion proof](../../shared/theory/principal-angles.md#angular-change-under-subspace-motion) and [sorted transport](../../shared/theory/deterministic-planes.md#transport-of-folded-angles) for general subspaces. Compression by one dimension changes the number of eigenvalues in $(\sin^2 u,\cos^2 u)$ by at most one, by subtracting two interlacing tail counts. Integrating costs at most $z$. Along a principal rotation of a frame $W$, write $K=W^\top P_TW$. The residual $(I-WW^\top)P_TW$ has Gram $K-K^2$. Hence the trace derivative for a smoothed 1-Lipschitz function of the fold is bounded by $\|W'\|_*$ through the operator norm bound $2\sqrt{\lambda(1-\lambda)}\,|g'(\lambda)|\le1$. Smoothing slopes in the angle variable, flat near both ends, permits repeated eigenvalues and endpoint angles. Choosing the slope to be the sign of the difference of fold counts integrates to the $\ell_1$ distance of the sorted lists. This uses no flat-spectrum restriction.
* In (5) the strict keep test gives $a>\|x\|_1/2$ from $\|x\|_2^2\le a\|x\|_1$. A polar pivot of magnitude at most $1/\sqrt2$ would force $H\le\|x\|_1/\sqrt2$. The row norm bound therefore rules out shared pivots. Strict column dominance gives independence. Completing $J$ to an orthogonal matrix shows the diagonal of $J\Sigma J^\top$ is a doubly stochastic average of the padded spectrum. Pair the largest savings $d-f(\tau)$ with the largest scales. Equivalently the largest angular costs meet the smallest scales, with $\ell$ in omitted rank slots.
* After dropping angles at least $z$, $ZD=E$ gives $(1-A_j)\max_i\|Z_{:,i}\|_1\le\tan\tau_j-A_j$ at a maximizing column. Since $\tan\tau_j<1$, the maximum is below one. Substitution bounds each column by its own slope. Projecting off the other graph vectors preserves $e_j$ and contracts the tail, so the successive replacement costs sum to at most the retained angles. Deletions pay $z$ each. The empty selection uses only deletions.
* For (6), $e<\lambda d$ excludes every omitted slot. Applying the concave function $\arctan\sqrt{x}$ to the diagonal and spectrum of $Z^\top Z$ bounds the sum of ordinary angles by $\sum\tau_j$. Convexity of $I$ and $I(0)=0$ give $\sum I(f(\tau_j))\le I(e/\lambda)$ on this domain. The strict threshold matters for this argument. A unit column $(1,1)^\top/\sqrt2$ has excess $d$ and fails the strict keep test.

## The budget converses

**Case A.** The commuting remainder contributes zero fold even at unequal ranks. With $Z$ as in the note, task 2 pays for at least $Z$ radians and task 1 for at least $hp-Z$. Trimming the tail preserves order. Moving mass from the last positive angle to the first unsaturated angle cannot increase cost because both the receiving weight and its marginal $f'$ are no larger. The cheapest $h$ scales on each side therefore suffice for the lower bound, including ties. Reversing one saturated list makes the two lists add to $p$ coordinatewise. The task-2 cost is continuous and strictly increasing in $Z$, including at $p=\ell$, so inversion gives (2). Attainment uses the specified opposite ordering and remainder scales.

**Case B.** On the first interval $q<\ell$ permits (6) on task 2. Sorted transport bounds the sum of positive shortenings by $\delta\le q$. Bound each weight by $a_1$. The shortenings then save at most $a_1\Delta_q(\delta)$ because $\Delta_t(x)=f(t)-f(t-x)$ decreases with $t$ and $\Delta_q$ is increasing, convex and zero at zero. This step is independent of (1).

On the second interval $e_1>a_2 w_2$ is already above the claimed bound. Otherwise (1) forces $p<\ell$, permitting (6) on task 1. With the note's blocks, (4) charges $\operatorname{tr}(A_0P)\le a_2(1-\cos\delta)$ by the increasing ratio $(1-\cos x)/f(x)$. At zero all tilt blocks vanish. Rotating the two projections back gives blocks $(I-P)A_0$ and $-XA_0$ up to a right isometry. This yields $\|XA_0\|_*\le e_1+\operatorname{tr}(A_0P)\le a_2\sin\delta$.

The two task-2 dual frames have orthonormal columns in the required subspaces. Expanding gives the signed coefficient $c_i-s_i$ on $\langle l_i,Xu_i\rangle$. The dual operator norm uses its absolute value divided by $a_i$ and weighted by $b_i$. The three comparisons in (1) control the two diagonal sums and this norm separately, even for complementary ordinary angles. The resulting saving is at most $b_2\Delta_p(\delta)$. Thus $B\ge e_2\ge W_1+b_2 f(p-\delta)$, giving (2) by monotonicity.

**Boundary of the fixed order.** Shortening only plane $i$ at small task-1 excess $u$ saves $H_i(u)=b_i\Delta_{p_i}(I(u/a_i))$ on task 2. Since $I'(0)=1$, $H_i'(0+)=b_i g_i/a_i$. If the third comparison reverses strictly, $H_1(u)>H_2(u)$ for sufficiently small $u>0$. The proposed second branch then costs more at $B=W_2-H_1(u)$. The note's exact reverse example exhibits this failure within (3). It leaves open whether optimizing the order and split in (3) always suffices.

## Attainment, mixing and examples

Each nontrivial plane lies in $\operatorname{im}A$ because its two active lines span it. Active remainder directions lie there too. Extending through $\operatorname{im}A$ first justifies the [common lifts and kernel scaling](../../shared/theory/nuclear-axes.md#simultaneous-nuclear-minima-in-all-dimensions). One finite multiplier works for both inputs. The active entries are bounded by the product operator norms, and the deterministic partial identity makes both entrywise bounds exact. Each plane then costs its own scale times $f$ of its assigned angle. In the variables $b_i f(x_i)$ the decreasing concave objective allows full feasible spending and at most one split at an optimum within (3).

The nuclear floors $N_t=\|C_t\|_*-\|C_t\|_F^2$ exclude $B<0$. Assigning all folds to task 2 gives $N_1$ when $B\ge W_h$. Chord slopes $-a_j/b_j$ are nondecreasing, followed by zero. Conditional application of the deterministic bound followed by Jensen and monotonicity proves the unconditional budget claim. In the [alternating example](../../shared/theory/nonflat-spectra.md#examples-and-boundary), the normalized point $B'=1664/3485$ gives deterministic $E'_1=6/17$ and randomized $E'_1=22/85$. At the repeated fold $\ell$ the unscaled vertices $(B,e_1)$ are $(0,3d/2),(d/2,d/2),(3d/2,0)$ by direct substitution.

## Replay and independent tests

Codex performed this AI review using CPython 3.11.15. The [original script](../../shared/theory/check_weighted_planes.py) reproduced the [11-line transcript](../../shared/theory/check_weighted_planes.txt) byte for byte. Its subset enumeration checks the plane candidates at the listed budgets. The general converse uses the mathematical argument.

The independent [exact checks](check.py) use rational arithmetic and no random seed. The [output](check.txt) records three tests.

1. A rank-two matrix with three columns gives a strict test of rearrangement. The valid weighted charge is below $21/100$, the actual entrywise excess lies between $21/100$ and $7/25$, and pairing large costs with large scales would exceed $7/25$.
2. A common rank-seven factor with a nonzero kernel, unequal product ranks, private right rotations, complementary angles and tied remainder scales gives five exact policies. Integrating the rounded inputs verifies the means and losses. Endpoint mixtures improve the two interior deterministic excesses by $6/65$ and $8/195$ at unchanged task-2 costs.
3. For $(\cos q,\sin q)=(12,5)/13$, $(\cos p,\sin p)=(4,3)/5$, $a=(7/8,1/2)$ and $b=(13/20,1)$, complement either ordinary angle. Two comparisons in (1) hold with equality. The 324 parameter settings include mixed planes and both signs of the cross term. Both branches attained interior equality for each orientation. Of 98 direct rotation checks, 36 used two nonzero tilts. These are finite checks.

From the repository root run

```sh
set -e -o pipefail
r=artifacts/tc-overnight/reviews/weighted-planes
shasum -a 256 -c "$r/inputs.sha256"
(cd artifacts/tc-overnight/shared/theory && python3.11 -B check_weighted_planes.py | cmp check_weighted_planes.txt -)
(cd "$r" && python3.11 -B check.py | cmp check.txt - && shasum -a 256 -c SHA256SUMS)
```
