# Two scales on two reducing planes

**Internal AI review.** I support the [deterministic budget table](../../axes/two-scales/frontier.md) and its conditional convex hull under either stated hypothesis at [the pinned revision](inputs.sha256). Both rank-two products have operator norm at most one, positive folds and both larger scales on the same reducing plane. The model supplies free transforms, one shared decoded weight and in-range adjacent ternary rounding with unbiased products. This partially answers the [weighted-plane question](../../plans/weighted-planes.md). The proof leaves arbitrary scales, opposite pairings and the broader [finite-rate criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) unsettled.

## Common bounds

Product unbiasedness and integer outputs give $E_t\ge\|M_t\|_{1,e}-A_t-1$. In [private plane compression](../../../tc-overnight/shared/theory/nuclear-axes.md), a third possible pivot is excluded by $|P_{3j}|\le1-P_{33}$ for $j\ne3$ and $Pz=z$. The remaining two classes give pairwise intersecting real intervals after shifting one by $\pi/2$. This preserves the left Gram. In the [rank-two estimate](../../../tc-overnight/shared/theory/same-order.md), positive row products sum to at least $h$. The resulting slack is at least $2d(z-1)$, enough for the support-function correction since its final comparison has numerator $(2-4d)z^2+z-1>0$ for $z\ge1$. This gives (3) separately at each ratio.

Both active planes lie in the weight image, so the [partial identity lift](../../../tc-overnight/shared/theory/weighted-planes.md) works simultaneously. The operator norm bound and a common kernel rescaling keep inputs in range. Adjacent rounding attains (2). For $0\le B\le A_2v+W$ the second task's spend on the first plane ranges from $\max(0,B-W)$ to $\min(B,A_2v)$ at full spend. The first cost is concave there, giving exactly the four endpoint formulas. Every arc lies above its chord. Conditional mixing therefore gives the lower hull with one mode bit and supplied transforms. The scalar format costs $2k(m+n_1+n_2)$ bits.

## Small first angle

For (5) the [row lemma](../principal-angles/row-geometry.md) includes $d_t=d$. With only one high row equality requires one unit diagonal and two half diagonals, so either tied coordinate completes the pair. In the [angle comparison](../principal-angles/review.md), the absolute derivatives of the ordinary angles sum to at most the nuclear speed of the moving frame by testing against the signed orthonormal residuals. Folding cannot increase paired changes. Thus the $P$ fold loses at most $I(d_t)$. Up to $I(d_t)\le q$, concavity puts the largest total saving on $q$. The leading line's distance to the complementary block is at least $\pi/2-q-I(d_t)\ge q-I(d_t)$.

When $d_t<\min(b_t,v)$ the two charges cover $A_t d_t$ and $W+A_s F_q(d_t)$. Otherwise, with both lines far and both excesses below $W$, the larger $d_t$ is at least the fixed point $f(P/2)$, where $F_P'=-1$. The resulting saving covers the missing $v$. With one line near and its partner beyond $\pi/6$, the two left sides of (6) decrease on the indicated interval. Their endpoint bounds give $d_t<v$ and cover the maximum $2f(P/2)-W$ of $z+F_P(z)-W$.

For two near lines the [single-task certificate](../../../tc-overnight/shared/theory/same-middle.md) needs only its first cover. The projection gives $(1-s^2)(1-n^2)\ge3/4$. In bounding the column norm, take the positive part of the second coordinate bound before rationalizing. The resulting denominator is bounded above using $nL$. For $h\ge32n^2$, $m>0.988$ and $V>0.06$ already suffice. In the other case I checked the outward root bounds, monotone exclusions and bisections. The first cover finished with 386 proved and 57 excluded leaves.

For (7), taking absolute diagonal entries replaces the absolute signed sum and difference by their maximum and minimum. Hence $D+J\le a+b$ and $|D-J|\le a-b$ even for opposite signs. For $J\ge b$ use concavity of the sum of inverse cosines. For $J\le b$ the same decrement $b-J$ increases $\arccos$ at least as much starting at $a$. Thus the remaining angle covers $|\gamma-\beta|$. The ratio of costs is nondecreasing in both arguments and stays below two at $(\pi/6,\arctan(3/8))$.

## Scale separation

The first threshold gives $(A_t-1)f(L)\ge A_tv+W$. For a task below that whole-plane cost the selected row dominates all others combined since $2\cos L-1-v=f'(L)+f(L)-v$ and $A_t f'(L)>1+W$. To justify alignment explicitly, a turn by $x$ changes each row's folded angle by at most $x$. Concavity bounds the increase per unit Euclidean length by $f(x)$, exactly the pivot's saving per unit length. After alignment $X\cdot r=\sqrt{a^2+\rho^2b^2}/\sqrt{a^2+b^2}$, so the area $\rho$ gives the claimed $\mu$. The loss from $C<1$ is covered by $\sqrt2(\mu+\rho)\le1+C$, proving (8).

In (9), coinciding coordinates give $\eta_1+\eta_2\ge\alpha+k_t$ and distinct ones give $\eta_1+\eta_2\ge\pi/2-\alpha+k_t$. The latter cosine comparison remains monotone through $\alpha+\eta_t<\pi$. Averaging pays $(\sin\alpha)T/4$. The reduction coefficient $2/(A_t^2\cos L)$ is at most $\sin\alpha/8$ by (1), including zero contribution when $\eta_t=0$. For $\gamma<P$ the sine chord gives deficit at most $2n_1n_2$. For $\gamma>\pi/2-P$ integration from $\pi/2-P$ gives at most $3(n_1^2+n_2^2)/\sqrt2$. Both fit within $3T$, covered by (9) times $\min A_t f'(L)$.

## Two limits of the proof

* Take $\cos q=35/37$, $\cos\beta=24/25$ and a coordinate along the normalized sum of the two unit plane bisectors with coefficients $4,1$. Here $q>P$. Both leading lines lie within $q$ of that coordinate, yet $\cos^2\theta_t-\cos^2(q/2)=13/31450$, so $\theta_1+\theta_2<q$.
* Take normalized rows $(15/8)(24,7)/25,(1,0),(0,1),0$. The ratio is $17/8$. For $\cos\alpha=4/5,\cos\beta=21/29$, the [exact construction](check.py) has both excesses below $733/580$. The nearest coordinate to the leading line is the first row. Aligning it raises the entrywise sum by $(2-15/8)(6/25)=3/100$. Nearness alone cannot replace row dominance. These examples challenge extensions of proof steps only.

## Replay

Python 3.11.15 reproduced both supplied transcripts exactly, including the strict changes of preferred middle candidate. The independent replay checks the two limits with fractions and probes (7), (9) and the fold deficit numerically on 1,728 frames, with 384 eligible for (7). The sampled bounds use tolerance $10^{-12}$. The general conclusions use the arguments above. Run from the repository root.

```sh
set -e -o pipefail
a=artifacts/tc-followup/axes/two-scales
r=artifacts/tc-followup/reviews/two-scales
t=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$r/inputs.sha256"
shasum -a 256 -c "$a/inputs.sha256"
(cd "$a" && shasum -a 256 -c SHA256SUMS && python3.11 -B check.py | diff -u check.txt -)
(cd "$t" && python3.11 -B certify_same_middle.py | diff -u certify_same_middle.txt -)
(cd "$r" && shasum -a 256 -c SHA256SUMS && python3.11 -B check.py | diff -u check.txt -)
```
