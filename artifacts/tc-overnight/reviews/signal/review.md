# Independent review of the group alignment bound and the depth example

24 December 2026 UTC. Internal mathematical audit by a fresh Codex agent using Python 3.11.15. The exact model variant and thinking setting were unavailable.

**Verdict.** I support the sharp group test, tied-gradient construction, exact rankings, disjoint alignment rate and the three transition rows, with two qualifications for the original depth text. The softsign coordinates must be specified. A tie of limiting keys leaves the associated finite-depth order unsettled. I rechecked the revised text and support its two clarifications and its extension to arbitrary overlaps. Both boundaries have exact examples below.

These results address the fixed-checkpoint direction and ranking diagnostic described in the local [selection plan](../../plans/training.md) and [earlier paper comparison](../rank/review.md). I used those records for the scope of LESSER §6 without fetching the paper. In particular the head here uses the isolated readout contribution, the full gradient includes both uses of the embedding, and the direction uses an equally weighted complete selection centered by the exact pool mean. The targets here are recall, Kendall and centered cosine. This review establishes no empirical coverage, runtime win, training trajectory, minibatch approximation, or task-accuracy claim.

## Evidence

The six initial files under `artifacts/tc-overnight/t/theory` had the following SHA-256 digests.

```text
08aacb33ae9a4d40868feafa31bdceaf33f03e280125d8a1fd70b817efaa5f3f  signal.md
fe4b11cbeee880b8cc1a7abcb2eb2ed8400dcc979d6742a009802331dc82213d  signal.py
3f985ca3f89d8a3e04d653b75ebd94767115cc7df83e8b5d32b7e3abe350ffb8  signal.txt
809eecf3b4e05ef4670ee79ee1106d7cda8dcce56ed2353fbeb04d7b0c57cfea  depth.md
298914c2d7901e407af1f915b72bfe67c4a0074065817fc7537312347e0d277d  depth.py
ead2c551e68d79bca76088da0e79c943339e0dcdee255c07c26ff820526e670a  depth.txt
```

The [archived initial depth note](../initial/t/theory/depth.md.txt) matches its digest above. I rechecked the revised `depth.md` at SHA-256 `c65d9db7cf8f145a0d304ca99130413d83ca5cbb5bdfd476d8967575e0f1199a`. The other five digests were unchanged. Both archived standard outputs matched byte for byte before and after this revision. The three additional scripts next to this review use standard-library rational arithmetic and do not import the original scripts.

## Why the bound is sharp

Write $x=d_S,y=d_F$, $h=|S\setminus F|$, and $a=\|x\|,b=\|y\|$. Group membership gives $h\le\min(k,m-k)=H$. The difference coefficients have zero sum, squared norm $2h/k^2$, and support in the group. Thus $\|x-y\|^2\le4T$. The common unit projection gives $a,b\ge L>0$. For their angle $\alpha$,

$$
2\sqrt{ab}\sin(\alpha/2)\le\|x-y\|\le2\sqrt T,\qquad
2\cos(\alpha/2)=\|x/a+y/b\|\ge L(1/a+1/b)\ge2L/\sqrt{ab}.
$$

The first inequality follows by discarding $(a-b)^2$ from the squared distance. Consequently $\tan^2(\alpha/2)\le T/L^2$. This verifies the proposed threshold and gives the same sharp lower cosine $(L^2-T)/(L^2+T)$ even when negative. The original nonnegative-dot argument suffices for its stated positive target. If $H=0$ or $\sigma=0$, the updates agree. At zero variation with a projected head and common tie priority, both orders choose the same prefix inside the group.

For the construction with positive exchange count and variation, the projected score is strictly increasing in the sum of the first two coordinates, since the third coordinate is one. Each row off the group has sum below $L+u$. With $H=k$ the $k$ head winners exceed this level. For $H<k$ they are the only group rows at or above it. Any remaining tie is internal to a selected or rejected block. The full score is negative off the group and strictly decreasing in the contrast within it because $u>\sigma/\sqrt{2H}$. When $m<2k$ the shared rows fill all remaining places. The centered group matrix has rank one and norm $\sigma$. Rotating the head plane to two parameter axes realizes the same sharpness by the stated scalar network, whose residual is one. This is a worst case over panels with only the given summaries. Adding fixed architecture, support, or query constraints may narrow that class.

The geometry replay tested 672 panels including a second rational head rotation, 56 negative extremizers and 56 cases of equality at $4/5$. It checked 2,704 half-space pairs, including 2,556 with unequal norms. Two concrete failure checks follow.

* For $k=1$, query $(1,0,0)$ and rows $(10,b,1)$ with $b=1,3,2$, the projected head picks the second and the full cosine picks the first. Both raw group projections onto the query are 10, but their centered projections vanish. Their directions are opposite. Dropping either head or full containment also allows cosine $-1$ even with zero variation inside the group.
* At $N=9,m=8,k=4,L=2$, take four deviations $+1$ and four $-1$ along a common axis in the sharpness construction. Their row norms are one. Substituting one for the operator norm predicts $31/33$. The squared operator norm is eight and the attained cosine is $3/5$. The affine-block inequality itself follows by multiplying the concatenated cotangents, scaled blockwise by $z_i$, by the transpose of the concatenated inputs. Repeated uses of a parameter must be added before treating distinct blocks as orthogonal.

## The tied classifier and its boundary

The construction specifies checkpoint values. Differentiation treats every dense matrix entry as trainable, including zeros, with the two occurrences of $E$ sharing parameter coordinates. In particular the answer rows are independent parameters at that point. The directional derivative of the scaled loss is the residual dotted with the derivative of $Eh$. Each source token has mass one before normalization, with correct and incorrect answer masses $2,1/2$. It follows that $E^\top r=0$ and $E^\top d=2v$. At depth $n$, the lookup contribution to the embedding is $s_i\beta\theta^n\delta_i(f-b)^\top$. Its dot with the readout contribution is $s_i\beta c\theta^n$, nonzero and of either sign. The true tied embedding block therefore differs from the head. The group bound uses only the head's membership in $P$, so this distinction does not invalidate it.

I differentiated all trainable entries by propagating simultaneous first differentials through dense matrix products and softsign. For $k=1,2$ at depths $0,1,3$, with ordinary, common and split perturbations and two extra one-sided ties, I checked 152,124 full-gradient coordinates including zeros and both Gram identities on 1,004 ordered pairs including the diagonal. For $k=1$ with unequal $t$ and equal $a$, the head ties and full scoring picks row 2. An opposite construction gives equal private energy with unequal $a$, making full scoring tie while the head picks row 2. Fixed ID priority picks row 1 in each tie. Both tests preserve containment.

The sign classes have distinct query-dot signs. In a class the head ranks by the private feature size and the full score by the complete private energy, with both comparisons reversed for negatives. At depth zero the intersection of attainable normalized energy intervals contains $[4.5,4.8]$ after removing the constant 2. Changing the source widths can thus set any within-class order while keeping readout gradients and query numerators fixed. This varies the checkpoint weights. In the full reversal all $2\binom{2k}{2}$ within-class pairs disagree and the $4k^2$ cross-class pairs agree, giving $\tau=1/(4k-1)$.

In the two extra-coordinate panels all individual query scores and candidate norms coincide. The common addition cancels on centering. The split addition contributes vectors of opposite sign and length $32\beta$. In units of $\beta^2$ the two original centered squared norms are less than five, so the perturbed dot is at most $5-1024$ and the product of norms at most $5+1024$. The negative numerator makes the latter upper bound appropriate. I recovered the three truncated cosines $0.913383,0.913383,-0.990806$ for reversal, common and split. Pairwise correlations contain information absent from the individual observations.

## Depth and shrinking margins

**Coordinate qualification.** In a fixed two-coordinate subspace away from $f,v$, take the orthonormal pair $x=(4,-3)/5,\ y=(3,4)/5$ with $a=t=1$. The diagonal is identity on this plane, but $\phi(y)=(3/8,4/9)$ and $x^\top\phi(y)=1/30$. The corresponding scaled source logit changes from zero to $1/30$. The revised choice of named axes excludes this example. In that basis $A_j=a/(1+ja)$ follows by reciprocation, and the reverse factor is $(3/2)/(1+1/2)^2=2/3$. The common, signed and private entries in each new dense block lie in distinct columns of its $v$ row, with respective squared coefficients $4/9,1,4A_j^2$ after removing $\beta^2\theta^{2(n-j)}$. This checks the $B_n,W_n,D_{i,n}$ increments and preserves the class separation.

The affine inequality for the uniform cap holds at $p=0,1$. Hence $\sigma_n^2/(2kW_n)<5/96$ at $k=16$ and the lower cosine exceeds $91/101$. At fixed $k$ the private energies satisfy $n^2D_{i,n}/\beta^2\to C_\infty$ uniformly. For each fixed lag $n-j$, $n A_j\to1$. Terms with $j>n/2$ are dominated by a constant times the geometric lag weight. The rest are bounded in sum by a constant times $n^2\theta^n$. The same holds for the cap.

For $r_n$ exchanges only the $2r_n$ private terms in the symmetric difference survive in $\|d_S-d_F\|^2$. The two squared norms divided by $\beta^2$ differ from $W_n/\beta^2$ by $O(n^{-2})$ and are bounded away from zero. The squared norm difference $(\|d_S\|-\|d_F\|)^2$ therefore contributes $O(n^{-4})$. This proves the revised asymptotic including varying $r_n$ and identical sets. For disjoint sets the coefficient and that of the worst-case test both equal $357187/1690108$ at $k=16$.

I bounded the scaled loss by rational intervals at depths 64, 512 and 4,096 for **all 17 exchange counts**. If $[l,u]$ bounds every $n^2D_{i,n}/\beta^2$, the two normalized squared norms lie in
$[A,B]=W_n/\beta^2+3[l,u]/(4kn^2)$. The difference in normalized lengths has square at most $(B-A)^2/(4A)$. Thus $n^2(1-\gamma_n)$ lies between

$$
\max\left(0,\frac{2r_n l/k^2-n^2(B-A)^2/(4A)}{2B}\right)
\quad\text{and}\quad \frac{r_n u}{k^2 A}.
$$

The script retains at most 72 exact lags in the geometric sum and bounds the remainder by the first omitted weight times the largest possible summand divided by $1-\theta^2$. Each resulting interval lies within $1/n$ of the corresponding asymptotic coefficient at those three depths. These are finite checks of the formula.

For $\delta_n=p/(1+4S_n)$ the positive energy derivative in $\eta$ is bounded by $2.2p$ and the opposing term is at most $-7.2p$. For fixed positive width, the derivative contributed by the final private head feature alone eventually wins. For finite limiting $\lambda$, the same lag argument with $(A_j^2)'=2a/(1+ja)^3$ gives $n^3Q_n'(a)\to2C_\infty$ uniformly as $a\to1$ over the shrinking interval. Direct pair comparisons reproduced all three limiting overlaps and Kendall values. With $\delta_n=\lambda n^3p$ at $n=4096$ I independently enclosed every comparison using the derivative bounds below, obtaining those same orders. This is a finite scalar calculation, with no large network run.

**Tied limiting keys.** Let $h=8-4(\eta_1+\eta_{17})$, $b_n=n^3Q_n'(1)$, and take

$$
\delta_n=n^3p\,\frac{h+(-1)^n/n^2}{b_n}
$$

for all sufficiently large $n$, with any allowed positive widths at smaller depths. Then $\delta_n/(n^3p)\to h/(2C_\infty)=11168784/23217155$. Each summand in the derivative at $a\ge1$ is between $a^{-2}$ and $a$ times its value at one. The mean-value theorem therefore gives

$$
\frac{D_{i,n}-D_{j,n}}{\beta^2p(\eta_i-\eta_j)}
  =\frac{4(i+j-18)}{650}+\frac{(-1)^n}{n^2}+O(\delta_n).
$$

The remainder is $o(n^{-2})$. At the limiting cutoff the tied pair 1 and 17 alternates in order, while rows 2 through 16 beat both. Direct interval checks at $n=36,37,38,39$ give strict full top sets $1\ldots16,2\ldots17,1\ldots16,2\ldots17$. The head always selects $1\ldots16$. Even the scaled loss then has two distinct subsequential limits, although the unscaled cosine converges to one. The revised distinct-key condition covers every tabulated value.

## Scope and accounting

For the structured family, checking supplied signs and widths takes $O(N)$ scalar work. The bound at $k=16$ requires zero full candidate probes and can precede either ranking. Evaluating the exact depth-dependent cap by its sum adds $O(n)$ work. The exact order rules cost $O(Nn+N\log N)$ at positive depth in the stated scalar model, or $O(Nn+N)$ for just a cutoff via linear selection. At depth zero direct scoring can already find the cutoff in $O(N)$ by the same identities. Rational bit costs and checking a promised structure from arbitrary dense matrices are outside these operation counts. The example guarantees no saving relative to a structure-aware comparator.

On an unstructured panel one must pay for the query, candidate forwards, head scores, directional passes, testing containment, obtaining a valid operator bound, and any fallback. Choosing the positive numerator group can fail when it has fewer than $k$ rows, includes every row, excludes a head winner, or yields no positive centered lower projection. If it includes all rows, averaging over all $k$-sets gives zero centered projection. A valid bound can require expensive gradient information. Merely knowing each candidate norm does not provide the needed correlation control.

For the local T criterion in question record `b5b93d2d-6e5b-4679-92be-417d295592cf`, alignment alone cannot certify individual cutoff decisions. At $\lambda=47/100$ the eventual $\tau=73/126$ and centered cosine exceed their planned targets yet top-set recall is only $1/16$. The alignment loss coefficient is $15/16$ of its disjoint value. The structured examples explain a separation between diagnostic targets and leave open the cost of a useful general cutoff rule. A follow-up is whether forward features give an inexpensive, sufficiently tight bound on centered within-group variation at a trained checkpoint.

## Reproduction

Run from the repository root with the shell variable `review` set to the directory holding this note and its three scripts. No weights, datasets, Spark, or network access are required.

```sh
set -e
set -o pipefail
(
    cd artifacts/tc-overnight/t/theory
    python3.11 -B signal.py | diff -u signal.txt -
    python3.11 -B depth.py | diff -u depth.txt -
)
for name in geometry differentiate regimes
do
    python3.11 -B "$review/$name.py" | diff -u "$review/$name.txt" -
done
```
