# Almost every small perturbation can make a transcript expensive

The [two-input separation](sensitivity.md) uses a deliberately chosen two-level perturbation. Is this precision necessary? For deterministic certification, a whole box of perturbations around **any** input direction gives essentially the same lower bound. This is an average-case lower bound on **reaching a feasible transcript**. It would be false as an assertion about producing a mask which merely happens to work on the actual table.

## Statement

Let $d$ run through powers of two, $\lambda=\sqrt{2\ln(4d)}$, and let $g\to\infty$ with $g\lambda\le\sqrt d/2$. Set $\sigma=g\lambda/d$. Fix **any** center $x\in\mathbb R^d$ of norm one. Add independent uniform noise on $[-\sigma,\sigma]$ in each coordinate to obtain the one-input bank $X$. There is a distribution on raw Hadamards depending only on $d,g$, supported entirely on completions of the [same Walsh transcript](sensitivity.md#a-common-prefix-of-observations) of fewer than $5d$ reads. Give this transcript free.

With probability at least $1-\exp(-\Omega(d\log g))$ over the perturbation, the following holds **simultaneously for all deterministic adaptive strategies**, even with unlimited computation and full knowledge of $X$ and the distribution. Over the supplied table, except with probability $\exp(-\Omega(d\log g))$, the strategy requires
$$
 \Omega\!\left(d(\log g)^{3/2}\right) \tag{1}
$$
further scalar probes before the [common-mask discrepancy](../../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md) can drop to $\lambda$. The exceptional *tables* may depend on the strategy. This holds even when the completion set is restricted to the support of this distribution.

For fixed $0<\gamma<1/2$, choose $g=d^\gamma/\lambda$. The perturbation has Euclidean norm at most $d^{-1/2+\gamma}$, yet (1) is $\Omega_\gamma(d(\log d)^{3/2})$. At the flat center this even holds for relative coordinate changes bounded by $d^{-1/2+\gamma}$. The theorem says nothing about the center itself. It rules out a cheap selector stable on such a neighborhood at the **linear** work scale. The lower bound still allows near-linear selection. The previous [existential result](../h-geometry/density.md) in particular handles a specified two-level input near the flat center, which a high-probability statement alone would miss.

## Quantitative version of the signed-product rectangle argument

Use the [alternating private stages](../h-geometry/signed-lower.md#the-two-parties) at order $n$ (called $T$ there), a sufficiently large power of two. Throughout this part the matrices are normalized. Write $p=4^k$ for their digit size with $k=\lfloor\sqrt{\log_2 n/4}\rfloor$, $r=k$, $M=n/p$, $h=(\log_2 p)^2$ and $K=\lfloor2^{\rho p h}\rfloor$ for the alphabet size, $0<\rho\le10^{-6}$ as in that proof. Each of $r$ pairs of stages applies Bob's $B_i$ and then Alice's $A_i$ on separate digits. Each party chooses its $rM$ letters independently and uniformly. Include the final public orthogonal padding stage and denote the full normalized matrix by $U(a,b)$ on their private choices $a,b$. One physical entry of the raw matrix can be recovered from one bit per party by the unique public path.

Fix a pair $(a,b)$, called a baseline. For an input $v\in\mathbb R^n$, the [rank tests](../h-geometry/signed-lower.md#a-change-by-alice-tests-many-of-bobs-lines) concern changes $A_i',B_i'$ with the following properties.

1. $A_i'$ changes more than $.9M$ lines. For $V=(A_i')^\top A_i$, use the fixed coordinate split into left and right given there, writing $C=P_L V P_R$. Bob's lines preserve the split and at least $.1M$ of them are rich lines on the right.
2. $B_i'$ changes more than $.01M$ rich lines. With $U_{<i}$ the baseline prefix up to the previous stage pair, the test matrix
$$
 D=C(B_i-B_i')U_{<i}
$$
has $\|D\|_{\rm op}\le2$ and $\|D\|_F^2>.0018 n$ by the same row-energy computation and orthogonality. There are at most $rK^{2M}$ tests per baseline.

Set $\delta=\sigma/n$. Require **every** test to have $\|Dv\|_2>2\delta$ and call such a baseline good for $v$.

### Probability of a failed test

Suppose the coordinates of $v$ are independent with densities bounded by $1/(2\sigma)$, with arbitrary locations. There are at least $l=\lfloor n/4000\rfloor$ singular values of $D$ at least $.02$. Otherwise the sum of their squares would be at most $4l+.0004n$. By Cauchy–Binet, the sum of the squared minors of size $l$ is the elementary symmetric sum of order $l$ in the squared singular values. Hence an $l$-row, $l$-column minor has absolute determinant at least $(.02)^l/\binom nl$.

Condition on all coordinates outside its columns. If $\|Dv\|_2\le2\delta$, the selected rows lie in a box of volume $(4\delta)^l$. Pull it back through the minor and apply the density bound. The probability is at most
$$
 (2\delta/\sigma)^l\binom nl /(.02)^l
 \le (C_0/n)^l
$$
for an absolute $C_0$. Even a union over $4^n$ proposed vectors satisfying these marginal hypotheses and over the tests has probability at most
$$
 4^n r\,2^{2\rho n h}(C_0/n)^l=\exp(-\Omega(n\log n)).
$$
No independence between the proposed vectors is used. The bound is uniform over the baseline. The strict singular-value margin matters. Rank alone need not give this estimate.

### Product sets of small output diameter

On any rectangle $\mathcal A\times\mathcal B$ of private choices such that the set of $U(a,b)v$ has Euclidean diameter at most $\delta$, the unconditional probability of pairs **in that rectangle and good for the fixed vector $v$** is at most
$$
 \exp(-\Omega(rM\log K))=\exp(-\Omega(n(\log n)^{3/2})). \tag{2}
$$
Here is the modification of the [exact rectangle proof](../h-geometry/signed-lower.md#counting-inside-a-rectangle). The counting order is important since the possible stages inside a rectangle need not be independent.

Read Alice's choices backwards. A suffix admitting more than $2^M K^{.9M}$ options at stage $i$ gives a large stage. The fraction of Alice's entire space occupied by choices in $\mathcal A$ with fewer than $r/2$ large stages is at most $2^r(2^M K^{-.1M})^{r/2}$, by specifying the large stages and counting options. For each other $a$ and each large stage take $a'$ agreeing later and changing more than $.9M$ lines at this stage, possible by the same Hamming ball count.

Now read Bob forwards for this fixed $a$, counting good extensions in $\mathcal B$. At the large stage fix Bob's earlier prefix and left-side letters. For a given extension put $w=U_{<i}v$ and let $w'$ use $a'$ instead of $a$. Both are fixed. The outputs for $(a,b)$ and $(a',b)$ are within $\delta$. Cancel the orthogonal suffix, multiply by $(A_i')^\top$ and project to the left. This yields
$$
 \|C B_i w-(P_L B_i w'-P_L V P_L B_i w)\|_2\le\delta .
$$
The parenthesis does not depend on the right-side letters or later Bob stages. Subtract for two extensions and obtain $\|C(B_i-B_i')w\|_2\le2\delta$. Goodness of the first extension forces at most $.01M$ changes among the rich lines.

For each choice on the left with any good extension, count around one such extension on the rich lines. Allow arbitrary choices elsewhere. With at least $.1M$ rich lines the total number at the stage is at most $K^M 2^M K^{-.09M}$. At least $r/2$ stages give this saving, yielding (2) together with the count on Alice's side.

## From scalar probes to small diameters

Use the [private matrices behind the prefix](sensitivity.md#private-matrices-behind-exactly-those-answers), now with $n$ the largest power of two satisfying $n^3\le g/128$, $B=d/(2n)$ and with independent raw private matrices $C_b=\sqrt n\,U(a_b,b_b)$. Subscripts on the parties distinguish their private choices from the outer block index $b$. The $1+\log_2 B$ public blocks contain every basis column. The other blocks share two public Walsh rows as required there. The raw rows with outer index zero and inner leading bit one give sums over the private blocks, up to a fixed public contribution.

For a proposed mask the corresponding private input in block $b$ is the $n$-vector
$$
 v_b(j)=s_{b,0,j}X_{b,0,j}-s_{b,1,j}X_{b,1,j}.
$$
For any fixed choice of the $2n$ signs its coordinates are independent, each with density at most $1/(2\sigma)$ by conditioning on one summand. Call a block good if its baseline is good for **all** $4^n$ choices. Over both the perturbation and the private choices the probability of at least $B/8$ bad private blocks is at most
$$
 2^B\exp(-\Omega(B n\log n))=\exp(-\Omega(d\log g)).
$$
Here $\log n=\Theta(\log g)$ and the blocks are independent before conditioning on any replies. Markov gives the claimed high-probability set of perturbations for which the same exponential estimate, with a smaller constant, holds conditionally over the private choices. This event is independent of the strategy.

Fix such an $X$ and any deterministic depth-$q$ probe tree. Pad early leaves by repeated probes. A feasible transcript stays feasible on refinement. Refine each reply to the two local bits sent by the parties, using constants for public entries. There are at most $4^q$ resulting leaves. Each fixes a Cartesian product of rectangles, one per private block. Indeed the addresses are now fixed and each local bit checks just one private input of one party. We still require the common mask to exist on the original transcript.

At a feasible leaf fix any such mask. For each inner row the ranges of the raw private answers $C_b v_b$ over the respective rectangles add, because every combination is possible. Their sum is at most $2\lambda\|X\|_2\le4\lambda$. If the normalized answer in a block has Euclidean diameter greater than $\delta$, some raw coordinate has range greater than $\delta$. Thus the number of such blocks is at most
$$
 4n\lambda/\delta=4n^2d/g\le B/16.
$$
Apart from the event of many bad baselines, at least $B/2$ private blocks are good and have small diameter. Take a union over at most $2^B$ choices of these blocks. For each choice, multiply (2) in the **original product measure**. The signs, rectangles and set of blocks have all been fixed before this multiplication. The probability that the strategy has reached a feasible transcript is at most
$$
 \exp(-\Omega(d\log g))+
 4^q\,2^B\,\exp(-\Omega(B n(\log n)^{3/2})).
$$
For $q$ a sufficiently small constant times $d(\log g)^{3/2}$ this gives (1). No union over strategies was needed.

**Zero error versus high success probability.** The same depth bound holds with the stated high probability jointly over the table and independent coins of any zero-error selector. For each fixed perturbed input there are finitely many support tables. Except on a null set of tapes the deterministic rule given by the tape is correct on all of them wherever it returns. Apply the bound to the first $q$ probes on each tape and average. In particular the expected cost is also bounded below. For a selector allowed to err, independent fair signs with zero reads already succeed on each actual table with probability at least $1/2$ by the usual exponential union bound. Those masks carry no guarantee on all the completions.
