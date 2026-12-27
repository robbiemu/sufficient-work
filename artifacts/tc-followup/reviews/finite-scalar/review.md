# Scalar variance and paid shifts

**Internal audit.** I support the scalar optimum, the attaining law and the fixed whole bits per side under the pairwise shift requirement in [finite-shifts.md](../../lattices/finite-shifts.md) at `86a8e7c6a61aba26c7438978a15c0ae1ecde57b0d96e86a181bb247e155b1d3c`. The [plan](../../plans/finite-shifts.md) specifies separate conventions for five choices of $N$. The [rotation contract](../../lattices/rotation.md#one-weight-two-given-batches) fixes the other fields. This is an independent Codex check within the same project. The two extensions below are new arguments in this audit and need a separate check before reuse. I did not audit the matrix optimization, empirical screens or any external sources.

## Scalar proof and points of failure

Merge phases modulo one and omit zero masses. With $k\le N$ positive masses, the nearest infinite-lattice mean squared error $f$ is continuous, periodic and has $k$ tie points per period. Its supremum on any interval of length at least one is its period maximum $V$. A finite label restriction or any other rule can only increase squared error relative to the nearest point for the same center and state. On a gap $[a,b]$ between ties the chord exceeds $f$ by $(x-a)(b-x)$. Integrated over the period this gives
$$
 V\ \ge\ \int f+\frac16\sum (b-a)^3
 \ \ge\ \frac1{12}+\frac1{6k^2}\ \ge\ v_N.
$$
The integral is $1/12$ by integrating squared distance over a period for each phase. Equality requires $N$ equal gaps and all chord endpoints at height $V$. On each gap the two endpoint slopes are then $-1/N,1/N$. Only the tied phase's term jumps there, by $-2p$, so each mass is $1/N$. This includes a single gap for $N=1$. The argument concerns a supremum of mean squared error for biased rules. For an unbiased rule of constant variance it bounds every legal center.

For the private integer with $j=\lfloor y+1/2\rfloor$ and $f_0=y-j$, solve the three mass equations using $\mathbb E(K-j)=f_0$ and $\mathbb E(K-j)^2=f_0^2+1/4$. The two outer probabilities are $(f_0^2+1/4\pm f_0)/2$ and the middle probability is $3/4-f_0^2$. At the upper tie $f_0=-1/2$ the upward probability is zero. At the lower tie $j=1$. For fixed $K$ the reconstruction errors around $-M+K/N$, in units of $1/(2N)$, permute $1-N,3-N,\ldots,N-1$. Their variance in fine units is $s_N=(1-N^{-2})/12$. The private draw adds $1/(4N^2)$, yielding $v_N$. Its three outcomes can be drawn with at most three fair bits in expectation by stopping when a half-open binary interval is contained in one outcome interval. At depth $b$ at most two cells still straddle interior boundaries.

At $L=16,N=4,x=1/16$, direct nearest labels give $-3/8,-1/8,1/8,3/8$ in some order. The resulting mean is zero. At $x=M$ the maximal mean forces the largest label in every state, with variance $5/64$ below $3/32$. Center-independent state probabilities also matter. With $N=2$ the union of the two grids has step $1/2$. Applying the $N=1$ three-label law on that finer grid and sending the resulting phase gives constant variance $1/16$ on the proposed interval, below $v_2=1/8$. The phase law now depends on the center.

## Shift words

Two evaluations at different field points have an invertible two-coefficient subsystem. The determinant is a nonzero coordinate difference. Uniform coefficients therefore give uniform pairs. Ordinary arithmetic modulo four would fail here, since evaluations at $0$ and $2$ could only have the same parity. Per side the constant and the 64 centered one-coordinate function spaces are mutually orthogonal under the prescribed pairwise independence. Their dimensions require at least $1+64(N-1)$ positive-probability words, regardless of their probabilities.

| $N$ | Required support at least | Affine words | Bits per side | Both sides |
| --- | --- | --- | --- | --- |
| 1 | 1 | 1 | 0 | 0 |
| 2 | 65 | 128 | 7 | 14 |
| 4 | 193 | 256 | 8 | 16 |
| 8 | 449 | 512 | 9 | 18 |
| 64 | 4033 | 4096 | 12 | 24 |

The support bound rounds up to exactly these bit lengths for separate fixed whole-bit fields. The two independent words add to the step, signs and scalar labels, giving $16+m+64(4m+512)+16$ bits in the primary case. Each local scalar uses its coordinate's shift and fresh private randomness. For fixed centers this gives independent errors for any two distinct coordinates of one vector. The same shift may recur across rows or across columns, so independence of all errors would overstate the result.

## Extension 1. The widest symmetric interval at the optimum

For the full scalar class with $L$ consecutive points per state in $[-L/2,L/2)$, define
$$
 A=L-1/N,\qquad
 \delta_*=\frac{A-\sqrt{A^2-1/N^2}}2
         =\frac{1}{2N^2(A+\sqrt{A^2-1/N^2})}.
$$
The maximum $H$ allowing unbiased constant variance $v_N$ on $[-H,H]$ is $M-\delta_*$, where $M=(L-1)/2$. The original half-mesh margin suffices for the original private rounding rule. The wider interval uses a different label selection near the two ends.

For necessity it suffices to consider intervals of length greater than one, since the proposed bound is already larger. Equality in the scalar bound fixes the phases and their masses up to a common translation. Write the smallest point of each grid as $-M+r_h+b$ with $r_h=(h+1/2)/N-1/2$. Indeed, relative to $-M$, the smallest points must lie in $[-1/2,1/2)$, and sorting the equally spaced offsets gives $-1/(2N)\le b<1/(2N)$. The maximum possible mean is $M+b$. At center $x=M+b-\delta$, write the output as $M+b+r_h-D$, where the decrement $D$ lies in $\{0,\ldots,L-1\}$. Unbiasedness and the variance condition give
$$
 \mathbb E D=\delta,\qquad
 \mathbb E[D^2-2r_hD]=\delta^2+1/(4N^2).
$$
Since $D-2r_h\le L-1/N$, the right side is at most $A\delta$. Hence $\delta\ge\delta_*$. Reflection about $b$ reverses the states and label order, giving the same constraint at the other end. At the two extreme targets the gaps are $M+b-H$ and $M-b-H$. Thus $H\le M-|b|-\delta_*$.

For attainment first set $b=0$. The original law covers the middle. In the upper tail $\delta_*\le\delta\le1/(2N)$, use either of two laws.

* Decrement by one only in state $N-1$, with conditional probability $N\delta$.
* Decrement by $L-1$ only in state $0$, with conditional probability $N\delta/(L-1)$.

All other outcomes have $D=0$. Both laws have the required mean decrement. Their respective second expressions are $\delta/N$ and $A\delta$. The target exceeds the first by $(\delta-1/(2N))^2$ and lies below or at the second by the definition of $\delta_*$. Give the second law mixture weight
$$
 \lambda=\frac{(\delta-1/(2N))^2}{(A-1/N)\delta}.
$$
A single private trit independent of $h$ suffices. Select unit, full or no decrement with probabilities $(1-\lambda)N\delta$, $\lambda N\delta/(L-1)$ and the rest, then apply a selected decrement only in its designated state. This also works for $N=1$, when the two designated states coincide. Reflect for the lower tail. Translating the whole construction by $b$ attains $M-|b|-\delta_*$ on the symmetric interval. Thus any nonzero $b$ reduces the attainable symmetric radius.

For $L=16,N=4$, the sharp margin lies strictly between $7937007/8000000000$ and $496063/500000000$. At $\delta=1/16$, half the original margin, $\lambda=1/248$. The conditional decrement probabilities are $247/992$ in state 3 and $1/14880$ in state 0. The rare full decrement illustrates the cost in individual errors of preserving the same second moment.

## Extension 2. When zero covariance forces the word bound

Fix a single finite word $W$ with law independent of the center vector. Let $S_i$ be the grid phase for coordinate $i$, a fixed function of $W$. For all choices of the 64 centers in a Cartesian product of intervals of length greater than one, assume the following.

* Each coordinate is unbiased with constant optimal variance $v_N$ in its own fine units, with at most $N$ phases.
* Given $W$, each conditional mean error $m_i(W,x_i)$ depends on the word and its own center only. Distinct errors have zero conditional covariance given $W$.
* Distinct errors also have zero unconditional covariance for every pair of centers.

Then $|\operatorname{supp}W|\ge1+64(N-1)$. If in addition the conditional mean error depends on the word only through $S_i$, the shifts themselves are pairwise independent. The proof permits arbitrary private label distributions subject to the stated conditions.

For each coordinate suppress $i$ and set $g(x)=\mathbb E[m(W,x)\mid S]$, viewed as an $N$-vector. Equality in the scalar bound makes $S$ uniform with equispaced phases. Take an interior tie $t$ for phase $j$. The squared distance from the decoded scalar at $x=t+\epsilon$ to the **fixed** point $t$ has expectation
$$
 \mathbb E(\widehat x-t)^2=v_N+\epsilon^2.
$$
The nearest infinite-grid value averaged over states at $t$ is exactly $v_N$. In every other phase $\ell\ne j$ the nearest label to $t$ is unique and available, since equality holds at $\epsilon=0$. Any different label incurs a strictly positive additional squared distance to $t$. The excess over the statewise minimum is nonnegative in every phase, hence the conditional probability of a different label in phase $\ell$ is $O(\epsilon^2)$. Finitely many bounded labels imply
$$
 g_\ell(t+\epsilon)-g_\ell(t)=-\epsilon+O(\epsilon^2)
 \qquad(\ell\ne j).
$$
The entries sum to zero by unbiasedness. Therefore $g'(t)=Ne_j-\mathbf1$. Each phase has an interior representative tie. The span of the $g(x)$ contains their derivatives by finite-dimensional closedness and so contains every centered function of $S$.

Conditional expectation onto $S_i$ is linear. Consequently the span of the functions $m_i(W,x_i)$ in $L^2(W)$ has dimension at least $N-1$ before projection. The unconditional and conditional covariance requirements make these 64 spans pairwise orthogonal by total covariance. They are orthogonal to constants by unbiasedness. Counting dimensions gives the word bound. Under locality in $S_i$ the spans are precisely the centered functions of the corresponding shifts. Orthogonality of centered indicators then proves pairwise independence.

The quantifier over all pairs of centers is essential to this argument. With only one fixed pair, a single zero covariance does not ensure orthogonality of the full spans. Joint private rounding with nonzero conditional covariance could also cancel the inner product of the conditional means. The original scalar proof alone gives no such general bit converse.

## Replay and scope

From the repository root, using Python 3.11.15 and its standard library, reproduce [the saved output](check.txt) with [check.py](check.py) and verify [the inputs](inputs.sha256) and [outputs](SHA256SUMS).

```sh
r=artifacts/tc-followup/reviews/finite-scalar
shasum -a 256 -c "$r/inputs.sha256"
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
(cd "$r" && shasum -a 256 -c SHA256SUMS)
```

The replay has no random seed. It checks every distinct set of one to four ties with positive masses on the twelfths grid, all labels selected for each mesh point and phase at $L=4,6,16,256$ and $N=1,2,3,4,5,8,64$, and selected rational centers including ties and both endpoints. It brackets each new edge cutoff with exact integers and checks the mixed law on both sides. For the original piecewise quadratic law it recovers all right derivatives at representative ties for $L=4$. It enumerates all words and all 2,016 distinct coordinate pairs for each planned $N$. For field sizes $2,4,8,64$ it uses binary polynomial moduli $z+1,z^2+z+1,z^3+z+1,z^6+z+1$ and verifies that every nonzero multiplier permutes the field.

The [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) also asks about clipping and overload, more general coupling, vector and nested-lattice choices, instance geometry and reuse under charged transforms. This scalar audit leaves those questions open. A follow-up would test whether a paid word with smaller support can suffice at the same optimal variance when private label draws can be coupled across coordinates.
