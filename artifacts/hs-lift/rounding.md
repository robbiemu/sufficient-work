# Matching observations with just over a square root of errors

We strengthen the [adaptive comparison result](counts.md) on the same flat initial trials. With $\lfloor n^{1/2+\zeta}\rfloor$ extra errors at physical side $n$, for fixed $0<\zeta<1/2$, every exponent
$$
          \alpha<\zeta/2\quad\text{for exact bounded integer sums},
 \qquad   \alpha<\zeta/4\quad\text{for real comparisons}
$$
works in that result. This includes [elimination from interleaved decision trees](counts.md#eliminating-the-comparisons-even-when-raw-reads-interleave). In particular any fixed power above the square root handles any polylogarithmic number of either measurement. We assume the noise allowance here. This argument does not imply such a result at zero errors.

The difference is in the centering step. The original proof spends about the same small probability of change on each bit. We can instead concentrate changes where the observations demand them, while leaving a small probability of either answer everywhere for exact integer rounding.

## Parameters

Use $p=n^{-1/2+\zeta}/16$ and $\ln n\le K\le n^{\zeta/2-\epsilon}$ in the [list of systems](counts.md#a-reference-experiment), with fixed $\epsilon>0$. Allow $o(np)$ marked positions per system. Keep $X,\bar\mu,Y,\mu$ and the frequency notation. Use
$$
 L=10^4 K/p,\qquad
 \eta=10^{-10}/K,\qquad
 \beta=\frac{10^{-14}\sqrt p}{K^{3/2}\ln n}.
$$
The [packing and singular space argument](counts.md#which-frequencies-require-matching) is unchanged. The two deletions cost $O(K^4/p)$ and $O(K^4(\ln n)^3/p)$ positions. Both are $o(np)$ because $K^4\le n^{2\zeta-4\epsilon}$. Also $2\beta\sqrt L+n^{-4}<\eta$. We again have (2).

## Typical scores and upper sets

For $v\in V$ let $w(v)$ clip its entries to $[-1,1]$. For $u\ge1$ take the set of positions with $|v_i|>u$, decorated by the sign of $v_i$. Write $D_i=1-X_i$ for positive decoration, $D_i=X_i$ for negative. Put $J=10^4 K\ln n$ and $s=J/p$.

We can take a reference $X$ simultaneously on the whole list, then a feasible $Y$ for any chosen system and table, such that in that system

1. $\langle w(v),X_I-Y_I\rangle\le np$ for every $v$,
2. on every such decorated set of size at least $s$, at least a fraction $p/4$ have $D_i=1$.

In fact these properties of $X$ hold with probability $1-o(1)$. For the first, round the clipped scores to a grid of mesh $1/n$. Comparing the coordinates of $v$ with that grid uses at most $3n^2$ affine cuts in dimension at most $K$. There are at most $(3n^2+1)^{2(K+1)}$ patterns including equalities. To see this, choose at most $K$ independent tight equations defining the affine space of all tight equations, then use the [strict arrangement bound](adaptive.md#counting-reply-tables) there. For the second, use $2n$ affine cuts on $(v,u)$ in dimension at most $K+1$ and allow the same pattern bound.

For every fixed rounded score, independent bit tails give deviation at most $np/8$ from its mean for $X$ except with probability $\exp(-\Omega(np^2))$. For $Y$ use the [two parts](counts.md#a-reference-experiment) separately. In each, greedily color the graph of overlapping dependencies using polylogarithmically many colors. Each class consists of jointly independent bits. Taking a union bound for deviations of $np/8$ divided by the total number of classes costs probability at most $\exp(-\Omega(np^2/\operatorname{polylog}n))$.

Since $np^2=n^{2\zeta}/256$, these bounds absorb all the score patterns and the system list. Unrounding costs at most two, the difference in means at most $np/2$. Also the formal draw $Y$ is feasible with probability tending to one on each table. For the second property each mismatch probability is at least $p/2$ independently on any fixed decorated set, so the lower tail costs at most $\exp(-ps/16)=\exp(-J/16)$. This likewise absorbs all patterns and systems.

## A fractional choice with small total change

Put $a=p/16$. We claim there is $b\in[a,1-a]^I$ with
$$
         P_V b=P_V X_I,\qquad \sum_{i\in I}|b_i-Y_i|\le 3np .       \tag{3}
$$
By finite-dimensional separation it suffices to bound
$$
  \min_{b\in[a,1-a]^I}
       \sum_{i\in I}\big(|b_i-Y_i|+v_i(X_i-b_i)\big)\le3np
                                     \qquad (v\in V).               \tag{4}
$$
Indeed the image $(P_V(X_I-b),\|b-Y_I\|_1)$ is compact and convex since $Y_I$ is Boolean. If disjoint from $\{0\}\times(-\infty,3np]$ there is a strict separating linear form. Its last coefficient can be taken positive, perturbing upward a little if zero, then scaled to one.

For $|v_i|\le1$ take the allowed endpoint closest to $Y_i$, for $v_i>1$ take $1-a$, and for $v_i<-1$ take $a$. The resulting expression is at most
$$
 2an+\langle w(v),X_I-Y_I\rangle+
              \sum_i (|v_i|-1)_+(a-D_i).
$$
For example at positive $v_i>1$ the cost at $v_i=1$ is at most $X_i-Y_i+2a$, and further increase has slope $a-D_i$. Negating the score and complementing both bits gives the negative case.

Put $M_v=\|v\|_\infty$. Integrate the second typicality property over $u\ge1$. For each level the sum of $a-D_i$ on the upper set is at most minus $a$ times its size plus $2as$, using the trivial bound on small sets. Thus the last sum above is at most
$$
               -a\sum_i(|v_i|-1)_+ +2as M_v .                     \tag{5}
$$
If $M_v\le np/J$, the positive term is at most $np/8$. Otherwise the projection bound gives $\|v\|^2\ge M_v^2/(4\beta^2)$. Here $(np/J)^2/\beta^2\gg n$ with ratio tending to infinity, so
$$
   \sum_i(|v_i|-1)_+
      \ge (\|v\|^2-4n)/(2M_v)
      \ge M_v/(16\beta^2)\ge 2sM_v
$$
eventually. The first inequality uses just coordinates above two in absolute value. This makes (5) nonpositive, proving (4) in either case.

## Rounding at unequal probabilities

Use (3) as the bit means in the [integer matching proof](counts.md#hitting-the-exact-integer-target). The expected error count on $I$ is at most $3np$. More than $8np$ errors there costs probability $\exp(-\Omega(np))$. With the discarded sites the total still fits $16np$.

Put $J_v=\sum_i b_i(1-b_i)v_i^2$ for the reduced frequency $v$ on $I$. The characteristic function has modulus at most $\exp(-8J_v)$. Frequencies with $J_v>K$ cost at most $\exp(-8K)$, and otherwise $\|v\|^2\le32K/p<L$. In this last case the same linear phase bound applies. The centered phase error costs at most
$$
       100\sum_i b_i(1-b_i)|v_i|^3\le100\eta K .
$$
The small box around zero and the final positive probability argument apply as before since $K=o(np)$.

The conversion of a real comparison to a bounded integer system still uses the same independent reference bits, with both probabilities at least $p/2$. It marks $O(q(q+\ln n)/p)=o(np)$ bits on any path of $q<n^\alpha$ queries when $\alpha<\zeta/4$. The bounds on $K$ and the adversary deleting a trial now give the claims.

For a simple boundary to this approach, two fixed thresholds can separate the possible counts if on one side the count is always exactly $n/2$ and on the other always at distance $\sqrt n/2$ from it, with fewer than $\sqrt n/4$ edits. The [example below](#a-boundary-for-the-probabilistic-assumptions) gives such laws with common means and bounded covariance.

## A boundary for the probabilistic assumptions

Take $n$ an even square. On one side use a uniform subset of size $n/2$. On the other use a fair choice between uniform subsets of sizes $n/2\pm\sqrt n/2$. The bits are membership indicators. Both mean vectors equal $\mathbf1/2$. In the all-ones direction the covariance eigenvalues are respectively zero and $1/4$, by the variance of the count. The remaining eigenvalues are equal on each side by symmetry and are bounded by $n/(4(n-1))$ by trace.

Both laws have the bounded-score concentration used above. For scores in $[-1,1]$ and a fixed subset size, expose a uniform permutation one image at a time and use its initial segment. The conditional mean of the sum changes by at most two per step by coupling the remaining permutations by a transposition. The bounded-increment tail bound applies. The change of size shifts the conditional mean from the overall mean by at most $\sqrt n/2$. This suffices for the deviations $np/8$ used above at every fixed $\zeta>0$.

One can take the legal words in this illustration to be precisely the two respective supports before noise. The thresholds at $n/2\pm\sqrt n/4$ distinguish these supports even after the stated edits. This example shows why a further reduction below a square root of errors would need more information about legal replies. It makes no assertion that these abstract supports arise as physical flag sets.
