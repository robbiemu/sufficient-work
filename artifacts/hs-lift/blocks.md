# Combining small blocks and long cycles

Use the [same initial call, $H,K,U,\lambda,\gamma$](whole.md) and $a^2=s_0/(MW_N)$. Either of the following conditions suffices for a complete common reply with **no errors**. The unused coordinates can have arbitrary correlations consistent with the conditions.

## Many small almost invariant blocks

Take disjoint nonempty sets $G$ of row labels with total size $pd$ and maximum size $m$. Write $P_G$ for coordinate projection and sum the squared leakage over **all** these blocks,
$$
          b=\sum_G\|(I-P_G)U P_G\|_F^2 .
$$
It suffices that
$$
         a^2\lambda=o(p),\qquad m^2\lambda=o(pd),\qquad
                         b=o(\gamma p^2d/m).
$$

For each $G$ independently choose a uniform column $j_G$ among all $d$ inputs. Form a rectangular matrix $B$ with one column $\sqrt{d/p}\,P_G H e_{j_G}$ per block. On $G$ choose diagonal signs $D$ so that $D K e_{j_G}$ agrees with $H e_{j_G}$ there. Take the other signs arbitrarily. This uses the equal entry magnitudes of the two tables. Column $G$ of $(I-DU)B$ is exactly
$$
                \sqrt{d/p}\,D(P_G U-U P_G)H e_{j_G}.
$$
Thus $\mathbb E\|(I-DU)B\|_F^2=2b/p$, since the two off-diagonal rectangles of an orthogonal matrix across a cut have equal squared Frobenius norm.

We have $\operatorname{tr}BB^\top=d$, $\|B\|^2=m/p$ in operator norm and all diagonal entries of $BB^\top$ at most $1/p$. For each $i$, $\|B^\top H e_i\|^2$ is a sum of independent terms bounded by $m^2/(pd)$, with respective means $|G|/(pd)$ by orthogonality. These means sum to one. Bernstein's inequality gives an upper tail above $1.05$ of at most $\exp(-\Omega(pd/m^2))$. Thus one choice has every such variance at most $1.05$ and $\|(I-DU)B\|_F^2\le4b/p$ by a union bound and Markov's inequality, also when $b=0$.

In the coefficient space let $P$ project off all right singular vectors of $(I-DU)B$ with singular value above $\sqrt{\gamma/p}$. The covariance $X=BPB^\top$ loses trace at most $(m/p)(4b/\gamma)=o(d)$. The two diagonal bounds persist and $\|(I-DU)BP\|\le\sqrt{\gamma/p}$.

## An almost invariant part with few short cycles

Let $J$ be the coordinate inclusion of a set of $n=pd$ rows with $a^2\lambda+\gamma^3=o(p)$. Suppose there is an $n\times n$ orthogonal matrix $A$ satisfying
$$
                    \|UJ-JA\|_F^2=o(\gamma^3 n)
$$
and the [short-cycle bound](cycles.md) $\Theta=o(p\gamma^9)$ on those $n$ vertices, with the original $L,\gamma$ and the average taken over $n$. The deleted-set variant works with $\rho^2+\text{fraction deleted}=o(p\gamma^9)$ as well. In particular $A$ can be the exact restriction to an invariant set.

Apply the covariance proof on those vertices, using $A$ in place of $U$ and $n$ for the normalized matrix norm. In place of the flat basis use $c_i=J^\top H e_i/\sqrt p$, for $1\le i\le d$. These unit vectors have entries of magnitude $1/\sqrt n$ and $d^{-1}\sum_i c_i c_i^\top=I_n/n$. Thus
$$
  d^{-1}\sum_i |c_i^\top Z c_i|^2
                     \le d^{-1}\sum_i\|Zc_i\|^2=\|Z\|_F^2/n.
$$
For a top-degree coefficient on $S$ the first bound gains the factor $|S|/n$ by row support. The mean square errors from one are therefore $O((\Theta+1/n)/\gamma^8+\gamma^4)=o(p\gamma)$, choosing signs as before. Here $1/p$ and $1/\gamma$ are at most polylogarithmic. Thus there are only $o(\gamma n)$ exceptions even among the $d$ vectors. After removing their directions and the standard-basis exceptions the resulting covariance $X_0$ has trace $(1+o(1))n$, norm at most $2/\gamma$, standard and $c_i$ variances at most $1.05$, and $\|(I-D_0 A)X_0^{1/2}\|\le2\sqrt\gamma$.

Extend the signs so $DJ=JD_0$ and put $B=JX_0^{1/2}/\sqrt p$. Now $BB^\top$ has trace $(1+o(1))d$, standard variances at most $1.05/p$ and $H$-basis variances at most $1.05$. The additional residual $D(UJ-JA)X_0^{1/2}/\sqrt p$ has squared Frobenius norm $o(\gamma^2 n/p)$. Projecting off its right singular vectors above $\sqrt{\gamma/p}$ costs $o(\gamma n)$ dimensions and hence $o(d)$ trace because $\|B\|^2\le2/(\gamma p)$. With this coefficient projection $P$ one has $\|(I-DU)BP\|\le3\sqrt{\gamma/p}$.

## The common word

In both cases draw $y=BPg$ with $g$ standard Gaussian. The covariance has trace $(1+o(1))d$ and operator norm $o(d)$. As in the [full draw](whole.md#a-covariance-with-bounded-peaks), with probability tending to one
$$
 \|y\|^2\ge0.9d,\quad \|H^\top y\|_\infty\le1.6\sqrt\lambda,\quad
 \|y\|_\infty\le1.7\sqrt{\lambda/p},\quad
 \|(I-DU)y\|_\infty\le6\sqrt{\gamma\lambda/p}.
$$
Use the [same packet vector and rule](whole.md#from-the-draw-to-all-physical-bits). The input, residual register and length have their previous bounds. Both test peaks are $O(a\sqrt{\lambda/p})=o(1)$ and their magnitude differences are $O(a\tau/\sqrt p)=o(\tau)$. This verifies the entire reply.

For example, a direct sum of transpositions and one long cycle can have both large $\Gamma$ and large $\Theta$. Each transposition is a block of size two with zero leakage. If the short blocks cover at least half the coordinates, the first proof applies. If the long cycle covers at least half, its restriction satisfies the second condition. The same split works for a union of invariant blocks of polylogarithmic size and a complementary invariant part satisfying the short-cycle condition. For a signed permutation alone, an even simpler choice is to give every component of $Hv$ the same magnitude with independent signs, since $Kv$ just permutes and signs those entries.
