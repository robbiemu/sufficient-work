# Why a constant load must fail

Use [the ratio graph](ratio-levels.md) on the positive list $A_t$ at a prime $p>3$, $p\equiv3\bmod4$. Here $t$ is the **restored moment**, so the corresponding elliptic trace is $-t$. Logs are natural. Put $\gamma$ equal to Euler's constant.

For **every** sufficiently large such prime, at least $p^{1/2-o(1)}$ distinct nonzero levels have
$$
        |A_t|\ \ge\ (e^\gamma/\pi-o(1))\sqrt p\,\log\log p.      \tag{1}
$$
Thus the largest [first list](../decoder.md#a-uniform-bound-on-the-first-lists) $L$ is at least $(3 e^\gamma/\pi-o(1))\sqrt p\,\log\log p$. If at all these levels a capacity $D$ suffices to assign all but $R=o(p)$ edges per level, then
$$
        D\ \ge\ \left(\frac{2e^{2\gamma}}{3\pi^2}-o(1)\right)
                       (\log\log p)^2.                         \tag{2}
$$
This includes both residual budgets in the sufficient test. Any unbounded subsequence of Mersenne primes would obey the same bounds. These are lower bounds on the sizes and assignments used by a particular argument. They give no lower bound on the number of rows, on simultaneous branching after another anchor, or on optimal decoding time. Polylogarithmic capacity remains possible.

## The exact level sizes

Write $H(d)$ for the sum of ordinary class numbers over orders containing the order of negative discriminant $d$. Then
$$
  |A_t|=H(t^2/4-p)\qquad
  (|t|<2\sqrt p,\quad p+1+t\equiv0\bmod8),                       \tag{3}
$$
with zero outside that range. In this formula $d=t^2/4-p\equiv1\bmod8$, so it and all its overorders avoid the exceptional units at $-3,-4$.

Indeed $A_t$ consists of $x$ with $\chi(x)=\chi(x-1)=1$ and $8 I(x)+7-p=t$. By [the diagonal calculation](../joint-search/arithmetic.md#the-parameters-of-the-curves), $y^2=X(X-1)(X-x)$ has $p+1+t$ points. This proves necessity by Hasse and the lookup formula.

Conversely start with a curve of this order and full rational two-torsion. In a monic cubic model with roots in the field, its root tournament must be transitive. To see this, normalize any square-directed pair of roots to $0,1$ by a square-affine change. The cyclic correction in the diagonal calculation would give an order congruent to four modulo eight. In transitive order send the first two roots to $0,1$. This gives exactly one parameter in $A_t$ per isomorphism class over the field. Indeed isomorphisms preserving the origin between such models act on the roots by a square-affine change and preserve their order. Normalizing each of the three square-directed pairs in turn gives three parameters in the same first list, with sign pairs $(+,+),(+,-),(-,-)$. Each is recoverable by sorting the roots, so different classes give disjoint triples. This proves the factor three in the bound for $L$.

For $t\ne0$, apply [Schoof's count as stated by McCarthy and Papanikolas, Theorem 2.3](https://dermotmccarthymath.github.io/publications/siegel.pdf#page=5), with $s=-t$, $n=2$. We have $p\nmid s$, $s^2<4p$, $2\mid p-1$, $4\mid p+1-s$. For $t=0$ the congruence forces $p\equiv7\bmod8$. There are $3h(-p)$ supersingular Legendre parameters over this prime field by [Auer and Top, Proposition 3.2](https://pure.rug.nl/ws/portalfiles/portal/14410242/2002JNumberThAuer.pdf#page=7). Supersingularity here is equivalent to trace zero. All are transitive by the same correction, so exactly a third are in $A_0$. This proves (3).

## Producing many large levels in each field

Put $t=-2u$ and $d=u^2-p=f^2 d_0$ with $d_0$ fundamental and $f>0$. Write $\chi_0$ for the primitive quadratic character of $d_0$ and $\chi_d$ for the possibly imprimitive Kronecker symbol of $d$. By the [Dirichlet class number formula](https://www.math.tau.ac.il/~rudnick/courses/analytic%20number%20theory%202022/Lecture_10%3AThe_class_number_one_problem.pdf#page=5) and [the order formula, Lemma 2.2](https://dermotmccarthymath.github.io/publications/siegel.pdf#page=5), summing $h(g^2d_0)$ over $g\mid f$ gives
$$
  \frac{\pi H(d)}{\sqrt{|d|}}
   = L(1,\chi_0)
     \prod_{\ell^e\parallel f}
     \left(1+\frac{1-\chi_0(\ell)}{\ell-1}(1-\ell^{-e})\right).   \tag{4}
$$
Every factor following the $L$-value is at least one.

Take $y=\log p/(\log\log p)^2$ and $Y=(\log p)^{80}$. Prescribe one progression of positive $u\le\sqrt p/\log p$ on which $\chi_0(\ell)=1$ at every prime $\ell\le y$.

* At two require $2u\equiv p+1\bmod8$, so $d_0\equiv d\equiv1\bmod8$.
* At odd $\ell\ge5$ choose $a\ne0$ with $a^2\ne p\bmod\ell$ and put $u=(a+p/a)/2\bmod\ell$. Then $u^2-p$ is the nonzero square $((a-p/a)/2)^2$.
* If $p\equiv2\bmod3$, take $u=0\bmod3$. If $p\equiv1\bmod3$, lift a unit root to $u^2=p+9\bmod27$. Then $3$ divides $f$ exactly once and $d/9\equiv1\bmod3$. This is why we prescribe the **primitive** symbol.

The Chinese remainder modulus is at most $\exp(O(y\log y))=p^{o(1)}$, leaving $M=p^{1/2-o(1)}$ consecutive terms of that progression. A single fundamental discriminant occurs at most twelve times. Indeed $u+f\sqrt{d_0}$ is an algebraic integer of norm $p$, yielding one of at most two prime ideals of norm $p$, with at most six unit multiples of each generator.

Apply [Granville and Soundararajan, Proposition 2.2](https://dms.umontreal.ca/~andrew/PDF/L1chi2002.pdf#page=7) with $Q=p$, $A=8$ and cutoff $Y\le p/2$ for large $p$. The conductors $|d_0|$ are at most $p$, and at most $p^{1/4}$ primitive characters are exceptional. Hence for all but $o(M)$ choices,
$$
 L(1,\chi_0)=(1+o(1))\prod_{\ell\le Y}(1-\chi_0(\ell)/\ell)^{-1},
$$
since the relative error is $O(\log p/Y^{1/32})$. Keep the primitive factors through $y$. For $y<\ell\le Y$ we may replace $\chi_0$ by $\chi_d$ for a **lower bound on (4)**. At $\ell\mid f$ the order factor in (4) is at least $1+(1-\chi_0(\ell))/\ell$, enough to compensate even for $\chi_0(\ell)=-1$.

Over the $M$ terms, the mean square of $\sum_{y<\ell\le Y}\chi_d(\ell)/\ell$ is at most
$$
 \sum_{\ell>y}\ell^{-2}+\left(\sum_{\ell>y}\ell^{-2}\right)^2
                +O(Y^2/M)=o(1).
$$
Indeed the progression is invertible in its step at these primes. The complete mean of the symbol of $u^2-p$ is $-1/\ell$ by counting $(u-v)(u+v)=p$ modulo $\ell$. Two distinct primes have product mean by the Chinese remainder theorem. Each off-diagonal incomplete average costs $O(\ell\ell'/M)$ before weighting. The diagonal uses the bound one.

Thus the logarithm of this middle product is $o(1)$ for all but $o(M)$ terms, using the second moment with a threshold tending slowly to zero and the summable quadratic errors. The remaining short product is $(e^\gamma+o(1))\log y$ by [Mertens' third theorem](https://users.renyi.hu/~magap/classes/ceu/19_fall_analytic_number_theory/classical_analytic_number_theory.pdf#page=11). Now $\log y\sim\log\log p$ and $\sqrt{|d|}\sim\sqrt p$ uniformly, proving (1).

Each level has $\binom{|A_t|}2$ edges and at most $3(p-3)/4$ vertices since each ratio takes values in the positive pair intersection, of size $(p-3)/4$. Hence $\binom{|A_t|}2\le3D(p-3)/4+R$, proving (2).

## A finite example

At $p=524287$, $t=232$ gives $d=-510831$. For instance $x=9$ has $I(x)=65564$ and the curve has 524520 points. Here $d=9(-56759)$ with primitive symbol $+1$ at three. There are 768 primitive and 384 imprimitive reduced forms, giving 1152 parameters. In contrast $t=0$ has 255. The two levels at $\pm232$ are exactly where capacity one fails in [this field's census](assignments.md). Run [classes.py](classes.py) to compare reduced forms with direct column counts in 88 prime fields through 1031. Passing the detailed matching output additionally checks every positive level in the seven fields of the detailed replay.
