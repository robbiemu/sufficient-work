# Passing and failing masks can have exactly the same low moments

Fix a raw sign Hadamard $A$ of order $d$ and one flat input. For some absolute $c>0$ and every sufficiently large $d$ there are **two** probability laws on sign masks. Both are exactly $\lfloor c\ln d\rfloor$-wise independent. One passes the sharp [HS test](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) with probability one. The other fails with probability one.

The statement also holds for fixed $C\ge1$ and $\delta>0$, $1\le m\le d^C$, when every nonzero bank vector normalized to unit norm has peak at most $d^{-\delta}$ and there is at least one such vector. The constant may depend on $C,\delta$. We use the raw test with $T=\sqrt{2\ln(4md)}$ and write $u_i$ for each normalized nonzero vector. Zero inputs impose no condition.

In contrast, **every** $2\lfloor\ln(4md)\rfloor$-wise independent law puts positive mass on successful masks by the [moment bound](seed.md#one-bit-about-many-correlations). Thus the order of independence ensuring a possible success under *every* such law is $\Theta(\log d)$ in this regime. This says nothing adverse about some specially chosen law of lower independence.

Equivalently, fix a candidate mask and move the random signs to the columns of the supplied matrix. There are genuine completing tables on both sides with identical expectations of **every** polynomial in the labelled entries through this degree. In particular no single threshold of such a polynomial always decides if that mask passes. The claim concerns joint moments and a single threshold. It does not limit the degree of the polynomials in a long adaptive decision tree. Observing the individual entries of one row already recovers the column signs of a known template.

## How to plant a peak with little effect on a polynomial

Use uniform cube norms. Fix a normalized input $u$. Choose a uniform signed row $a$ of $A$ and absorb the signs of $u$ into the columns, with arbitrary choices at zero. Start from independent uniform signs $X$. At position $j$ independently replace $X_j$ by $a_j$ with probability $\alpha_j$, where $0\le\alpha_j\le2T|u_j|$. Call the result $Y$. The unconditional density relative to uniform is
$$
                  L(y)=\mathbb E_a\prod_j(1+\alpha_j a_j y_j).
$$
For $k=\lfloor c\ln d\rfloor$ with $c$ sufficiently small, the norm $\rho$ of its Fourier coefficients at degrees 1 through $2k$ satisfies
$$
      \rho^2\le d^{-2\delta}\sum_{s=2}^{2k}(4T^2)^s/s! .             \tag{1}
$$
Odd degrees vanish. At even order $s$, the squared norm is a sum over $s$-sets of $(\mathbb E_a\prod_{j\in S}a_j)^2\prod_{j\in S}\alpha_j^2$. For independent signed rows $a,a'$ extend to all ordered tuples including repetitions and divide by $s!$. Each additional term is nonnegative after averaging. This gives the bound
$$
   \frac{(4T^2)^s}{s!}
       \mathbb E\left(\sum_j u_j^2 a_j a'_j\right)^s
    \le \frac{(4T^2)^s}{s!}\sum_j u_j^4 ,
$$
by the unit bound on the inner sum and orthogonality of columns for its second moment. This is the only use of the Hadamard identity.

Choose $c$ so that $\rho\le d^{-3\delta/4}$ and $3^k\le d^{\delta/16}$. This is possible since $4T^2=O_C(\ln d)$ and the sum in (1) is at most $2k(e\,4T^2/(2k))^{2k}$ for small $c$, with exponent in base $d$ tending to zero as $c\downarrow0$.

For every real multilinear polynomial $P$ of degree at most $k$ we have
$$
             \mathbb E|P(Y)-P(X)|=o(\|P\|_1)                         \tag{2}
$$
uniformly over nonzero $P$. Normalize $\|P\|_2=1$, and denote its Walsh coefficients by $p_S$. The elementary cube inequality $\|P\|_4^2\le 3^k\|P\|_2^2$ follows by induction. For $P=B+X_d D$, expand the fourth power and use Cauchy–Schwarz to get $\|P\|_4^2\le\|B\|_4^2+3\|D\|_4^2$. Apply the induction at degrees $k,k-1$ and use orthogonality, with constants immediate. Interpolation gives $\|P\|_1\ge3^{-k}$. By (1) and Cauchy–Schwarz on the coefficients of $P^2$,
$$
                |\mathbb E P(Y)^2-1|\le \rho 3^k .
$$

In $\mathbb E P(X)P(Y)$ only the coefficients indexed by $U\subseteq S$ can pair, with $U$ indexing the $X$ factor. The diagonal contributes at least $1-k\max_j\alpha_j$. The remaining sum is
$$
       \sum_{U\subsetneq S}p_U p_S
             \prod_{j\in U}(1-\alpha_j)\ \widehat L(S\setminus U).
$$
Its absolute value is at most $2^{k/2}\rho$. Indeed in Cauchy–Schwarz the sum of $p_S^2$ counts each $S$ at most $2^k$ times. The sum of $p_U^2\widehat L(S\setminus U)^2$ is at most $\rho^2$. Consequently
$$
     \mathbb E(P(Y)-P(X))^2
       \le \rho(3^k+2^{1+k/2})+2k\max_j\alpha_j=o(d^{-\delta/2}),
$$
proving (2). The same expectation comparison holds for either positive or negative part by the Lipschitz inequality.

## Each set supports exact independence

Take any nonzero $P$ as above with uniform mean zero. Its positive and negative parts each have uniform mean $\|P\|_1/2$. We show that each part is positive somewhere **among successes and also among failures**.

**Successes.** For a single input take $\alpha_j=\tanh(T|u_j|)$. For a particular signed row $a$, the conditional density equals
$$
    L_a(y)=\exp(T\sum_j a_j |u_j| y_j)/\prod_j\cosh(T|u_j|).
$$
On violation in this orientation it exceeds $\exp(T^2/2)=4md$, since $\cosh v\le e^{v^2/2}$. Thus for $P_+=\max(P,0)$, summing both orientations over rows and all nonzero inputs gives
$$
 \mathbb E[P_+(X)1_{\rm fail}(X)]
 \le \frac1{2m}\sum_{i:\,x_i\ne0}\mathbb E P_+(Y_i)
 \le \tfrac12\mathbb E P_+(X)+o(\|P\|_1),
$$
where each $Y_i$ uses that input and a uniform signed row. Some positive value therefore remains among successes. Repeat for $-P$.

**Failures.** For just one input take $\alpha_j=2T|u_j|$, at most one for large $d$. The chosen signed row response on $Y$ has conditional mean $2T$. The independent sign tail bound gives success probability at most $e^{-T^2/2}=1/(4md)$. For $\|P\|_2=1$, Cauchy–Schwarz gives
$$
      \mathbb E[P_+(Y)1_{\rm pass}(Y)]
          \le\sqrt{(1+\rho 3^k)/(4md)}=o(\|P\|_1)
$$
since necessarily $\delta\le1/2$. Yet $\mathbb E P_+(Y)=(1/2+o(1))\|P\|_1$ by (2). Repeat for $-P$.

For either subset of masks, form the vectors of all nonempty Walsh characters through degree $k$. If their convex hull excluded zero, the closest point to zero would give by inner product a strictly positive linear functional on the subset. This would contradict the preceding sign-change property. Thus the convex hull contains zero. Use its coefficients as probabilities. All desired moments vanish exactly, equivalently each marginal on at most $k$ coordinates is uniform by Fourier inversion.

## Example and boundary

At order eight take the uniform law on the sixteen signed Walsh rows. It has uniform three-coordinate marginals by sign reversal and orthogonality. Every mask has raw peak eight on the all-ones input. Every mask outside this set has peak at most six. Since $6<\sqrt{16\ln32}<8$, the uniform law on the complement always passes and has the same three-coordinate marginals by subtraction. Four coordinates can distinguish the laws in expectation. On labels $0,1,2,3$ the product always equals one on the signed rows.

On a single coordinate input every mask passes, so a restriction on the bank is essential. The proof is existential. It supplies no economical sampling or search algorithm. These are moments of masks, or equivalently of column signs for a fixed proposed mask. The [moments of a noisy packet reply](cubic.md) are different objects.
