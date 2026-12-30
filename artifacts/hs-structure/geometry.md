# Integral row sums can pass saturation and congruence tests together

Fix a raw sign Hadamard $A$ of order $d$. The fixed-reference question in §2 of the supplied assessment *A structural decision for unrestricted HS* asks how many signs of $A$ force $A\mathbf1$ among **actual sign Hadamards**. The [amplification argument](../h-geometry/amplification.md) explains why a super-near-linear lower bound for the product would matter for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

There is a natural test using a positive semidefinite matrix $W$. Observe the cells with $A_{ij}(WA)_{ij}>0$. If $B$ agrees there, $|B_{ij}|\le1$ and $\|B\|_{\rm op}\le\sqrt d$, then
$$
 0\ge \langle WA,A-B\rangle
 =\tfrac12\|W^{1/2}(A-B)\|_F^2+\tfrac12\langle W,dI-BB^\top\rangle
 \ge0.
$$
Thus $B^\top$ agrees with $A^\top$ on the range of $W$. If the range contains $A\mathbf1$, equality in the operator norm also gives $B\mathbf1=A\mathbf1$. The [joint Gram lower bound](../kh-sprint-2026-12-19/h1/joint_gram.md) already obstructs this test, even iterated with newly forced linear identities. Its means are contractions at this scale. But asking that a proposed output be **integral with its exact energy** puts it on the boundary of the operator ball. A violating mean in that earlier argument need not do this.

## Result and limits

For every sufficiently large $d=4^b$ there is a sign Hadamard $A$ with **no zero row or column sum** for which the following holds. Give away the exact column sums $c=A^\top\mathbf1$ and the row sums modulo $m=2^{\lfloor(\log_2 d)/16\rfloor}$. For any set of at most
$$
             c_0 d^{25/24}/(\ln d)^{1/6}
$$
observations of $A$, for a sufficiently small absolute $c_0>0$, a different integral row-sum proposal $s$ survives both tests below. It agrees with the given residues, has squared norm $d^2$, has the correct total, and differs from $A\mathbf1$ on only $2t$ rows, where $t=2^{\lceil3(\log_2 d)/8\rceil}$. All its entries are $O(\sqrt{d\ln d})$.

In both tests require agreement on all observations and impose the four equations
$$
       B\mathbf1=s,\qquad B^\top s=d\mathbf1,\qquad
       B^\top\mathbf1=c,\qquad Bc=d\mathbf1.                     \tag{1}
$$

* There is a degree-four sum-of-squares pseudoexpectation satisfying (1), both Gram identities and all sign squares. All equations hold with every polynomial multiplier within the degree budget. In particular the means give a contraction at scale $\sqrt d$ satisfying (1).
* There is a single **odd integer matrix** satisfying (1) and every Gram equation against a row or column with at least half its entries observed. In particular it satisfies all the individual Gram equations that become linear on substituting the observations. It even agrees with $A$ entrywise modulo $m$, so the remaining Gram and sign equations hold modulo $m$.

One can search exhaustively over integral outputs and apply both tests to each. They agree on the same false output. They have **separate witnesses** for the unknown cells. The integer witness can have large entries, and the pseudoexpectation need not be a distribution on sign matrices. The statement is uniform over observation sets, including the set on an adaptive path at $A$. It does not give a lower bound for the integral hitting problem or resolve HS. In particular, a proof using further joint restrictions on the two witnesses could escape it.

## Choosing a spread with two rank properties

Use the [partial spread construction and fourth moment estimate](../kh-sprint-2026-12-19/h1/spread.md) with $q=2^b$, $d=q^2$, on $G=\mathbb F_q^2$. The symmetric table $F_{xy}=f(x+y)$ has $f(0)=1$, constant sign on each punctured line and exactly $q/2$ negative lines. Thus $F\mathbf1=q\mathbf1$. With $H=F/\sqrt d$ and $n=\lfloor c_1d^{1/4}/\ln d\rfloor$ for small absolute $c_1$, we can require
$$
    \|H_{S,J}\|_{\rm op}\le2(|S|/d)^{1/4}\qquad(|J|\le n).        \tag{2}
$$
We need two other facts about this same table.

**Few residues.** As $\sigma$ runs over sign vectors, $F\sigma\bmod 4tm$ has $\exp(o(d))$ possibilities. To see this put $k=\log_2(4tm)$. As a function of the binary coordinates of $x,y$, $F_{xy}$ is a polynomial of total degree at most $b+k$ modulo $2^k$. Indeed each line indicator on $x+y$ is a product of $b$ complements of binary linear forms. The multilinear integer expansion of a parity has degree-$j$ coefficients divisible by $2^{j-1}$ for $j\ge1$, by expanding the product of one minus twice each bit. Terms of degree above $b+k$ in the product vanish modulo $2^k$. Use $f=\sum_L a_L1_L$ with $a_L$ the line signs and $\sum a_L=1$.

Every monomial has degree at most $(b+k)/2$ on at least one side. Group terms by that side's monomial to write the table modulo $2^k$ as a sum of at most $2\sum_{j\le(b+k)/2}\binom{2b}j$ outer products. Since $k\le7(\log_2 d)/16+3$, a binomial tail bounds this count by $d^{1-\epsilon}$ for some fixed $\epsilon>0$. Each outer product needs just one residue to describe its contribution to the output.

**Many independent parity constraints.** We can require simultaneously that the negative-entry matrix $N=(\mathbf1\mathbf1^\top-F)/2$ have binary rank at least $\Omega(d^{3/4}/\log d)$. Here are details to ensure compatibility with (2).

Choose the negative-line flags $\xi_a$, $a\in\mathbb F_q\cup\{\infty\}$, independently fair before requiring the sign total. Over $\mathbb F_q$ use the matrix $\sum_a\xi_a1_{L_a}(x+y)$, equal to $N$ after balancing since $q/2$ is even. Binary rank equals rank over this extension. With row coordinates $(x,y)$ and column coordinates $(u,v)$ the finite-line indicators are
$$
             1+(x+u+a(y+v))^{q-1}.
$$
The last line uses $1+(y+v)^{q-1}$. Evaluation in each variable at the $q$ field elements is invertible on degree below $q$, so we can work on the coefficient matrix in the row and column monomials. Expand the power as a product of the $2^j$ powers, $0\le j<b$. Each bit is used on exactly one of the four variables. For each nonempty proper subset $S$ of bits assigned to row variables, columns use its complement. These are disjoint blocks. With
$$
           v_S(a)=(a^{\sum_{j\in T}2^j})_{T\subseteq S}
$$
the block is $\sum_{a\in\mathbb F_q}\xi_a v_S(a)v_{S^c}(a)^\top$ plus the last-line term. The constant monomial does not enter these blocks.

Take $|S|=\lfloor b/2\rfloor$ and $r=2^{|S|-2}$. We can choose $r$ finite labels giving independent vectors on both sides. Indeed the vectors on side $S$ span by the polynomial root bound. Translating all labels by a field element acts by an invertible triangular map on the vectors, by expansion of the powers. Averaging a translated basis shows that a dimension-$j$ space contains at most a fraction $j/2^{|S|}$ of the labels, and likewise on the other side. Greedy choice works. Condition on all other flags. Complementing these $r$ flags changes the block by a matrix of rank $r$, so its expected rank is at least $r/2$. Each flag changes rank by at most one. The probability of rank below $r/4$ is at most $\exp(-r/8)$ by bounded differences. Sum this over the middle subsets $S$. The [spread proof](../kh-sprint-2026-12-19/h1/spread.md#a-sign-table-with-small-four-column-sums) loses at most $d^{-4}$ probability for the four-column estimates, while balancing has probability at least $1/(q+2)$. Some balanced choice meets all requirements. Summing the middle block ranks proves the claim.

## Changing the output by an integral reflection

Take $A=\operatorname{diag}(\tau) F\operatorname{diag}(\sigma)$ for sign vectors $\tau,\sigma$. Work in the coordinates of $F$, putting $g=F\sigma$ and $z=F^\top\tau$. Choose $\tau$ with an odd number of minuses and $\|z\|_\infty=O(\sqrt{d\ln d})$ by the sign tail bound. Draw $\sigma$ independently fair. We can require an odd number of minuses, $\|g\|_\infty=O(\sqrt{d\ln d})$ and $|\sigma^\top z|=O(d\sqrt{\ln d})$, with probability bounded away from zero. Then every entry of $g,z$ is $2\bmod4$. We show that the further properties needed hold with probability tending to one.

Use the [asymmetric strips](../kh-sprint-2026-12-19/h1/joint_gram.md#asymmetric-strips) with
$$
      l=n^{5/6},\quad h=\delta d n^{-5/6},\quad
      a=\delta d n^{-2/3},\qquad \#\text{observations}\le\delta d n^{1/6}.
$$
Here $\delta>0$ is a sufficiently small absolute constant. Let $R,C$ be the rows with more than $l$ and columns with more than $h$ observations respectively. Thus $|R|\le a$, $|C|\le n$. Also let $C_*$ be the columns with more than $d^{11/16}$ observations. For large $d$ this includes $C$ and $|C_*|\le d^{17/48}=o(t)$.

There is a vector $w$, the difference of indicators of two disjoint $t$-sets outside $R$, with
$$
        w^\top F_{:,C_*}=0,\qquad w^\top\tau=0,\qquad
        w^\top g\equiv0\bmod 4tm,\qquad w^\top g\ne0.            \tag{3}
$$
First impose just the first three conditions for a fixed residue vector of $g$. In $\mathbb R^{R^c}$ the real span of all such vectors has codimension $O(t)$. Indeed take a coordinate set of size $p$ on which the orthogonal complement projects surjectively, where $p$ is this codimension. No nonzero such vector is supported there. Color the $(2t-1)$-subsets there by their sums on the columns $F_{:,C_*}$, on $\tau$, and on $g$ modulo $4tm$. In any color two different sets cannot meet in $t-1$ points, by taking their difference.

Each color has size at most $\binom p{t-1}$. For each member $X$ the elementary symmetric polynomial of degree $t-1$ on $X$ evaluated on the indicator of $Y$ gives $\binom{|X\cap Y|}{t-1}$ modulo two. This is one just at $t-1$ and $2t-1$ among the possible intersection sizes, by expanding $(1+x)^j$ in binary powers since $t$ is a power of two. These evaluations form the identity within the color, giving the bound by counting monomials. Thus for $p\ge2t-1$,
$$
   \left(\frac{p-2t+2}{2t}\right)^t
    \le \binom p{2t-1}/\binom p{t-1}
    \le (4t)^{|C_*|+1}\,4tm .
$$
Since $|C_*|\ln d=o(t)$ this gives $p=O(t)$ as claimed.

Failure of the last condition of (3) for every choice would put $F\sigma$ in a space of dimension at most $|R|+O(t)$. For fixed $R,C_*$ and fixed residues this allows at most $2^{|R|+O(t)}$ sign vectors by invertibility and coordinate projection. There are $\exp(o(d))$ choices of these sets and of the residues by the first rank argument. Thus with high probability (3) holds simultaneously for all these sets.

Put
$$
     \alpha=w^\top g/t,\qquad O=I-ww^\top/t,\qquad y=Og=g-\alpha w.
$$
Since $\|w\|^2=2t$, this is an orthogonal reflection. The nonzero integer $\alpha$ is a multiple of $4m$ and $|\alpha|\le2\|g\|_\infty$. Now $s=\operatorname{diag}(\tau)y$ has the stated output properties, including the total by $w^\top\tau=0$. In stripped coordinates (1) becomes
$$
       B\sigma=y,\qquad B^\top y=d\sigma,\qquad
       B^\top\tau=z,\qquad Bz=d\tau.                                \tag{4}
$$

## Saturating the two extra directions

We give the changes needed to use the [joint Gram construction](../kh-sprint-2026-12-19/h1/joint_gram.md) and its [degree-four lift](../kh-sprint-2026-12-19/h1/degree_four.md). The new difficulty is to keep (4) **exactly** while interpolating the probes.

Let $T=OH$ and let $E_D$ collect the coordinate vectors indexed by $D$. Define two frames
$$
   X=[E_C,\sigma/\sqrt d,z/d],\qquad
   U=[X,T^\top E_R],\qquad V=TU=[T X,E_R].
$$
Here $T^\top E_R=H^\top E_R$ and $TX=[H E_C,y/d,\tau/\sqrt d]$ by (3). Write $G_0=U^\top U=V^\top V$, let $P,Q$ project onto the orthogonal complements of the columns of $V,U$ respectively, and put
$$
       M_0=\sqrt d\,V G_0^{-1} U^\top.
$$
This is $\sqrt d\,T$ on the selected input space and zero on its orthogonal complement. Thus $M_0+PZQ$ satisfies (4) for every $Z$ and gives the signs of $F$ on the entire strips $R,C$. All centered variables will also have the form $PZQ$.

Here and below estimates involving $\delta$ hold for each sufficiently small fixed $\delta$ and then sufficiently large $d$, with absolute implied constants. Write $\kappa=2(a/d)^{1/4}$. The cross block $E_R^\top TX$ has norm $O(\kappa)$ by (2) and $O(\sqrt{a\ln d/d})$ for the two added columns. We have $\|X^\top X-I\|=O(\sqrt{n\ln d/d})$ by the sign bounds. Hence $G_0=I+O(\kappa)$ in operator norm, validating the inverse. On $i\notin R,j\notin C$ the rows of $TX,X,T^\top E_R$ have norms bounded respectively by $O(\sqrt{n/d}),O(\sqrt{\ln d/d}),\sqrt{a/d}$ at their corresponding indices. Separating the identity in $G_0^{-1}$ yields
$$
      |(M_0)_{ij}|=O(\sqrt{n\ln d/d}+\kappa\sqrt{na/d})
                        =O(\delta^{3/4})+o(1).
$$
For $P_0=I-P,Q_0=I-Q$ the same frame bounds give, outside the corresponding strips,
$$
 \|P_0e_i\|=O(\sqrt{n/d}),\qquad \|Q_0e_j\|=O(\sqrt{a/d}).
$$
For row sets $D\subset R^c$ of size at most $h$, $\|(P_0)_{D,:}\|=O(\kappa)$ by (2) on $H_{D,C}$ and the bounds on the extra columns. For column sets $D\subset C^c$ of size at most $n$, $\|(Q_0)_{D,:}\|=O(\kappa)$ by (2) on $H_{R,D}$ and the same estimates.

Let $\Omega$ be the observations off the strips. For $Z$ supported there of maximum entry magnitude $b_0$, $\|Z\|_{\rm op}\le\sqrt{lh}\,b_0$. On the bulk the three terms of $Z-PZQ$ have bounds
$$
  O(\kappa b_0)\left(\sqrt{nh/d}+\sqrt{al/d}+\sqrt{anlh}/d\right)
                   =O(\delta^{3/4})b_0.
$$
For the mixed term, if $v=Q_0e_j$ and $c_i'$ are the column loads, then
$$
 \|Zv\|^2\le l b_0^2\sum_i c_i'v_i^2
       \le lh b_0^2 \max_{D\subset C^c,\,|D|\le n}\|v_D\|^2
       =O(lh b_0^2\kappa^2)\|v\|^2 .
$$
Here $\sum c'_i\le nh$, $c'_i\le h$, and the last step uses that $v$ is in the range of $Q_0$. The unmixed terms use the restricted bounds on one sparse column or row.

Consequently restriction of $Z\mapsto PZQ$ back to $\Omega$ is invertible with inverse of maximum-row-sum norm at most two. Choose $Z$ by this inverse on $(F-M_0)_\Omega$, and set $N_1=PZQ$, $M=M_0+N_1$. We have $\|N_1\|_{\rm op}=O(\sqrt{\delta d})$ and $\max_{\rm free}|M_{ij}|=O(\delta^{3/4})+o(1)$. The means already give the contraction, since the two summands act between orthogonal pairs of spaces.

For clarity on the higher moments let $\Pi$ project onto the matrices $L=PLQ$ vanishing on $\Omega$, in the **full** $d$ by $d$ space. It kills all fixed cells including the strips. As in [(7)–(8) of the joint proof](../kh-sprint-2026-12-19/h1/joint_gram.md#planting-the-peak),
$$
 \|(I-\Pi)e_f\|^2=O((a+n)/d)\quad(f\text{ free}),\qquad
 0\preceq dP-\operatorname{Tr}_{\rm col}\Pi\preceq(a+n+2+2l)P ,
$$
with the other partial trace using $Q,h$. Indeed for $\mathcal S L=PLQ$ and coordinate inclusion $E$ on $\Omega$, $0\preceq\mathcal S-\Pi\preceq2\mathcal S EE^\top\mathcal S$ by the symmetric inverse just bounded. Apply this at free coordinates using $E^\top e_f=0$, or take partial traces using the degree caps. The two extra dimensions are included here.

The [positive covariance correction](../kh-sprint-2026-12-19/h1/joint_gram.md#exact-positive-covariance) now applies with target diagonal $1-M_{ij}^2$ and partial traces $dP-N_1N_1^\top,dQ-N_1^\top N_1$. These are exactly $dI-MM^\top,dI-M^\top M$ by the partial isometry $M_0$. They have the required supports and diagonal sums. The initial residual at $\Pi$ is $O(\delta)+o(1)$ in that proof's norm, and the compression error factor tends to zero by the displayed projection bounds. Thus the covariance differs from $\Pi$ by $O(\delta)+o(1)$ in operator norm.

These are all the hypotheses of the [degree-four construction through positivity on quadratic squares](../kh-sprint-2026-12-19/h1/degree_four.md#input-from-the-degree-two-proof). In its notation take both ambient sizes equal to $d$, $N=N_1$, $\epsilon=O(\sqrt{(a+n+h+l)/d})$ and $\eta$ as small as required by decreasing $\delta$. Its centered equations (2) are unchanged since $M_0 L^\top=M_0^\top L=0$ for $L=PLQ$. The third and fourth moments there have support on $\Pi$ in every slot, so (4) and the fixed cells hold with all allowed multipliers. This proves the first test.

## One integer witness for both axes

Write $R_0$ for rows with at least $d/2$ observations, so $|R_0|=O(d^{1/24})$ and $R_0\subset R$. We will keep all of $R_0,C_*$ unchanged. Set
$$
              L=[F_{:,C_*},\tau],\qquad K=[F_{R_0,:}^\top,z].
$$
We need two further properties of $\sigma$. Uniformly over these choices and every coordinate set $I$ omitting at most $d^{0.74}$ positions,

1. some integer $p$ supported on $I$ has $K^\top p=0$ and $\sigma^\top p=2$,
2. some integer $u$ supported on $I$ has $L^\top u=0$ and $g^\top u=4$.

Here $p$ and $u$ may use different sets. To prove both properties take the integer kernel with the corresponding support restriction. It is a direct summand of $\mathbb Z^d$ since the quotient is a subgroup of a free abelian group. Its image modulo every prime has dimension at least $d-O(d^{0.74})$.

At an odd prime, divisibility of all pairings by that prime has probability at most $2^{-d+O(d^{0.74})}$ in either case. Indeed $F$ is invertible there, and a space of dimension $j$ contains at most $2^j$ sign vectors by projection. Only $\exp(o(d))$ primes need checking. If the pairing vanishes identically on the kernel modulo a prime then the matrix of constraints, including the omitted coordinates, augmented by the pairing row has rank at most the original rational rank modulo that prime. If augmentation increases rational rank, the prime divides a nonzero minor of size $O(d^{0.74})$ with entries bounded by $d$, hence is at most $\exp(O(d^{0.74}\ln d))$. Otherwise the pairing vanishes on the integer kernel, already detected at three.

Write $\sigma=\mathbf1-2x$ with independent fair bits $x$. In the first kernel divisibility of all pairings by four is impossible if a vector has odd sum. Otherwise it specifies the pairings with $x$ modulo two, with probability at most $2^{-d+O(d^{0.74})}$. In the second kernel $\mathbf1^\top u$ is even by $\tau^\top u=0$, so $F^\top u$ is even. Divisibility of every $g^\top u$ by eight requires
$$
               x^\top(F^\top u/2)\equiv0\pmod2
$$
since $F\mathbf1=q\mathbf1$ and $8\mid q$. Modulo the constant vector, $F^\top u/2$ equals $-N^\top u$. The second rank property therefore gives at least $\Omega(d^{3/4}/\log d)-O(d^{0.74})$ independent equations. Their failure probability bound for our purpose, $2^{-\Omega(d^{3/4}/\log d)}$, survives the union over $\exp(O(d^{0.74}\ln d))$ choices of sets. Thus both gcds divide the desired values simultaneously with high probability. Fix one $\sigma$ having all the stated properties.

Choose $p$ avoiding $C_*$ and every column probed on $\operatorname{supp}w$. This excludes at most $d^{17/48}+2tl\le d^{0.74}$ positions. Define
$$
          D_0=-\tfrac{\alpha}2 w p^\top,\qquad
          v=F^\top w-\tfrac{\alpha t}2p .
$$
Then $D_0 K=0$, $D_0^\top L=0$ and $D_0\sigma=-\alpha w$. We have $K^\top v=0$, $\sigma^\top v=0$ by (3) and orthogonality, and $v$ vanishes on $C_*$. Since $w^\top y=-\alpha t$, the missing transpose correction in (4) is
$$
              d\sigma-(F+D_0)^\top y=\alpha v .
$$

Decompose $v$ as a sum of integer vectors $v_j$ outside $C_*$, each still perpendicular to $K,\sigma$ and supported on $O(d^{1/24}\ln d)$ positions. Indeed among the columns of $[K,\sigma]^\top$ outside $C_*$ choose a rational basis. At rank $r_0$, its integer span has index at most $(d\sqrt{r_0})^{r_0}$ in the full generated lattice, by projecting to a nonsingular minor. Add a column whenever it enlarges the span over the integers. Each addition at least halves the index. Express each remaining column in the chosen generators to split off its coefficient in $v$ as one kernel vector, leaving a final vector on the generators. This proves the asserted decomposition.

For each $v_j$ take $u_j$ from property 2 avoiding $R_0$, $\operatorname{supp}w$ and every row probed on $\operatorname{supp}v_j$. The excluded count is at most
$$
     |R_0|+2t+O(d^{11/16+1/24}\ln d)<d^{0.74}.
$$
In particular $y^\top u_j=4$. Then
$$
             B=F+D_0+\tfrac{\alpha}4\sum_j u_j v_j^\top
$$
gives exactly (4), keeps all observations, and has $BK=FK$ and $B^\top L=F^\top L$. This proves the required Gram equations against the unchanged lines. The correction is zero modulo $m$ since $4m\mid\alpha$. Restore both diagonal signs to obtain the second witness.

## Small example and boundary

For the arithmetic step alone use raw Walsh $F$ at order 16 in binary order from zero. Take minus sets $\{0,3,4,6,9,11,12,13,15\}$ for $\sigma$ and $\{5,7,8,9,10,12,15\}$ for $\tau$. Fix row and column zero. Take
$$
    w=e_1+e_5-e_2-e_{15},\quad t=2,\quad p=e_1-e_4,\quad u=e_4-e_{11}.
$$
On indices $(1,5,2,15)$ the entries of $g$ are $(2,6,-2,-6)$, giving $\alpha=8$ and reflected values $(-6,-2,6,2)$. Here $z_1=z_4=2$, $\sigma^\top p=2$, $g^\top u=y^\top u=4$ and $\tau^\top w=\tau^\top u=0$. Use a single summand $u v^\top$ in the formula. Direct integer multiplication verifies (4), with row and column zero unchanged. The largest entry magnitude is 19. Nor can the real reflection itself serve as a sign completion. Since $(F^\top w)_1=-2$, the reflected column has a zero entry. These failures illustrate exactly what the two tests leave unproved. This small check concerns the integer identities, without the asymptotic moment or spread estimates.

The [change-mask](masks.md) and [affine-space](pivots.md) counts bound genuine alternatives under structural conditions. Counting the proposed integral outputs or tightening their congruences alone misses the distinction here. A further question is whether one can exclude such reflections by imposing **actual sign distributions on full rows and columns** with these fixed products and all linear restrictions from the observations, while retaining the joint Gram tests.
