# Common moments through degree three on the first call

Fix the [flat initial packet call](marginals.md#the-physical-request), including the public bin, at sufficiently large dyadic order $d$. For **every** supplied table for which it is promised there is a distribution on legal replies with the **same moments of all physical bits through degree three**. For any fixed $0<\eta<1/3$ this uses at most $\widetilde O(d^{2/3+\eta})$ extra wrong bits per reply. In particular $\lfloor N^{3/4}\rfloor$ suffice by taking $\eta<1/12$.

Hence a real cubic threshold, with fixed coefficients and tie decision, cannot force opposite answers on two such tables. The coefficients may use a common transcript of previous raw reads. Every reply in the distribution has one exact boxed witness. The distributions can depend on the table. This gives neither a common full reply nor a procedure for finding one from few reads.

The [quadratic argument](quadratic.md) moves the measured part of each test bit to an independent copy of the input signs. For degree three we must also handle two edge bits with one test, one edge with two tests, and three tests. We use a random matching of output rows to correct the last two cases together.

## One random category per test row

Use the [sign draw](marginals.md#exact-common-means) $v=a\varepsilon$, with independent fair signs and $a^2=s_0/(MW_N)$. The free vector is zero. Packet copies alone supply squared length $S/W_N$. The [promised-bin bound](../hs-flags/first.md#legal-failure-on-every-promised-bin) gives $\max(1,|f|)a\le5/\sqrt{W_N}$ for $F=fI$. With the public input signs $\sigma$, put
$$
 H=A\operatorname{diag}(\sigma)/\sqrt d,\qquad
 Y_i=(H\varepsilon)_i,\qquad (Ev)_i=a\beta\sqrt d\,Y_i .
$$
Since $\beta\sqrt d\le1$, the probability of any box failure is at most $2d\exp(-1/(2a^2))=d^{-\omega(1)}$. This notation means smaller than every fixed inverse power of $d$. Use formal bits on all draws until the feasibility check.

Call the $d$ test rows of $Ev$ and their physical copies and halvings the test bits. Outside them, always clear the tiny internal registers and use the forced-set threshold $2\tau$ on the remaining signals. Each of these public bits is constant or affine in one $\chi_e=\varepsilon_j\varepsilon_k$, $e=\{j,k\}$, because an edge measurement uses $|\varepsilon_j\pm b\varepsilon_k|$ up to public scaling. After identifying the two repetitions and removing loops and duplicates the measured pairs form a graph $G$ of polylogarithmic maximum degree. Indeed each shift is a permutation and there are only polylogarithmically many shifts.

For the test bits choose an even $C^{10}$ function $\phi$ nondecreasing on the positive axis, zero on $[-1,1]$ and one at absolute values at least two. For instance use the normalized integral of $(x-1)^{10}(2-x)^{10}$ between 1 and 2, with constant extensions and reflection. For halving depth $l$ including zero use set probability
$$
 \phi(Y_i/t_l),\qquad t_l=2^l\tau/(a\beta\sqrt d).
$$
These probabilities decrease with depth. Report a prefix of set bits, using the same prefix for all copies. The length of the prefix is one of $m=O(\log d)$ categories, including the empty one. Its probability vector $B_i=b(Y_i)$ consists of differences of successive set probabilities with endpoints one and zero. Every prefix of positive probability is legal on a feasible draw. Derivatives through order eight of each component of $b$ are bounded by polylogarithms since $1/t_0$ is polylogarithmic.

For up to three distinct rows the joint law of the $Y_i$ is independent of the table. Absorb the first row's signs into $\varepsilon$. A second row then has equally many signs of each kind. With a third row, the two remaining signs occur in all four patterns equally often by the three orthogonality equations. Thus the moments of distinct categories obtained by independent draws conditional on $\varepsilon$ are universal through order three. Write $\mu=\mathbb E B_i$ and $C_i=B_i-\mu$.

## A cancellation for two distinct tests

Use $\chi_U=\prod_{j\in U}\varepsilon_j$ and $\widehat g(U)=\mathbb E[\chi_U g]$. All tensor estimates below are entrywise. For $|U|\le8$, finite differences give
$$
 |\widehat g(U)|\le\widetilde O(d^{-|U|/2})
 \quad\text{for components of }C_i\text{ or }C_i\otimes C_j .
$$
Indeed averaging against each chosen sign takes half a difference in a direction with entries of magnitude $1/\sqrt d$. Integrate the derivative on each segment and use the derivative bounds.

For $i\ne j$ there is an extra saving at any pair $e=\{u,v\}$,
$$
          |\widehat{C_i\otimes C_j}(e)|\le\widetilde O(d^{-2}).       \tag{1}
$$
To see it, write $w_r=(H_{ir},H_{jr})$, $Z=\sum_{r\notin e}w_r\varepsilon_r$ and take a scalar component $g(x,y)=(b(x)-\mu)_s(b(y)-\mu)_t$. Taylor expansion through degree three around $Z$, averaged against $\varepsilon_u\varepsilon_v$, leaves $\mathbb E D_{w_u}D_{w_v}g(Z)$ with remainder $\widetilde O(d^{-2})$. Only the cross term survives.

Every expected second partial derivative at $Z$ is $\widetilde O(d^{-1})$. First restore the two missing summands, at cost $\widetilde O(d^{-1})$ by Taylor expansion with zero-mean increments. Then replace each sign in turn by an independent standard normal. The first three moments match, so expansion through degree three costs $\widetilde O(d^{-2})$ per replacement by the fourth derivative bound on the function being compared and the bounded fourth moments. The final two coordinates are independent standard normals by orthogonality. A first derivative of $b$ averages to zero by oddness, and $b-\mu$ has Gaussian mean $\widetilde O(d^{-1})$ by the same replacement in one dimension. This proves the partial derivative estimate, hence (1) after the two direction factors.

## Moving the measured projections

Let $\mathcal B$ consist of all nonempty supports $e$ and $e\mathbin{\triangle}f$ for edges of $G$. It contains exactly the nonconstant characters needed for products of up to two edge signs. Project $C_i$ entrywise onto these orthonormal characters,
$$
              Q_i(\varepsilon)=\sum_{U\in\mathcal B}
                                \widehat C_i(U)\chi_U .
$$
Each support is a pair at graph distance at most two, or four vertices covered by two edges. Any fixed number of such supports with $r$ vertices in their union has $\widetilde O(d^{\lfloor r/2\rfloor})$ possible choices. In the graph joining vertices within distance two, the union has no isolated vertex. Choose one root per component and follow spanning trees of bounded size with polylogarithmically many choices per step. If one particular edge is prescribed as part of the union the bound saves a factor $d$.

Take an independent sign array $\xi$ shared by all outputs, $p=d^{-1/3}$ and the uniform category vector $u=\mathbf1/m$. Define formal probability vectors
$$
 \begin{aligned}
 L_i&=(1-p)\big(B_i-Q_i(\varepsilon)+Q_i(\xi)\big)+p u,\\
 D_i&=(1-p)B_i+p u .
 \end{aligned}
$$
For now multiply the $L_i$ for distinct outputs conditional on the signs. We check positivity and costs below. Every $L_i$ sums to one, since the components of $Q_i$ sum to zero. We have $\mathbb E\chi_U L_i=0$ for $U\in\mathcal B$. Means and distinct pair moments match those of $D_i$. Indeed the independent copy restores precisely the inner product of the projected components removed from $C_i,C_j$.

For distinct row indices in each expression put
$$
 \begin{aligned}
 R_{ij,e}&=\mathbb E[\chi_e L_i\otimes L_j],\\
 T_{ijk}&=\mathbb E[L_i\otimes L_j\otimes L_k-D_i\otimes D_j\otimes D_k].
 \end{aligned}
$$
Summing over any one category index gives zero in both tensors. We claim
$$
                  |R_{ij,e}|,\ |T_{ijk}|\le\widetilde O(d^{-2}).     \tag{2}
$$

* For $R$, the means drop out, and terms involving $\xi$ vanish by independence and centering. The $C_i C_j$ term uses (1), suppressing tensor signs. In $\mathbb E\chi_e Q_i C_j$ or $\mathbb E\chi_e Q_i Q_j$ sum over $U\in\mathcal B$ with $e\triangle U$ nonempty. For $r=|e\cup U|\ge3$ the coefficient product is $\widetilde O(d^{1-r})$, since $|U|+|e\triangle U|=2r-2$. The fixed-edge count gives $\widetilde O(d^{\lfloor r/2\rfloor-1})$ terms. The same bound holds with the roles reversed.
* For $T$, center all factors using agreement through pairs. The pure triple in $Q(\varepsilon)$ cancels the triple in $Q(\xi)$. The remaining terms, up to signs, permutations and the factor $(1-p)^3$, are $\mathbb E Q_i C_j C_k$ and $\mathbb E Q_i Q_j C_k$. The first sums over $\widetilde O(d)$ pairs and $\widetilde O(d^2)$ quadruples. Use (1) for the pairs and the ordinary finite difference estimate for quadruples, multiplying by the respective $Q_i$ coefficient bounds $\widetilde O(d^{-1})$ and $\widetilde O(d^{-2})$. In the second sum the supports $U,V\in\mathcal B$ must differ by centering of $C_k$. Put $r=|U\cup V|\ge3$. Since $|U|+|V|+|U\triangle V|=2r$, the three coefficients cost $\widetilde O(d^{-r})$ per choice. The union count gives (2).

## Correcting pairs and triples together

Take an even $h\sim d^{2/3+\eta}$. Independently of the signs choose two disjoint uniform sets of $h$ output rows each. Pair the first set by a uniform perfect matching. In the second set $J$ draw independent uniform categories $U_k$, called pilots. Untouched rows keep the conditionally independent $L_i$ rule. Write
$$
 \pi=\frac{h}{d(d-1)},\qquad \zeta=\frac h{d-2},\qquad
 \theta_b=\frac{(d-2h)_b}{(d)_b}
$$
using falling factorials. These are the probability of a specified matched pair, the conditional probability a specified third row is a pilot given that pair, and the probability that $b$ specified rows are all untouched.

Given these choices and both sign arrays, draw the categories on each matched pair $i,j$ independently across pairs with joint matrix
$$
 u u^\top
 -\frac{\theta_2}{\pi}\sum_{e\in G}\chi_e R_{ij,e}
 -\frac{\theta_3 m}{3\pi\zeta}\sum_{k\in J}T_{ijk}(\cdot,\cdot,U_k).   \tag{3}
$$
Both corrections have zero margins, and each averages to zero over the signs or pilots respectively.

For one test with up to two public bits, the projection and the uniform margins already make the moments common. For two distinct tests, their joint moments without an edge are common by pair agreement and the zero average of the corrections. With an edge $\chi_e$, the untouched contribution $\theta_2 R_{ij,e}$ is canceled by the first correction, by orthogonality of the edge characters. Other placements give zero since single matched endpoints have fixed uniform marginals even given the pilots.

For three distinct tests compare to the table-independent moments obtained by using $D_i$ on untouched rows and independent uniform categories elsewhere. The untouched triple contributes an excess $\theta_3 T_{ijk}$. If $i,j$ are matched, the first correction in (3) has zero contribution even with an untouched third row by $\mathbb E\chi_e L_k=0$. The second contributes only when the third row $k$ is a pilot. Averaging the slice at $U_k$ against the category indicator of row $k$ gives $T_{ijk}/m$. Multiplying by $\pi\zeta$ and the coefficient in (3) yields $-\theta_3 T_{ijk}/3$. The three possible matched pairs cancel the excess. With no matched pair among the three, the means and pair agreements suffice unless all three are untouched.

Products of several test bits at one row are functions of its single category. All public bits remain the original functions of $\varepsilon$. Thus the formal moments of the entire physical word through degree three are common.

## Positivity and the physical budget

Realize the untouched rule by using $B_i$ except on independent overwrite events of probability $p$, on which the category distribution is
$$
            u+(1-p)(Q_i(\xi)-Q_i(\varepsilon))/p .
$$
For every fixed positive integer $r$ the entrywise moments of order $2r$ of $Q_i$, the first correction in (3), and the second correction in (3) are bounded respectively by
$$
 \widetilde O_r(d^{-r}),\qquad
 \widetilde O_r((d/h^2)^r),\qquad
 \widetilde O_r((d^2/h^3)^r).
$$
For $Q_i$ expand the power. For total support size $s\ge4r$ counted with multiplicity, at most $s/2$ distinct vertices occur in a nonzero expectation, since each must occur evenly. The union count gives $\widetilde O_r(d^{s/4})$ choices and the coefficients give $\widetilde O_r(d^{-s/2})$. For the edge correction the same count gives $\widetilde O_r(d^r)$ choices times $\widetilde O_r((d^{-2}/\pi)^{2r})$ by (2). For the pilot correction condition on the grouping. No pilot may occur just once by independence and the zero margins, giving $O_r(h^r)$ choices times $\widetilde O_r((d^{-2}/(\pi\zeta))^{2r})$.

Consequently except with probability $d^{-\omega(1)}$ both copies of every $Q_i$ have all entries at most $p/(4m)$ in absolute value and both corrections have entries at most $1/(4m^2)$ in absolute value. Indeed apply Markov's inequality with arbitrarily large fixed $r$, using $d^2/h^3=O(d^{-3\eta})$, and union bound. All the distributions are then positive where needed. The number of overwrite events exceeds $h$ with probability $d^{-\omega(1)}$ since the expected value of two to that count is at most $\exp(dp)$ and $dp=o(h)$.

Check these bounds and the box before drawing the remaining categories. On failure use any fixed feasible error-free report for that table. On success at most $3h$ output rows can require errors, including both selected sets. Each row has only polylogarithmically many physical copies and halvings. All other bits are legal on the same witness. The actual moments differ from the common formal targets by $d^{-\omega(1)}$. To see this even for signed formal entries on failures, condition on the signs, grouping, pilots and overwrite indicators. All unused single and pair distributions sum to one. A monomial uses at most three remaining factors and their entries are polynomially bounded on every draw by the displayed formulas.

## Exact moments with three more errors

Extend the [two-error correction](quadratic.md#exact-correction-with-two-more-errors). Recode physical bits as signs. For $1\le |U|\le3$ write $m_U$ for the actual sign product moment and $t_U$ for its common formal target. Their differences are still $d^{-\omega(1)}$. Independently choose a uniform subset $V$ of at most three physical positions among $L=\sum_{j=0}^3\binom Nj$ choices. Put $p_U=\Pr(V\cap U=\varnothing)$. For nonempty $V$ overwrite its signs independently of the word with law
$$
           2^{-|V|}\left(1+b_V\prod_{j\in V}x_j\right)
                  \quad(x\in\{\pm1\}^V).
$$
Set in increasing order of size
$$
 b_U=L p_U(t_U-m_U)
             -\sum_{\varnothing\ne V\subsetneq U} b_V m_{U\setminus V}.
$$
Every bias is $d^{-\omega(1)}$ because $L$ is polynomial and the recursion has depth three. Proper nonempty subproducts on the overwritten set have mean zero. Thus only disjoint overwrites and nonempty subsets of $U$ contribute to its new moment, which is exactly $p_U t_U$. These targets are common, as are the corresponding moments in bits. This proves the claim. A threshold forcing opposite decisions would give different expectations, since one finite reply set must lie strictly on its assigned side.

As a boundary, three distinct rows have the universal sign-pattern counts used above, whereas four need not. On raw Walsh of order eight the pointwise product of rows $0,1,2,3$ is constant and that of rows $0,1,2,4$ is balanced. Permuting two row labels can therefore change the four-row pattern at fixed indices. Extending the argument would also require controlling two edge bits coupled to two test rows. The cubic result leaves general reply decoding and [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) open.
