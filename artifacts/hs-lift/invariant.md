# A conflict test that ignores row labels and decides a mask's eligibility

The [quadratic test](bank.md) can see a change of row order. Can the first reply distinguish a change that actually affects the guarantee, even if we forget that order?

**Yes for a fixed candidate on a promise.** There are two public Walsh layouts differing by a nonlinear **column** permutation and one polylogarithmic flat bank with the following properties. Each layout may have arbitrary signed row order. One public mask meets the sharp bound on every table of the first kind and fails on every table of the second kind. On every legal reply of one common promised initial trial with $\lfloor N^{3/4}\rfloor$ extra wrong bits, one can decide this eligibility using just the test chains. The decision even permits shuffling the rows separately in the reference and each shifted list, keeping each row together across all signings and depths. It takes a minimum over matchings. This is not a degree-two polynomial comparison of the word.

The two templates are known and we construct the bank and candidate existentially. This is a statement about what information the word necessarily contains. It neither prices the acquisition of that word nor rules out a mask common to both layouts.

## A small family of shifts that cannot all be hidden

Take $d=L^3$, $L$ a sufficiently large power of two. Label the columns $(x,y,z)$ by triples from the field with $L$ elements. Use the additive character $\psi(x)=(-1)^{\operatorname{Tr}(x)}$ with trace to the binary field. Write $\chi_b(j)=\psi(b\cdot j)$ for a Walsh row. Let the raw tables be
$$
      A_{bj}=\chi_b(j),\qquad B_{bj}=\chi_b(f(j)),\qquad
                           f(x,y,z)=(x+yz,y,z).
$$
The map is an involution. For any nonzero $a$ in the field put $D_a(j)=\psi(ax)$. Then
$$
       \left|d^{-1}\sum_j D_a(j)\chi_b(f(j))\right|\le 1/L
                             \quad\text{for every }b.                     \tag{1}
$$
Indeed summing over $x$ gives zero unless $b_x=a$, and then summing over $z$ leaves just one $y$. The same estimate holds for $\chi_b(f(j))\chi_{b'}(j)$ whenever $b_x\ne0$.

Use $h$ binary linearly independent $a_i$, with $h+1$ a power of two. Fix a lower bound $k$ on the squared length of a boxed witness. Take $d/k$ between a growing log power and a fixed log power. For $h\ge C\ln(ed/k)$ and $h=O(\ln\ln d)$, for every unit $u$ with $\|u\|_\infty\le1/\sqrt k$ **some** $i$ has
$$
       \max_b\left|\sum_j u_j^2 D_{a_i}(j)\chi_b(f(j))\right|\le1/2.       \tag{2}
$$
Otherwise choose $b_i$ and signs making the $h$ correlations all greater than $1/2$. With $j$ distributed as $u_j^2$, the sum of these $h$ signed characters must exceed $h/4$ with probability greater than $1/3$. Under uniform $j$ their joint mass at each sign pattern differs from $2^{-h}$ by at most $1/L$. Expand its indicator and apply (1) to every nonempty product by binary independence. The event thus has probability at most $\exp(-h/32)+2^h/L$ under uniform $j$, by the fair-sign tail. Even multiplying by $d/k$ gives less than $1/3$. This proves (2) without a randomness assumption about the witness.

## One bank and all matchings

Use the [initial trial](bank.md#the-flat-bank-really-reaches-this-call), $t$ the least power of two at least $(\ln d)^{18+2\lceil c\rceil}$, and take $t$ reference inputs $S_l$ of independent fair signs. Include the $t$ inputs $D_{a_i}S_l$ for each $i$, all inputs divided by $\sqrt d$. Thus $m=(h+1)t$. Use $k=da^2/32$ in (2), with $a^2=s_0/(MW_N)$ as in the trial. Choose $h+1$ by rounding up a sufficiently large constant times $\ln\ln d$ to a power of two, since $d/k=\Theta((\ln d)^{9+2c})$ uniformly for these sizes. Independent shifts exist since $\log_2 L$ exceeds $h$.

For each $i$, each reference row $p$ and each shifted row $q$, define a conflict cost
$$
       C_i(p,q)=\sum_{l,j} X_{lp,j+1}(1-Z_{ilq,j}),
$$
using the [staggered depths](bank.md#two-layouts-and-the-observable-comparison). Minimize $\sum_p C_i(p,\pi(p))$ over bijections. Accept the candidate precisely if every minimum is at most the error budget. On $A$ a shift permutes the rows up to signs. Each matched pair has identical magnitudes for all $l$. There can be no honest conflict, and the summands of a fixed matching use disjoint physical bits. This proves acceptance for any honest gray choices and allowed corruptions.

On $B$ fix a legal witness with unit direction $u$ and choose a shift satisfying (2). For any row pair $p,q$ the standardized signals on a signing $S_l$ are
$$
     Y_{lp}=\sum_j B_{pj}u_j S_{lj},\qquad
     Z'_{ilq}=\sum_j B_{qj}D_{a_i}(j)u_j S_{lj}.
$$
Their correlation for fixed $u$ is bounded by $1/2$ in absolute value, since the row product is $\chi_{p+q}\circ f$. We need this conclusion in observed coordinates even when the witness and matching depend on the bank.

Use the [uniform estimate for layouts](ordering.md#one-bank-for-all-witnesses-and-layouts) with the two tables $B$ and $B\operatorname{diag}(D_{a_i})$ in place of the two copies of $A$. Its proof uses only the two operator norms $\sqrt d$, sign entries, and the correlations of the matched rows. Take a union bound also over the $h$ shifts. In detail, use its smooth test on the signal pairs for a fixed matching, fixed choice of which side comes first **for each row**, and any fixed subset of at least $d/4$ rows. Normalize by $td$ even on a subset. If every selected correlation has absolute value at most $2/3$, the Gaussian comparison gives a constant positive mean. Orthogonality bounds the squared change on any subset by that on the full lists. The same distance argument gives a failure probability $\exp(-\Omega(tk))$ for falling below half the mean. The extra choices cost at most $4^d$ in the union bound with the permutations and nets. Therefore with probability tending to one, uniformly over all directions satisfying (2) at this shift, any such selection has $\Omega(td)$ occurrences with first magnitude above one and second below $1/256$. The extension from the net uses the margin between $1/2$ and $2/3$. This estimate remains true with any inverse-log power lower bound on $k/d$ on taking a sufficiently large fixed log power for $t$.

For this decoder use every row, reference first. Multiplying by $b\|v\|/\sqrt d$ gives the test scales. At one of the included depths all those occurrences force conflicts by the staggered inequalities. Thus every matching costs $\Omega(td)-\lfloor N^{3/4}\rfloor>\lfloor N^{3/4}\rfloor$. Constructing all costs and solving ordinary assignment problems takes $O(htd^2\operatorname{polylog}d+hd^3)$ arithmetic with a cubic assignment algorithm. No search over the hidden witness is required.

There is a lower limit on how many shifts can work **for this collision test**. If $2^h\lceil da^2\rceil\le d$, choose a support of $\lceil da^2\rceil$ columns with one common sign pattern across all shifts. Put fair signs on this support and zero elsewhere. There is a choice fitting every test by the [short support estimate](information.md#matching-probe-bounds). Length suffices. The identity matching works for every shift on **any** table. This shows that order $\ln\ln d$ shifts are needed on this schedule for a guaranteed mismatch of this kind. It does not prove a lower bound for other decoders.

## Which mask changes status?

Fix a row $B_b$ with $b_x\ne0$. With probability tending to one the chosen bank also satisfies, for every normalized bank input $w$ and every row $A_p$,
$$
                 |\langle A_p S_1 B_b,w\rangle|/\sqrt d\le 2/L .
$$
Products of sign vectors denote coordinatewise products. On $S_1$ and its shifts this is (1) and its variant. For every other reference and its shifts use independent signs conditional on $S_1$, with tail at most $2\exp(-2d/L^2)$ and a union bound.

Write $\lambda=\sqrt{2\ln(4md)}$. Choose the candidate $s=S_1 B_b\varepsilon$ with independent signs $\varepsilon_j$ of mean $2\lambda/\sqrt d$. Every raw tested dot product on $A$ has absolute mean at most $4\lambda/L$. Its centered tails are bounded by $2e^{-x^2/2}$ by the sign inequality with $\|w\|=1$. The chance that any exceeds the HS target in magnitude is at most
$$
                  2md\exp(-(\lambda-4\lambda/L)^2/2)=1/2+o(1).
$$
On row $B_b$ and input $S_1/\sqrt d$ the mean is $2\lambda$, so the chance of passing that row is at most $\exp(-\lambda^2/2)$. A candidate with the stated status therefore exists and can be fixed publicly. The eligible masks really change when the column geometry changes, even though many masks need no such distinction.

In fact a fresh uniform mask fails on $B$ with probability at most $1/2$. On $A$ the shifted lists only permute the reference tests, giving failure probability at most $1/(2(h+1))$. Thus at least the fraction $h/(2(h+1))$ of all masks pass both families.
