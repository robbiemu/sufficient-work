# A fast way to build directions from approximate rows

The [mean-peak reduction](converse.md) uses an exhaustive search for directions. A fast circuit approximating the possible rows gives a way to construct them in charged time. Crucially the approximation need only suffice for **second moments**. It can be much too crude for the final peak. We still need information on the supplied table for the outer choices.

## Statement and costs

Use the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement) for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), with $1\le m\le d$ (larger banks can afford the scan), normalized inputs $u_i$, and $\lambda=\sqrt{2\ln(4md)}$. Write $P$ for all setup and observations already made. Suppose the following holds under the promise at that transcript.

1. There is an available sign table $T$ of width $d$ with $\widetilde O(d)$ rows and a linear circuit of size $S$ as in [circuit selection](../kh-sprint-2026-12-19/h1/circuit.md). For each possible supplied row $r$ and each $i$ there exists a row $t$ of $T$ up to sign with
$$
 \sum_j |u_{ij}|\,|r_j-t_j|\le b,\qquad 1\le b\le\mathrm{polylog}(2d). \tag{1}
$$
No assignment to the rows of $T$ is required. For example (1) allows $b\sqrt d/2$ changed signs per row on the flat input.
2. A forward product on the **actual** table with polynomially bounded integer entries in its input costs $Q$, counting all access. A weaker scalar alternative appears below.

Then one common mask at the original threshold costs
$$
 P+\widetilde O(S+md+mQ)
$$
deterministic total work. When products charge probes alone, the same access reduction applies with the computation charged separately. Discovering $T$, establishing (1) without a promise, and supplying the products remain open for arbitrary raw Hadamards. A search for the best catalogue could itself cost more than the entire budget.

## The task within one step

For each of $2m$ labels let $U,V$ be known vectors with $|U_j|+|V_j|\le |u_{ij}|$. As in the [quadratic reduction](../kh-sprint-2026-12-19/h1/contrast.md#a-finite-list-of-directions-with-preserved-second-moments), we need a short list of directions whose empirical second moment matrix $K$ satisfies
$$
 |a^\top(K-I)a|\le\beta,\quad
 a=U+V\odot r,
 \qquad |K_{jj}-1|\le\beta. \tag{2}
$$
Here $0<\beta<1$ is inverse polylogarithmic. We will also have the guarantee for $U$ alone. The construction handles **every** possible $r$ at once without reading any new table entries.

Choose
$$
 \eta=\frac{\beta^2}{10^4(1+b)^2},\qquad
 \zeta=\frac{\beta^2}{10^4(1+b)} .
$$
Call $j$ heavy for label $i$ if $|u_{ij}|>\zeta$. Each label has at most $\zeta^{-2}$ heavy positions.

### Mix the same directions with a family of diagonal signs

Generate diagonal sign matrices $D$ with $|\mathbb E_D D_{jj}D_{kk}|\le\eta$ for $j\ne k$, averaging uniformly over the list. For example encode the binary digits of $j$ as coefficients of a polynomial $p_j$ over a field of order $q$ in characteristic two, with $q$ the least power of two at least $\lceil\log_2(2d)\rceil/\eta$. Use all pairs $z,w$ of field elements and
$$
 D_{jj}=(-1)^{f(w p_j(z))}
$$
for a fixed nonzero binary linear functional $f$. The average over $w$ is zero unless $p_j(z)=p_k(z)$, which occurs at most $\lceil\log_2(2d)\rceil$ times by the root bound. Build the field by enumerating monic binary polynomials of degree $\log_2q$ and testing for proper factors. Existence follows from the factorization of $X^q-X$ into the distinct irreducibles of degrees dividing $\log_2 q$. Roots of all proper divisor degrees together number at most $\sum_{a\le(\log_2 q)/2}2^a<q$ for large $q$. The search and field operations cost $\mathrm{poly}(q)$ using ordinary short indices. The full list costs $\widetilde O(d)$.

For every label and $t$ as above let $a_0=U+V\odot t$. Use the circuit of $T$ to find a **single** list $v_l$ attaining additive error $\eta$ on squared norms for the family below.
$$
 e_j,\qquad D U,\qquad D a_0,\qquad D(a_0\pm e_j)/2\quad(j\text{ heavy for this label}).
$$
The bare coordinate tests run over every position. Let $K_0$ be the average of $v_lv_l^\top$. Use as the final list **all** $D v_l$. Thus $K=\mathbb E_D D K_0 D$. For $E=K-I$,
$$
 |E_{jj}|\le\eta,\quad |E_{jk}|\le2\eta\ (j\ne k),\quad
 |a_0^\top E a_0|\le\eta,\quad |e_j^\top E a_0|\le2\eta\ (j\text{ heavy}).
$$
The second bound uses $|(K_0)_{jk}|\le 1+\eta$ by positivity. The fourth follows by subtracting the two halved square tests. Using a fresh unrelated list for each $D$ would invalidate the second bound.

### Why this is enough

Write $a=a_0+z$ using a witness to (1), and split $z=z_H+z_L$ on heavy and light positions. Then $\|z\|_1\le b$, $\|z_L\|_2^2\le2\zeta b$ and
$$
 |z^\top E z|,\ |z_L^\top E z_L|\le2\eta b^2 .
$$
The heavy cross term has $|a_0^\top E z_H|\le2\eta b$. For the other use Cauchy separately with $K$ and $I$,
$$
 |a_0^\top E z_L|\le
 \sqrt{(1+\eta)(2\zeta b+2\eta b^2)}+\sqrt{2\zeta b}.
$$

Adding the template error, twice both cross bounds and the quadratic error gives less than $\beta$. This proves (2), including $U$ by direct averaging. The light argument uses the geometry of an aggregate of possible errors. Its price does not depend on how many supports or completions are present.

## Charged construction and signing

For clarity, here is the cost of the single list. Pad $T$ to a square of order $d'=\max(d,\#\text{rows})$ by ones, using a summing circuit, and pad inputs by zeros. The requested vectors against rows of $T$ have entries affine in one table sign. Each has an envelope of norm at most one, including the halved tests by the triangle inequality. Include both row orientations in the label list. For fixed $D,i$ and sign, there are $O(1+\zeta^{-2})$ labels even with the heavy-coordinate tests. The total number of labels before crossing with rows is $\widetilde O(m)$. Explicit coordinates, constant parts and $DU$ are handled directly.

Use the [rotation implementation of the second moments](../h-geometry/rounding.md#directions-at-each-step) with $L'=\lceil\ln(128md')\rceil^2$ and requested accuracy $\eta$ in place of its $\epsilon$. This $L'$ eventually exceeds the logarithm of four times the number of tests for any fixed polylogarithmic bounds. The argument keeps every block column norm bounded and the sum of squared block outputs at most two at stage entry. For each proposal and slot the degree-two calls still have disjoint supports over blocks. The [circuit implementation](../h-geometry/rounding.md#implementation-in-the-stated-arithmetic-model) in item 1 thus applies without enumerating $d'$ entries for each test. Both the number of steps and inverse additive precision remain polylogarithmic. In particular the grid error $O((md')^{-26}\mathrm{polylog}(md'))$ there is sufficient. The work per construction is $\widetilde O(S+md)$, including generating the final directions. Bounded orders can use a scan.

For the outer walk use [the product implementation](converse.md#spending-the-products) with its $C,\beta,L$ and with $g$ equal to our final list length. For $c_j/C$ in that proof the coefficient bounds are precisely those required above. Only (2) and the length enter the multiplier and survival estimates. The step size, rounding denominator and number of proposals therefore give the claimed time with $\widetilde O(m)$ bounded integer products, using ordinary short-index comparisons to round the coefficients. Equivalently one can use just the **linear** scalar part of the [original reduction](../kh-sprint-2026-12-19/h1/contrast.md#rounding-with-relative-steps), with the more conservative step size there and its single-label scaling. That proof uses only the same second-moment guarantee for the inner procedure. In this alternative $Q$ charges a sufficiently precise linear score call, with its promise including the scale. All subsequent choices must be justified on the entire transcript. No approximation of a quadratic score on the unknown table is assumed.

## Learn only the rows that spoil a step

With integer products one need not verify the covering promise (1) over all completions. Here is an **unconditional test** and a bound on the number of retries. The guarantee on the cost of a product itself is still necessary.

Start with any fast table $T$, even a single row of ones. Construct the list for accuracy $\beta/4$ instead of $\beta$. Before moving, test the empirical squared norm against the actual squared norm of **every** $a=U+V\odot r$ in (2). All these quantities are computable to additive error $\beta/8$ in the difference using bounded integer products. For each label and direction $v$ the projections have known constant part $v^\top U$ plus a product with $V\odot v$. The norms have constant part $\|U\|^2+\|V\|^2$ plus a product with $2U\odot V$. Round each product input to denominator
$$
 J=\lceil 10^4 d^2 (1+g)/\beta\rceil
$$
where $g$ is the direction count. The coefficients have magnitude at most $2+\sqrt{2g}$, since coordinate tests bound each direction entry. Projection and norm errors before squaring projections are at most $d/J$. The projections have true magnitude at most $\sqrt{2gd}$, so the claimed accuracy follows. This costs $\widetilde O(m)$ products plus $\widetilde O(md)$ work.

Accept when every estimated absolute difference is at most $\beta/2$. The desired inequality then holds on every completion consistent with these product replies. Otherwise some row violates the $\beta/4$ guarantee. Read that row in full, append it to the template and retry **at the same state**. Keep the augmented template at all later steps. No row meeting (1) for this input and current template could have triggered the retry.

In particular, if all but a polylogarithmic number of physical rows of the **actual table** meet (1) for every input then the same asymptotic time bound holds, even with no indices of exceptions given. Each new row costs $d$ reads and adds $O(d)$ linear gates. More generally put
$$
 \Delta_X(r,t)=\max_i\min_{\sigma=\pm1}\sum_j |u_{ij}|\,|r_j-\sigma t_j|.
$$
Inserted rows have pairwise distances strictly greater than $b$ by the failure witness. Thus a packing bound on the uncovered rows suffices. Without a bound the procedure can scan after a specified number of retries, preserving correctness. On a flat input, distinct rows of any single Hadamard have distance $\sqrt d$, so the worst-case packing estimate alone is inadequate.

For the narrower product interface in this test and in the outer walk, even bounded products on **sign vectors** suffice up to logarithms. Decompose an integer query into signed binary digits. The product on each $0,1$ bit plane is half the sum of a sign product and the all-ones product. Magnitudes here have logarithmic bit length and digits can be found by binary comparisons.

## Separate catalogues on different groups

One need not match a whole row at once. Partition the coordinates into $p=\mathrm{polylog}(2d)$ known groups. On each group allow independent witnesses to (1) with the sum restricted to that group. Use separate fast template circuits, padding the other columns by ones. The total size replaces $S$.

Set $U,V$ to zero off each group and use accuracy $\beta/p$. Extend the resulting directions by zero off their group. If the groups produced $g_a$ directions each, concatenate their lists and multiply the directions in group $a$ by $\sqrt{\sum_c g_c/g_a}$. This gives block diagonal covariance, so the norm errors add to at most $\beta$. The same applies after dividing the tolerance by four for testing. A rejected row must fail to have a witness on at least one group. Add its restrictions to all catalogues. In the packing bound replace $\Delta_X$ by the maximum groupwise distance. A polylogarithmic number of groups costs only polylogarithmic overhead. With one group per coordinate this argument would amount to using $d$ directions.

For $d=2n$ and a flat input, consider the family with row pairs
$$
 (W_n[a,:],\ \pm W_n[\pi(a),:])
$$
for every permutation $\pi$. The two rows of each pair are orthogonal, as are different pairs. Two exact Walsh catalogues suffice. Yet the full rows with positive joining sign run through $n^2$ projectively distinct points with pairwise weighted distance at least $\sqrt d/2$. Thus for large $d$ even an arbitrary global catalogue at polylogarithmic radius needs at least $n^2$ centers by the triangle inequality. The products here are accessible by reading the basis columns to find both labels and one relative sign, then applying Walsh. This example separates two hypotheses. It does not require the full machinery for signing.
