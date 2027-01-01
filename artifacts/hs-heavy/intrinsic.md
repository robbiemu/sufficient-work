# Signing with unrelated affine regions in the dephased rows

Can the correction procedure work without even a common underlying Walsh coordinate system for the row groups? Here is a sufficient condition on the **actual row set**. It allows different groups to use unrelated column labellings and to have holes. This uses the pivot test, the localization by a single column of a discrepancy and a way to find dense affine regions. A central point is that a panel keeping all the row labels distinct controls the Fourier norm under projection even if the kernel is enormous.

## A test on one set

Read an anchor row and column, make each of their entries positive by sign changes and encode each minus by one. Let $X$ be the $n$ dephased binary rows. They are distinct. Regard them as a subset of their linear span over the binary field. No coordinates in that span are given. As throughout, $n$ is dyadic.

For a function $f$ on a binary group write $\|f\|_{\mathcal A}$ for the sum of the absolute normalized Fourier coefficients. For a set $X$ this norm on its indicator is
$$
            \mathbb E_\xi \left|\sum_{x\in X}(-1)^{\xi\cdot x}\right|,
$$
with $\xi$ a uniform linear functional. It is unchanged when we embed the span linearly into more bits. This and the following conditions are independent of the anchor choices. Changing the anchor column acts on dephased rows by a linear map adding a multiple of the constant word, injective on their span since they vanish at the original anchor. Changing the anchor row translates all the words by a member of the set, preserving their span since it contains zero before and after.

Let $P\ge2$ be a supplied integer bounded by a power of $\log(2n)$. Assume

1. $\|1_X\|_{\mathcal A}\le P$.
2. At most $P$ affine spaces cover $X$, each of size at most $Pn$ with at least $n/P$ points of $X$ on it.

The spaces can intersect, need not be parallel and need not be given. With scalar sign access alone there is deterministic $\widetilde O(n)$ **charged** recovery of an exact circuit of size $\widetilde O(n)$. Thus one obtains the sharp [HS mask](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) and transformed outputs on any bank of $m\ge1$ real inputs in $\widetilde O(mn)$ work by the [circuit theorem](../kh-sprint-2026-12-19/h1/circuit.md#statement). Use the project's [exact real registers and short indices](../kh-sprint-2026-12-19/h1/scan.md#statement). One can use the transpose condition instead.

At dyadic orders the [one coordinate system result](offsets.md) is included, with a polynomial change in the bounds. Before the final translation, each row class there maps by an affine map from a space of size at most $np$ to the dephased bits. It maps its set of labels injectively. The images lie on at most $p$ parallel affine spaces. Take the affine span of each with a most populated one, at most doubling size. Intersect with the row span after translation. The image norm of each class is at most $L^2$ by the next lemma. Their indicators add. Conversely, covering by independent directions gives no such common coordinate system in general.

## Norm under an injective observation

For a binary linear map $S$ separating the points of $X$ put $I=SX$. For **every** linear functional $a$, extend the function on $I$ given by $Sx\mapsto(-1)^{a\cdot x}$ by zero. Its Walsh norm is at most $P^2$.

Indeed for any $b$ let $f_b$ be the corresponding function. We have $f_a=f_b f_{a+b}$. Hence
$$
       \sqrt{\|f_a\|_{\mathcal A}}
          \le \tfrac12(\|f_b\|_{\mathcal A}+\|f_{a+b}\|_{\mathcal A}).
$$
Average over uniform $b$. Each norm has mean exactly $\|1_X\|_{\mathcal A}$, by taking the two averages over $b$ and a uniform functional $\xi$ on the target and noting that $b+S^\top\xi$ is uniform. This proves the bound, including for $a=0$. The proof applies to any subset on which the map is injective, and to an affine map by translation. It needs no injectivity on the hull.

The cover already bounds the binary dimension $r$ of $X$ by $P(1+\log_2(Pn))$. In fact the norm alone gives $r\le 8P^2\ln(4n)$ when $r>0$. To see this take a basis within $X$. On a uniform functional let $Z$ be the sum of the basis characters and $Y$ the sum over $X$. Then $\mathbb E ZY=r$, $\mathbb E|Y|\le P$, $|Y|\le n$. For $t=\sqrt{2r\ln(4n)}$ one has $\Pr(|Z|>t)\le 1/(2n)$ by independence. Thus $r\le tP+r/2$. The cover will serve a different purpose, allowing fast **public** transforms and bounded multiplicities on each region.

## What can be paid for after a pivot

Use [binary pivots](pivot.md#what-a-pivot-makes-visible) on the dephased table $A$, initially with zero bits. At width $z\le r$ the visible row labels $t_i=S X_i$ and column labels $x_j$ predict $B_{ij}=\chi_{t_i}(x_j)$ where $\chi_t(x)=(-1)^{t\cdot x}$. Both $A$ and $B$ in this notation have sign entries. In particular, on $X$ the bit of disagreement in any one column is a **linear functional**. This follows because any actual column is an evaluation on $X$ and any prediction is a combination in bits of the pivot columns. Any discrepancy increases pivot rank. Resolve duplicate labels on either side by reading both actual lines, since all actual rows and all actual columns are distinct.

When the visible row labels are distinct apply [the cover algorithm](charts.md) to $I$ with bound $P^2$. Each image of a promised space contains the image of its intersection with $X$, a set with at least $n/P$ points and norm at most $P^2$ by affine restriction and the lemma. We obtain a known list of regions $W$. On each use coordinates $t=t_b+L_b y$ for $y$ ranging over a group $G$ of size $N=|W|$ with $L_b$ injective. Write $I_b$ for the internal labels actually present. Then
$$
           B_{ij}=\eta_j\chi_{y_i}(p_j),\qquad
           \eta_j=\chi_{t_b}(x_j),\quad p_j=L_b^\top x_j
$$
on that region. Here $I_b$ includes **every** point there, even if represented elsewhere too. Its indicator norm is at most $P^2$ by restriction. All formulas are local to the region.

This gives a near-linear circuit for $B$. Place signed inputs at the $p_j$, adding at repeats. Apply Walsh on each region and read every output from just its first covering region. The transposed circuit uses the reverse operations. Test $BB^\top=nI$ by applying it to the vector with entries $(4n+1)^i$. In any row the difference has integer coefficients of magnitude at most $n$ so the leading nonzero term dominates. A failing row allows finding a nonorthogonal partner by applying $BB^\top$ to the corresponding unit vector. Read both actual rows to obtain a discrepancy. The integers have $O(n\log(2n))$ bits up to the polynomial factors from the circuits. The packed input is local to the known predictions.

Thus we can assume $B$ is Hadamard. In particular each $p$ occurs at most $n/|I_b|$ times. For the raw submatrix on this region, all such columns are parallel, so its squared operator norm is at least the multiplicity times $|I_b|$, and at most $n$.

## Where to test

All the next choices of sets are in the proof. Let $S_0$ be the set of wrong rows, $s=|S_0|>0$. The column disagreement sets are $C_j$. A basis of the binary discrepancies uses at most $r$ columns and their union sees all $s$ rows. Pick $j_*$ with $|C_{j_*}|\ge s/r$. Take an integer $K\ge4$ bounding $P^2,r$, the number of returned regions and each $N/n,n/|I_b|$. It can be taken polylogarithmic, using the dimension bound instead of the true rank. Put
$$
          \Gamma=K^4 H(K),
$$
rounded up, with $H$ from the [dense intersection lemma](indicator.md#obtaining-a-dense-piece-for-analysis).

Restrict $C_{j_*}$ to one true covering space and one visible region $W$ so that at least $s/K^3$ rows remain. In the true coordinates the remainder is a restriction of $X$ by affine equations, including disagreement and the preimage of the visible region. In the internal visible coordinates the resulting indicator has norm at most $P^2$ by the injective observation lemma. Use the dense intersection lemma there. Intersect with $Y=y_0+U$ and call the resulting set of internal labels $Z$, also identifying it with the physical rows. We have
$$
             s/\Gamma\le d=|Z|\le u=|U|\le s .
$$
The indicator of $Z$ and that of $Z\cap C_j$ for every $j$ still have norm at most $P^2$ in the visible coordinates. Indeed the further equations are affine in the true coordinates. In those coordinates the same sets have norm at most $P$.

Form
$$
                v=\frac1d\sum_{i\in Z} A_{i j_*}\frac{A_i-B_i}{2}.
$$
Then $v_{j_*}=1$. Exactly as in the [real rank argument](realrank.md#a-vector-concentrated-on-few-columns),
$$
 v=\sum_{i\in S_0} c_i B_i,\qquad
 1\le\sum_i|c_i|\le\sqrt\Gamma,\qquad
 \frac1d\sum_{i\in Z} c_i B_{i j_*}=\|v\|^2/n\ge 1/s .              \tag{1}
$$
Indeed $v$ is orthogonal to the unchanged rows, has norm at most $\sqrt{n/d}$, and $1=|v_{j_*}|\le\sqrt{s/n}\|v\|$. Taking squared norms of the two signed row averages defining $2v$ gives the last identity since $A_{i j_*}=-B_{i j_*}$ on $Z$.

Here is the new use of **two different** coordinate systems. We have
$$
                         \|v\|_1\le n\Gamma^4/u.                    \tag{2}
$$
For the average involving the $A_i$, use the true space containing $Z$. It has at most $Pn$ positions, each restricted frequency occurs at most $P$ times by the same operator bound on the $n/P$ or more true rows, and $\|1_Z\|_{\mathcal A}\le P$ there. Multiplying by the anchor-column sign translates the frequency and introduces at most an overall sign. Thus the sum of absolute values is at most $P^3 n/d$. For the $B_i$ average use the visible space with the opposite anchor signs, giving at most $K^3 n/d$. This proves (2). No alignment of the two column labellings is required.

## Extending just the visible projection

Define on the local group $G$
$$
        h(x)=\sum_{i:t_i\in W} c_i\chi_{y_i}(x),\qquad
        g(x)=\frac1d\sum_{y\in Z}\chi_{y+y_0}(x+p_{j_*})
$$
with $c_i=0$ on unchanged rows. By (1), $\|h\|_{\mathcal A}\le\sqrt\Gamma$ and
$$
      \eta_{j_*}\mathbb E_x g(x)\chi_{y_0}(x+p_{j_*})h(x)\ge 1/s .
$$
The function $g$ is constant on each coset of $U^\perp$ and has mean absolute value at most $K/d$. Some coset average of $\chi_{y_0} h$ therefore has magnitude at least $d/(Ks)\ge\Gamma^{-2}$. Use every dyadic $u\le N$ and the [base point construction](moving.md#base-points-on-every-possible-coset) with bias $\Gamma^{-5}$ in this region. Each choice gives $u$ base points. For one choice a point $x$ satisfies $|h(x)|\ge1/(2\Gamma^2)$. This uses a map bijective on $U$ and the bias estimate on the resulting affine images of the shifts.

Write $\lambda=\widehat{1_{I_b}}$ in $G$. Since $c_i=B_i\cdot v/n$,
$$
              h(x)=\frac{N}{n}\sum_j\lambda(x+p_j)\eta_j v_j.       \tag{3}
$$
Compute $\lambda$ by public Walsh transform. Keep shifts $q$ with $|\lambda(q)|\ge u/(N\Gamma^{10})$. By (2) the pointwise omission costs at most $\Gamma^{-6}$. There are at most $\Gamma^{11}N/u$ retained shifts $Q$. Skip empty lists.

Distribute repeated columns into at most $K$ slots per label, padding missing slots with zeros. For each set of base points $X_0$ and slot take one small common multiset from $Q$ with weights $N|\lambda(q)|$. Require empirical errors at most $\Gamma^{-12}$ on all the functions
$$
         q\longmapsto \operatorname{sgn}(\lambda(q))\eta_j B_{ij},
     \qquad i\le n,\quad x\in X_0,
     \quad j=\text{column in the slot at }x+q,                       \tag{4}
$$
using zero when missing. Here $i$ ranges over **all** physical rows, including other regions.

This is possible in charged near-linear work. Use the [same bisection with odd powers](moving.md#simultaneous-sampling-at-many-base-points), with all $n|X_0|$ tests. Its existence proof only uses entries in $[-1,1]$. For the charge, pack the index $i$ and sum the lists indexed by $x$ **inside** the packed calculation. For clarity one can use the [integer residue implementation](../kh-sprint-2026-12-19/h1/factor-codes.md#substituting-row-bits-in-a-residue-calculation). Precompute all column codes of $B$ using the visible binary labels. In each of the two linear sums for a given $x$ in the comparison use the code of the corresponding $j$, the signs in (4) and the indicated integer coefficients. Form the odd power and product, sum on $x$, then reduce once and decode the $n$ integers. Sum those to compare, clearing the two half-weights. All these computations are public.

There are $\widetilde O(n)$ terms since $|X_0||Q|\le\Gamma^{11}N$. The total shift weight is at most $NK$ and the number of draws and the power are polylogarithmic. For example in the notation of the bisection, the scaled sum of centered terms has absolute value at most $2M NK$ per test, with $M$ the number of draws. A bound $N(1+2M NK)^{2k}$ suffices before summing the decoded answers for degree $2k$. Hence the residue sizes and code degrees meet the cited estimates, including $\widetilde O(n)$ bits per register and charged root division. This avoids any assumption that a row from another region is a character of the local labels.

Replace each retained slot sum in (3) by its empirical mean times the absolute kernel mass. By (1) and (4) the additional error is at most
$$
          (N/n) K^2\sqrt\Gamma\,\Gamma^{-12}\le\Gamma^{-8}.
$$
One empirical expression has magnitude at least $1/(4\Gamma^2)$. Its absolute coefficient sum on actual $v_j$ is at most $(N/n)K^2\le\Gamma^3$.
Consequently some sampled physical column has $|v_j|\ge\Gamma^{-6}$. Its discrepancy set meets $Z$ on at least $d\Gamma^{-6}\ge u\Gamma^{-7}$ rows.

Independently take all full-rank disperser maps on the internal row coordinates to $\log_2 u$ bits. At each sampled physical column probe the region's actual rows mapped to values of a multiset of bias $\Gamma^{-10}$ on those bits. For some map the restriction to $Y$ is bijective. There the indicator of $Z\cap C_j$ has norm at most $K$, so the density error is at most $\Gamma^{-9}$. One probe must hit. Zero bits use the sole value. Each parameter choice requires $\widetilde O(u)$ columns and $\widetilde O(N/u)$ rows. There are only polylogarithmically many parameter choices and successful pivots. This proves the bound.

If the orientation is unknown try both. Guard the pivot count by the dimension bound, require the cover algorithm to succeed, check the norms of the visible region indicators and enforce the multiplicity bound after testing the Gram. These suffice for the prices even on a wrong orientation. As in [trial comparison](offsets.md#deciding-between-trials), transpose predictions back if necessary and compare the saved sign circuits on powers of two, using a real row of the supplied table to reject a wrong one if their answers differ. In the promised orientation the sampling proof rules out returning a wrong table.

## Independent labellings with a sparse switched group

Let $\ell=3a$, $a\ge2$, $n=2^{\ell+1}$. On each block of three bits independently apply the permutation
$$
             (0,1,2,4,3,6,7,5)
$$
in input order, giving $\pi$ on $\ell$ bits. No nonzero parity of the output is a parity of the input. On three bits the vectors $\pi(3)+\pi(1)+\pi(2)$, $\pi(5)+\pi(1)+\pi(4)$, $\pi(6)+\pi(2)+\pi(4)$ are $7,4,6$, which are independent. Use a coset $T$ in $y$ with the first $a$ bits free, the next two bits one and all remaining bits zero. Use columns $(v,b)$, $b$ a bit. Take two sets of rows indexed by $y$ with sign exponents
$$
       y\cdot v,\qquad b+y\cdot\pi(v)+1_T(y)\pi(v)_1\pi(v)_2 .
$$
This is already dephased. The two groups are orthogonal by the last bit. In the second group the extra bit of the exponent cancels within either part. Across the parts, summing in a differing fixed coordinate of $\pi(v)$ gives zero.

The first group is a linear space of size $n/2$ and the second is inside an affine space of size $n$. Its bits are an affine function of $(y,1_T(y))$, injective there since the quadratic term is nonlinear in the coordinates $\pi(v)$. Its indicator norm is at most three, by taking a full copy at flag zero, subtracting the copy of $T$ there and adding the copy at flag one. Thus $P=4$ suffices.

A cover by polylogarithmically many parallel affine spaces of size $n\,\mathrm{polylog}(n)$ is impossible. In the first group some such space would meet at least $n/\mathrm{polylog}(n)$ points. In the unswitched part of the second group some such space would also meet that many. Their common direction would have to contain subspaces of dimension $\ell-O(\log\ell)$ in each of the two parity spaces. These parity spaces intersect only at zero, exceeding the dimension budget for the common direction.

Any contained affine flat through a switched row has size at most $4|T|$. Restrict it first to the second group using the column $(0,1)$, then to flag one in that group. Each restriction retains at least half. There are $2^a$ such exceptional points. On the column side, projection onto the zero and unit rows exposes $(b,v,\pi(v))$ injectively. Each three-bit graph has no affine flat of size eight since that would be the entire graph of an affine function. Thus a contained column flat has at most $2\cdot 4^a$ points. This separates the example from the [large contained-flat condition](../hs-pair/affine.md) on the whole axes even allowing polylogarithmically many exceptions. It does not claim that no other structured algorithm could solve this particular example.

The theorem still assumes a small indicator norm and enough dense regions. Orthogonality by itself does not enter the proof of either structural assumption. Removing the cover while keeping only the indicator norm would require addressing the cost of projecting back onto physical columns or avoiding that step.
