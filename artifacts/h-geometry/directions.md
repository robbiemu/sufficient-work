# Why learning all the directions is too strong

The [two-batch upper bound](twins.md#matching-the-probe-cost) uses differences of sampled row addresses to span a space of constant derivatives. Could an initial **scattered** batch reduce the needed difference list to polylogarithmic size? Even the smaller label space $S$ of [the dense decoder](dense.md) can defeat this requirement.

Use the one-cut widths and notation of [the twin-column example](twins.md). In particular $n=c+r$, $d=2^n=CR$, and $R$ is the first power of two at least $32\sqrt{d\ln(4d)}$. For any fixed first batch of at most $dL$ scalar probes with $1\le L\le\mathrm{poly}(n)$ and sufficiently large $n$, there are one-cut tables giving identical replies and identical unit labels of multiplicity two on their occupied half. For these completions, any **common** set of row addresses whose pairwise differences span $S$ *using differences lying in $S$*, for every completion, has size
$$
 \Omega(\sqrt{cC/L}).
$$
The same holds for the full common constant-difference space $K$. Yet a single known row suffices to assign the two columns in every occupied label throughout this family. The conclusion is about one proposed way to choose second probes. It gives no lower bound on general two-batch signing or on exact reconstruction.

## Several possible spaces

Use low-bit-first physical coordinates, $u=7$, $v=56$, and $H$ spanned by $u,v$ and the units of indices $6,\ldots,n-1$ (indices start at zero). Fix a space $W\le H$ containing $u,v$ with dimension $2r-n+4$. This is possible for large $n$. Then
$$
 \dim(H/W)=2(c-4),\qquad r-\dim W=c-4.
$$
View this quotient as two coordinates over the binary field of order $2^{c-4}$. The graphs of multiplication by different field elements intersect only in zero. Lift them to $r$-spaces $V_i\subset H$ containing $W$ with pairwise intersection exactly $W$. Keep
$$
 M=\left\lfloor C/(32L)\right\rfloor
$$
of the spaces.

For each $V_i$ at least $C-n-1>C/2$ cosets miss zero and all units. Averaging over those gives a coset $D_i$ with at most $2dL/C$ first probes in its rows. Across these choices at most $2MdL/C\le d/16$ physical columns have any probe on the union of the chosen rows.

## A common ordering

Use columns $(\lambda,\kappa)$ with $\lambda\in u^\perp$ and one bit $\kappa$. Define the two bits on physical rows by writing the low six bits as $w+\alpha u+\beta v$, with bits zero and three of $w$ clear, and ignoring the higher bits. Put
$$
 f_1=\alpha+\beta+[w=6]+[w=48],\qquad f_2=\beta+[w=48].
$$
Both vanish at zero and on all units. Start with exponent
$$
 \lambda(y)+\lambda(v) f_1(y)+\kappa f_2(y).
$$
For table $i$ add the bit
$$
 [y\in D_i]\,[\kappa=1]\,[\lambda|_{V_i}=0].
$$
There are $C$ affected column slots per table. Their union has size at most $MC\le d/32$ since $C\le R$. Use one common permutation putting all those slots on physical columns with no probe on the chosen rows. Keep the zero slot at physical zero. This makes the first replies common, including any arbitrary scattered probes, and the unit labels are the unchanged $\lambda$.

Each table is a one-cut table by [equation (2)](twins.md#independent-choices-at-a-common-row). For its space $V_i$, complement $u,v$ inside $V_i$ with directions supported on the high bits. The restrictions of $f_1,f_2$ along these directions do not change, and the new coset bit is constant on $V_i$-cosets. It modifies only one suffix's function. The anchors are already dephased.

## Exact spaces and the cheaper distinction

For a fixed $i$, the correction list at a label is empty outside $u^\perp$. Inside, let $h_j=(-1)^{f_j}$. At $\lambda|_{V_i}=0$ the list is
$$
 \{1,\ h_2(-1)^{[y\in D_i]}\}.
$$
At other occupied labels it is either $\{1,h_2\}$ or $\{h_1,h_1 h_2\}$. The exceptional list differs from the first ordinary list because the coset flip is nonempty. Both members of the second ordinary list are negative at $u$, unlike the constant member. Thus the exceptional list identifies exactly $V_i^\perp$. This is the period space of the multiset function, since it is also invariant under that space. A shift preserves any injective scalar code for these lists exactly when it annihilates every frequency of that code. Therefore the Walsh support of the code spans $S_i=V_i$.

All corrections have constant multiplicative difference along $V_i$. Taking the ratio of the changed second member with an ordinary $h_2$ gives a single coset flip. An ordinary $h_2$ occurs since $r>2$. A shift outside $V_i$ changes that ratio on exactly two of the $C>2$ cosets, so cannot have constant difference. This shows $K_i=V_i$ as well.

To span $V_i$ using differences in it, the images of the differences in $V_i/W$ must span that quotient. This requires at least $c-4$ differences in $V_i\setminus W$. These $M$ sets are disjoint, hence a row list of size $p$ must have $\binom p2\ge M(c-4)$. This proves the claim.

At row $v$, the exponent of every column is its bit $\kappa$, since $v\in V_i$ and $0\notin D_i$. The two slots can be distinguished without learning a basis. A proposed obstruction to signing would have to exclude such a shortcut.

## Small replay

Run `python3 -B artifacts/h-geometry/directions.py` at $n=10,r=4$. The four graph spaces use multiplication in the binary field modulo $X^2+X+1$. They intersect pairwise in $\{0,7,56,63\}$. Take cosets at offsets $18,20,22,34$ and the zero and unit lines together with $y=x,x+7$ on each physical column, where addition is binary. The script reserves 256 slots out of the 949 columns missing the selected rows in their probes. It checks all four Gram matrices and all 24,422 common probes. In each table the exceptional list occurs at 64 labels. Its periods and the common correction derivatives give $S_i=K_i=V_i$ of size 16, while the single row 56 still reveals $\kappa$. This is a finite test of the mechanism outside the asymptotic width regime.
