# A linear gap after a near-linear prefix of actual observations

The [four-slice construction](marker.md) gives one versus linearly many additional probes, but its prefix is quadratic. We retain that gap with **$O(d\log d)$ initial scalar reads**. The key is to propagate one sign decision to many copies using orthogonality. The mask is certified for every completion, with **no promise on the sign Hadamard beyond the observed entries**.

For all sufficiently large dyadic $d$ there is a single zero-one input supported on $\Theta(\log d)$ positions and a realizable $O(d\log d)$ transcript with the following property.

* One more scalar read outside the support gives a mask with normalized raw peak at most $\sqrt2$.
* If all further reads must be on the support, at least $d/128$ additional reads are necessary in the worst case for the [HS peak](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), even with unlimited computation.

In particular every optimal next read has input weight zero. This separates the costs **remaining at a transcript**. It gives no lower bound larger than the cost of the prefix and does not require that a selector ever visit this transcript.

## The observed cells

Retain the [notation and basis](marker.md#the-transcript) $a=(t,b,c,h)$, $N=16n$, $g,u,p_j,q_j,f,F,R$ there. Choose $n$ the least power of four at least $16\ln(4d)$. Use
$$
              L=d/(64n),\qquad z=0,\ldots,L-1,\qquad z_*=L-1.
$$
For large widths $L$ is an integer power of two. The physical rows are $(k,z,a)$, with the same four slices $k=(k_1,k_0)$ in binary. Write $\chi_{xy}(k)=(-1)^{x k_1+y k_0}$ and $w_l(z)=(-1)^{\operatorname{bit}_l(z)}$, indexing from bit zero. In an argument $z+1$ use cyclic **integer** addition modulo $L$, including carries.

1. For each slice basis element $D$ outside $R$, read all four columns
   $$
        D(a)\chi_{xy}(k)(-1)^{x1_{\{z=z_*\}}},\quad x,y\in\{0,1\}.
   $$
2. Read the all-ones column. For each $0\le l<\log_2 L$ read four columns
   $$
         g(a)\chi_{xy}(k)w_l(z+x),\quad x,y\in\{0,1\}.
   $$
3. On $2n$ active columns and one marker use the same partial reads as [steps 2 and 3](marker.md#the-transcript) in **every** copy $z$. The input is one precisely on those $2n$ columns.

These are disjoint column assignments. All other entries are left free. Reading even all cells in these columns would cost $O(d(n+\log L))$. The specified labels and signs can be generated with $O(d\,\operatorname{polylog}d)$ work by the formulas.

## The marker is forced globally

For a partially observed column write $v_{k,z}$ for its vector in slice $k$ and copy $z$. For $k=2,3$ these lie in $\operatorname{span}R$ by the observations. Orthogonality to step 1 therefore gives, separately for $k=0,1$,
$$
       \sum_z v_{k,z}\in\operatorname{span}R,\qquad
       v_{k,z_*}\in\operatorname{span}R.                           \tag{1}
$$
Indeed varying $y$ separates the first two slices. Taking $x=0$ gives the sum, and subtracting the relation at $x=1$ isolates twice the distinguished copy.

Apply (1) to the marker. On each of its first two slices the copy at $z_*$ must be $f$ or $g$ by the [one-copy argument](marker.md#what-orthogonality-forces). Fix one such slice. Let $\mu_z$ be its marker mean over $a$. At every $z$ all positions with $f=1$ are observed positive. Hence $0\le\mu_z\le1$, with equality at the ends exactly for the complete slices $f,g$ respectively. In particular $\mu_{z_*}$ is an endpoint.

In step 2 the contributions of slices 2 and 3 vanish since their marker values are constant in $z$ and each $w_l$ is balanced. Varying $y$ again separates the first two slices. Thus for the chosen slice we have
$$
       \sum_z w_l(z)\mu_z=\sum_z w_l(z+1)\mu_z=0
          \qquad(0\le l<\log_2 L).
$$
Subtract. The two equal-sized sets
$$
      \{z:z+1\equiv 2^l\bmod 2^{l+1}\},\qquad
      \{z:z+1\equiv 0\bmod 2^{l+1}\}
$$
have equal sums of means. The second set at the largest $l$ is just $z_*$. In descending order, whenever the entire second set has the same endpoint value, so must the first. Their union gives the next second set. It follows that every copy has the same complete marker slice. For $L=8$ the pairs of sets are $\{3\},\{7\}$ then $\{1,5\},\{3,7\}$ then the even and odd indices. The argument would fail starting at an interior mean.

Orthogonality to the all-ones column now forces one $f$ and one $g$. The single marker read at $k=0,z=z_*,t=h=0,b=1,c=0$ distinguishes $M_0$ from $M_1$.

## Why the mask works on every completion

Suppose the marker is $M_i$. On slices $k=0,1$ of an active column $j,v$ factor out its known sign $(-1)^{kv}$. The mean over copies differs from $p_j$ by a multiple of $p_j+q_j$, since the difference lies in $\operatorname{span}R$ by (1) and is supported where $p_j=q_j$. The one-copy invariance proof uses only those two conditions. On slice $i$ this multiple must vanish. Indeed in the marker inner product only this slice can contribute and $\langle q_j,f\rangle\ne0$. A mean of signs equal to the base sign forces every summand to equal it. Hence slice $i$ is completely fixed.

On slice $1-i$ the inner product of the two active columns of each pair must be its original $\pm LN$, since all other entries of the pair are fixed. This extreme value forces the same pointwise relation everywhere. These entries need not have been reconstructed. The mask with signs $F(j),(-1)^iF(j)$ on pair $j$ therefore cancels this slice exactly, and the fixed slices have peak at most $2\sqrt n$ by the [bent calculation](marker.md#what-orthogonality-forces).

## Why every independent change is available

For either $M_i$, independently for **every** $z,j$ on slice $1-i$, we may replace $p_j$ by $-q_j$ in both members of that pair, retaining the slice factors. Here are full completions verifying the independence.

* Complete the outside-$R$ columns by multiplying all step 1 columns by every Walsh character on $z$ including the constant. For fixed $z$ the four signed slice characters are orthogonal. Distinct $D$ are orthogonal on each slice. This fills $4L(N-|R|)$ dimensions.
* Complete the nonconstant step 2 columns by using every nonconstant Walsh character at $z+x$. For different $(x,y)$ use slice orthogonality, and otherwise use orthogonality after permuting $z$. These $4(L-1)$ columns span, independently on each slice, all multiples of $g$ with zero mean in $z$.
* The remaining space on each slice has a sign basis of size $1+L(|R|-1)$. Take $g$ constant in $z$. In each copy take the [one-copy basis for this mode and these switches](marker.md#realizing-all-independent-choices) other than $g$. Order it so that the designated active vectors occupy fixed indices across $z$, likewise $f$ or $u$ where used. For each index stack the corresponding vectors over $z$, with all $L$ Walsh modulations on $z$. Orthogonality follows first within each copy, then from the modulations. The unmodulated choices supply exactly the desired active vectors, with arbitrary prescribed switches. Use the same two successive joins as in the one-copy completion. They match the marker, all-ones and both active columns of each pair. This fills the remaining $4(1+L(|R|-1))$ dimensions.

For the lower bound always answer by the unswitched active values. If $q$ further active probes are made, some copy has at most $q/L$ touched pairs. On the [two possible free slices](marker.md#the-cost-of-staying-on-the-support), equal and opposite mask signs respectively contribute. Choosing the mode and switches in that copy gives raw peak at least $n-q/L$. Consequently
$$
       q\ge L\big(n-\sqrt{4n\ln(4d)}\big)
          \ge Ln/2=d/128 .
$$
The prefix and observations are identical on the two extensions until the selector obtains enough information. All off-support information used **after** the prefix is one genuine table entry.
