# Which simultaneous Fourier coefficients force a period?

The [two-bit argument](rank2.md) obtains a period from overlapping Fourier supports. Here is the exact limit of that inference for a single frequency of residual rank $r\ge3$.

Write a sign Hadamard on $k$ bits in the form
$$
 B[x,y]=(-1)^{x\cdot y+F(x)\cdot G(y)},\qquad F,G:\mathbb F_2^k\longrightarrow\mathbb F_2^r .
$$
At a nonzero shift $t$, suppose we know
$$
 c_u(t)=\sum_{y:u\cdot G(y)=1}(-1)^{t\cdot y}\ne0\qquad(u\in S)
$$
for a specified set $S$ of nonzero labels. These are unnormalized indicator coefficients. For the corresponding sign functions multiply them by $-2$.

**Criterion.** These assumptions alone force $t$ to be a period of $\ell\cdot F$ for some nonzero linear functional $\ell$ in every such instance precisely when the nonzero labels outside $S$ fail to span $\mathbb F_2^r$. The universal assertion ranges over all dimensions. The counterexamples use $k=2r$, have no nonzero common period on either side, have all coordinate pivot lines untouched and have binary rank $k+r$ after dephasing. In particular, $2^r-r$ simultaneous nonzero coefficients suffice. One fewer can fail.

## Forced direction

Orthogonality of rows $x,x+t$ gives $c_{F(x)+F(x+t)}(t)=0$, since the sum of $(-1)^{t\cdot y}$ is zero. Thus all differences belong to the complement together with zero. A nonzero functional killing the span kills every difference. Conversely, such a period is impossible when the differences span.

## Realizing the obstruction

Use indices modulo $r$ with $e_i$ the binary units. At $k=2r$ write $x=(a,z),y=(b,w)$ in halves. Set
$$
 Z_i=\{e_{i+1},e_{i+1}+e_i\},\qquad
 F_i(a,z)=a_i\,1[z\in Z_i],\qquad G_i(b,w)=(1+w_i)\prod_{j\ne i}b_j .
$$
The pairs $Z_i$ are disjoint since $r\ge3$. Consequently $F$ takes values in zero and the units. Each unit occurs. For $G$, choose $b$ missing just bit $i$ and $w=0$ to obtain $e_i$. Both maps vanish at zero and the $2r$ units, so the Walsh rows and columns of these pivots are untouched. The row labels $(x,F(x))$ span all $k+r$ bits by the unit evaluations and the image of $F$. The column labels do too, proving the claimed rank. A period of $F$ must preserve each $Z_i$ under its shift in $z$, hence has zero shift there and also in each $a_i$. The support of $G_i$ fixes $w_i$ and all $b_j$ for $j\ne i$, excluding every nonzero common shift of $G$.

To check two different rows, put $u=F(x)+F(x')$. For $u=0$ use Walsh orthogonality. If $u=e_i$ and $z,z'\in Z_i$ then $a_i\ne a'_i$ and the row product sums to zero over $b_i$. If $u=e_i$ and one row lies outside $Z_i$, the other lies inside and $z+z'$ is outside $\operatorname{span}(e_i)$. A differing bit kills the sum over a $w_j$ with $j\ne i$. Finally, for $u=e_i+e_j$ with $i\ne j$ the two $z$ labels belong to the two different pairs. Their difference cannot belong to $\operatorname{span}(e_i,e_j)$, since otherwise the two affine lines would intersect. Again an unused $w$ bit kills the sum. This proves the Hadamard property.

Take $t=(\mathbf 1,0)$. The differences of $F$ are exactly zero and the $r$ units, so they span. For each nonzero $u$,
$$
 c_u(t)=(-1)^{r+1}2^{r-1}(\operatorname{wt}(u)-1).
$$
Indeed only the all-ones $b$ and those missing a single bit of the support of $u$ contribute. Exactly half the $w$ labels work in each case. The missing-bit terms have the opposite sign to the all-ones term. This realizes every permitted nonzero coefficient simultaneously.

If the complement of $S$ spans, choose invertible $L$ sending the units to a basis in that complement. Replace $F$ by $LF$ and $G$ by $L^{-\top}G$. This preserves the table and pivot lines. The new coefficient at $u$ is the old one at $L^{-1}u$, while the new differences still span. Only nonvanishing on $S$ is prescribed. The proof permits extra nonzero coefficients outside $S$.

## Exact supports with three residual bits

At order 64 the coefficients at $t=7$ for $u=1,\ldots,7$ in bit order are $(0,0,4,0,4,4,8)$. Both the dependent triple $(3,5,6)$ and independent triple $(3,5,7)$ fail to force a period. Five coefficients would suffice. The table has rank nine and 192 changes.

Even specifying zeros everywhere else does not rescue the inference at $r=3$. After a basis change assume the missing labels include $1,2,4$. Keep $F$, and let $G_i$ depend only on $h_i=b_{i+1}+2b_{i+2}+4w_i$. At $h_i=3,5,6,7$ set its values to the low-to-high bits of $m_i$ and elsewhere to zero. The orthogonality argument above still applies, and the units are untouched. Each mask below has odd weight so the corresponding three-bit support has no nonzero period. In particular each $G_i$ depends on $w_i$, a variable unused by the other components, proving linear independence. These projections cover all coordinates, excluding any common period.

| $(m_0,m_1,m_2)$ | $(c_3,c_5,c_6,c_7)$ |
| --- | --- |
| $(1,4,7)$ | $(0,0,0,0)$ |
| $(1,1,7)$ | $(4,0,0,0)$ |
| $(1,1,4)$ | $(4,-4,0,0)$ |
| $(1,2,13)$ | $(-4,4,-4,0)$ |
| $(1,2,11)$ | $(-4,8,0,4)$ |
| $(1,1,1)$ | $(4,4,4,8)$ |

These are the six possible support types up to a change of basis. Any distinct pair is independent. Triples are dependent or independent. An admissible four-set has a basis as complement. The [replay](frequency_check.py) sums the indicators on all 64 labels and also checks the general construction at rank four. Run `python3 -B frequency_check.py` in this directory.

This obstructs a local proof at rank $k+3$. Conditions coupling several frequencies, coefficient sizes or additional restrictions on the residuals might do more. There is no lower bound here on selection time or probes.
