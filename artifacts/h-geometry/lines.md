# Whole rows and columns, then one final batch

A deterministic selector may read up to $L$ **whole lines**, choosing a row or a column after each answer. It may then ask for any set of scalar sign entries simultaneously. It need only return a mask. Give it unlimited computation, the order $d=2^n$, one public input vector, the promise below and even the signs on all the row and column units and both axes through zero. Count just the scalar entries in the **last batch**. We take $L$ at most polynomial in $n$.

There are [binary networks](shuffle.md) with unknown linear row coordinates, arbitrarily permuted columns and at most **two occupied cuts** for which this model requires nearly $d^{3/2}$ last-batch probes to attain the [HS peak](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). All the freely supplied signs are those of ordinary Walsh. Put $K=L+n+1$. Let $P=2^p$ be the smallest power of two at least $64K^2$. In the physical column space fix a linear subspace $S_0$ of codimension $p+2$ and a hyperplane $H$ cutting it in half. For example make the first $p+2$ bits zero for $S_0$ and the last bit zero for $H$. Put $S_1=H\mathbin{\triangle}S_0$, of size $d/2$.

| One input | Necessary last-batch probes |
| --- | ---: |
| $1_{S_0}$ | $\Omega(d^{3/2}/(K\sqrt n))$ |
| $1_{S_1}$ | $\Omega(d^{3/2}/(K^2\sqrt n))$ |
| $\mathbf1+1_{S_1}/q$ for positive integer $q\le d^{1/2-\gamma}$, fixed $0<\gamma<1/2$ | $\Omega(d^{3/2}/(qK^2\sqrt n))$ |

These bounds are for all sufficiently large powers of two. The [finite cases](adapt.md#three-small-cases) separate discovery, mask selection and the role of odd counts. For $L$ of order $\log d$ the first bound is $\Omega(d^{3/2}/(\log d)^{3/2})$. Unlike the [fixed-round argument](../kh-sprint-2026-12-19/h1/hidden.md), the number of preliminary adaptive rounds can grow as any fixed power of $n$, but each selection has to be confined to one line. Scattered probes in more than one unrestricted batch are outside the model. The [three hidden Walsh stages](../kh-sprint-2026-12-19/h1/three-walsh.md) in fact give an adaptive near-linear solution on this family by grouping the bits at the two cuts.

## The construction

Use raw signs $(-1)^{M(y,x)}$ with exponents in the binary field. Let $b$ denote the input vector, $J_b=\sqrt{2\ln(4d)}\|b\|_2$ the target, and $\delta=1$ for an indicator, $\delta=1/q$ for the perturbation. Take $R=2^r$ the smallest power of two at least $32 J_b/\delta$. Then $n+K=o(R)$ and $PR=o(d)$ in all three cases. We prove that a final batch of size at most
$$
 c\,d^2/(PR),\qquad c=1/1024,                                      \tag{1}
$$
cannot suffice. Substituting $\|1_{S_0}\|_2=\sqrt{d/(4P)}$, $\|1_{S_1}\|_2=\sqrt{d/2}$ or $\|\mathbf1+1_{S_1}/q\|_2\le2\sqrt d$ gives the table.

Answer the preliminary queries as ordinary Walsh. The row list $A$ and column list $J$ include zero and all units, so each has size at most $K$. This fixes the last set $Q$ of requested addresses. We only need agreement **between completions** on $Q$. The answers there need not be Walsh.

Choose an invertible linear row map $Y=(Dy,Wy)$ with block lengths $p,n-p$. Use dual coordinates
$$
 x=D^\top a+W^\top l
$$
on columns. There are $N=d/P$ labels $l$. Write $\tau(l)$ for the last $r$ bits of $l$, with $R$ possible values. The last $r$ row coordinates vary along a subspace $V$ of size $R$, the kernel of the first $n-r$ coordinates of $Y$.

Choose the first $p$ forms so that $D$ is injective on $A$ and its row span meets $S_0$ only at zero. Indeed for a uniform invertible map, any distinct pair in $A$ collides with probability less than $1/P$. A union bound costs at most $1/128$. A nonzero linear combination of the first $p$ forms is uniform on nonzero vectors, so a union bound over $P-1$ such combinations costs less than $1/4$ for the second condition. Fix any successful map.

At each $l$ count the active columns, using $S_1$ for the perturbation. For $S_0$ the active columns have **distinct** labels $l$, because only $a$ varies at a fixed label. Thus $N/4$ labels have odd counts and $3N/4$ have even counts. This also holds for $S_1$, with the very same parities. The hyperplane meets each $p$-dimensional $a$-fiber in zero, half or all of its points, each even in number.

Choose a row coset $u+V$ disjoint from $A$ with at most $2|Q|R/d$ probes of $Q$ in it. A uniform coset meets $A$ with probability at most $KR/d=o(1)$ and has mean probe count $|Q|R/d$. By averaging over the remaining cosets this choice is possible. Write $T$ for the labels $l$ of physical columns touched there. We have $|T|\le 2cN$ by (1).

## Hiding the output groups

Let $J'$ be the labels of columns in $J$. Choose $C$ of size $R/8$ among the last-bit strings avoiding $\tau(J')$, possible since $K=o(R)$. There are $N/8$ output labels with suffix in $C$. Choose a permutation $\pi$ of the $N$ labels fixing $J'$ pointwise. For each $t\in C$ give the $N/R$ output slots with suffix $t$ exactly one odd source label and $N/R-1$ even ones. All chosen source labels must be distinct and outside $T\cup J'$. There are enough from both parities because we excluded at most $2cN+K$ and need at most $N/8$ of either. The remaining labels can be matched arbitrarily subject to the fixed points. Consequently,
$$
 \tau(\pi(T))\cap C=\varnothing
 \quad\text{and}\quad
 \#\{x\text{ active}:\tau(\pi(l))=t\}\text{ is odd for every }t\in C .
$$
We used freedom to permute the entire label, including its middle bits. Preserving the middle bits would require controlling how the probes are distributed within each smaller group.

Take $h$ with $h(Dy)=Wy$ on $A$, possible by injectivity. Define
$$
 M_e(y,x)=y\cdot x+(Wy+h(Dy))\cdot(l+\pi(l))
             +1_{\{y\in u+V\}} e_{\tau(\pi(l))},                        \tag{2}
$$
where the bits $e_t$ for $t\in C$ are arbitrary and the others zero. In hidden column coordinates $X=(a,j)$ with $j=\pi(l)$ this is the dot product $Y\cdot X$ plus
$$
 h(Dy)\cdot(\pi^{-1}(j)+j),\qquad
 1_{\{y\in u+V\}}e_{\tau(j)} .
$$
These are legal cuts at $p$ and $n-r$. Membership in $u+V$ depends only on the first $n-r$ row bits. In particular this is a sign Hadamard, as a composition of three Walsh stages with intervening diagonal signs.

Both additional terms in (2) vanish on every preliminary row by interpolation and avoidance. They vanish on every preliminary column by the fixed labels and the choice of $C$. This preserves dephasing and both sets of unit labels. The last term vanishes on $Q$ by the restriction on $T$. Hence a deterministic selector returns the same mask for every $e$, even when the preliminary lines were chosen adaptively.

On row $u$, each $t\in C$ contributes up to sign an odd sum of unit signs for the indicator. For the perturbation the contribution is $z_0+z_1/q$ with $z_0$ even since each whole group has size $d/R$, and $z_1$ odd. In either case the magnitude is at least $\delta$. The unobserved bits can align these contributions with the sum from outside $C$. The resulting raw peak is at least $R\delta/8>J_b$. This applies the [independent range argument](amplification.md#the-direct-sum) within a single row. It is the step that turns a discovery obstruction into a mask obstruction.

## The separated cuts can be forced

There is a strengthening relevant to [the short interval algorithm](shuffle.md). We can require **every** presentation of the bad table with affine row coordinates to have interval width at least $n-r-p$.

First choose $\pi$ with an odd number of moved labels. The assignment into the $N/8$ output slots above is a partial bijection. Extend it on the union of its domain and range, fixing everything else. If the number moved is even, append a disjoint three-cycle outside that union and $J'$. This preserves every requirement since the reserved slots are already filled. Also fix one $e_t=1$ and then align the other terms with the new fixed sum. The peak is at least $(R/8-1)\delta>J_b$.

Consider $F(y,x)=M_e(y,x)+y\cdot x$. The space of column translations leaving $F$ unchanged is exactly the row span of $D$. Indeed, fix $Dy\ne Du$ so that the term involving $e$ vanishes. For a proposed column period, vary $Wy$ over its entire space in (2). The coefficient $l+\pi(l)$ must be unchanged. Its nonzero set has odd size, so it has no nonzero translation period. This proves the assertion.

The row directions along which $F$ has a difference independent of $y$ are exactly $V$. All of $V$ works by (2). For a direction outside $V$ take a column with $e_{\tau(\pi(l))}=1$. The difference of the last term is supported on exactly two cosets of $V$. It is nonconstant within at least one $D$-fiber, since each such fiber has $2^{n-r-p}>2$ cosets. The other difference depends only on $Dy$ so cannot cancel it.

Finally suppose an alternative presentation uses cuts in $[a',b']$. Translate its origins to zero and dephase as in [the binary argument](flags.md#finding-a-split). Its exponent has the form
$$
 y\cdot L_*(X') + g(Y'_{\le b'},X'_{>a'}),
$$
where $L_*$ is dual to the alternative row map. Evaluating on the physical unit rows gives $x=L_*(X')+c(X'_{>a'})$ for a function $c$, since those rows are ordinary Walsh. For a fixed suffix the possible $x$ therefore fill a coset of the first $a'$ row forms. The function $F$ is constant in $x$ there. Also $F=g(Y'_{\le b'},X'_{>a'})+y\cdot c(X'_{>a'})$ has constant differences along the kernel of the first $b'$ row forms. The two spaces computed above force $a'\le p$ and $n-b'\le r$, proving the width claim.

## Feedback confined to lines

There is a tradeoff if the algorithm can also ask for $L'$ adaptive whole lines and $q'$ additional adaptive **scalar** probes after the simultaneous batch, interleaved in any order. Assume $L'$ is polylogarithmic in $d$, and put
$$
 M=2(L'+1)+\lceil 64q'/R\rceil,\qquad MR\le d/2 .
$$
Now a batch of size at most $c\,d^2/(PRM)$ cannot suffice. In particular a polylogarithmic number of post-batch lines alone still leaves a lower bound of $d^{3/2}$ divided by polylogarithmic factors for either indicator.

To see this, take the $M$ least probed row cosets among those disjoint from $A$. There are $(1-o(1))d/R$ eligible cosets and their total query count is at most $|Q|$. The selected cosets together have at most $2M |Q| R/d$ probes. With the new budget the union of their touched labels still has size at most $2cN$. Choose $\pi$ by the same argument. Use the common replies with $e=0$ for the simultaneous batch and for all subsequent reads.

A post-batch row touches just one coset. A post-batch column can fix at most one $e_t$ for a given coset, and all post-batch columns together fix at most $L'=o(R)$ there. Among at least $M-L'$ selected cosets untouched by post-batch rows, some one has at most $q'/(M-L')\le R/64$ scalar reads. Use this coset for $u+V$ in (2), keeping every exposed bit zero. More than $R/16$ reserved bits remain free for large $d$. Fix one of them to one and align the others as before. The transcript and the width conclusion persist. In particular the replies generated with $e=0$ on these extra reads were always extendible to an admissible input.

## Limits

The simultaneous replies can reveal the hidden permutation or the affected row coset. Even one subsequent query chosen in a previously untouched part of that coset can distinguish some completions. A second unrestricted simultaneous batch of near-linear size is beyond the tradeoff above. With the exactly constant input, the sum in a group of even size can vanish, so the odd-count argument is unavailable. Neither this result nor the [unrestricted adaptive lower bound](half.md) disproves the general near-linear target.
