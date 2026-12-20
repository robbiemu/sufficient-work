# One agreeing column bounds every local quotient

In the notation of [the common-column test](common-column.md), let $B$ be a sign Hadamard supplied by scalar reads in known Walsh coordinates on $G=\mathbb F_2^k$, $d=2^k$. At each changed row $x$, its disagreements with $W$ comprise $b_x$ distinct cosets of $V_x^\perp$. Write $m_x=|V_x|$, $F_x=x+V_x$, $h_{xz}=|F_x\cap F_z|$ and $\rho_x=b_x/m_x$. Assume known positive integer bounds $b_x\le b$ and $h_{xz}\le h$ for distinct changed rows. The subspaces and cosets are hidden.

**Claim.** If $B$ agrees with $W$ on some whole column, every changed row has
$$
 m_x\le 2 h b^3.
$$
The column need not be supplied. Put $R=\min(d,2hb^3)$. One nonadaptive batch of $O(dR\,\mathrm{poly}(k+1))$ scalar probes and that much deterministic setup suffice to recover an exact linear circuit for $B$ of size $S=O(d(k+1+R))$. This gives near-linear time for [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) when $h,b$ are polylogarithmic in $2d$. It is a promise result about a known center.

## An incoming entry for each row

Let $U=BW^\top/d$ and let $w$ be an agreeing Walsh column. Orthogonality gives $Uw=U^\top w=w$. Since $U_{xx}=1-2\rho_x$, each changed $x$ satisfies
$$
 \sum_{z\ne x}(U_{xz}+U_{zx})w_z=4\rho_x w_x\ne0.
$$
Let $J$ be the nonempty set of indices in this sum with $U_{xz}+U_{zx}\ne0$. The squared norms of row and column $x$ are equal and terms outside $J$ cancel. Hence
$$
 \sum_{z\in J} U_{zx}^2=\sum_{z\in J} U_{xz}^2>0.
$$
Choose $z\in J$ with $U_{zx}\ne0$. This is a changed row. The [paired inequality](common-column.md) applies to every such pair, giving $\min(m_x,m_z)\le2h_{xz} b_x b_z$.

By Fourier quantization $|U_{zx}|\ge 2/m_z$. Conversely $U-I=B(W-B)^\top/d$ bounds it by $2\rho_x$. Thus $m_x\le b_x m_z$. As $b_x\ge1$ we obtain
$$
 m_x\le b_x\min(m_x,m_z)\le 2h_{xz}b_x^2 b_z.
$$
The order-eight example in the common-column test attains the bound at every changed row with $b=1,h=2$. Without an agreeing column the first sum need not be nonzero. For example, changing the sign of a whole row gives a diagonal $U$.

## Recovery by shifted restrictions

This step works whenever each function $f_x(y)=B[x,y]W[x,y]$ has Fourier support inside some linear subspace of size at most $R$. Periodicity gives this with $V_x$ on changed rows. On an unchanged row take the zero subspace. Put $r=\lfloor\log_2 R\rfloor$. By [Theorem 1 of the rank disperser draft](../../../drafts/rank-dispersers-and-hadamard-signing.tex), generate $\mathrm{poly}(k+1)$ maps $A:G\to\mathbb F_2^r$ in polynomial time such that every $r$-space has an injective restriction of some $A$. This also works for smaller spaces by extension. For $r=0$ use the zero map alone, and for $r=k$ one may use the identity alone.

For all listed $A$, all $u\in\mathbb F_2^r$ and every shift $t$ equal to zero or a coordinate vector of $G$, read column $A^\top u+t$ in full. For each row take the normalized Walsh transform in $u$. Writing $c_v$ for the original normalized Fourier coefficients of $f_x$, the resulting coefficients are
$$
 c_{A,t}(a)=\sum_{v:Av=a} c_v(-1)^{v\cdot t}.
$$
Choose, separately at each row, a map maximizing the number of nonzero $c_{A,0}(a)$. This number is at most the true support size and reaches it for a map injective on the containing subspace. Consequently the chosen map has no collisions among true support elements. Each observed nonzero coefficient at $a$ equals exactly one $c_v$, and its shifts by the coordinate vectors reveal all bits of $v$ by sign changes. This includes constant rows and $k=0$. The probes, address generation, Walsh signs, transforms and decoding cost $O(dR\,\mathrm{poly}(k+1))$ operations in total. The coefficients are dyadic and zero tests are exact.

Apply one full unnormalized Walsh transform to a vector $p$. Since $W[x,y](-1)^{v\cdot y}=W[x+v,y]$, the circuit then forms $(Bp)_x=\sum_v c_v(Wp)_{x+v}$ from at most $R$ terms. This proves the circuit bound, including wiring. In the exact-real model of [the circuit selector](circuit.md), with its large integer registers, the time to obtain a shared mask for $m\ge1$ real bank rows is
$$
 O\big(dR\,\mathrm{poly}(k+1)+(S+md)\,\mathrm{polylog}(4md)\big).
$$
It guarantees $\|(B/\sqrt d)\operatorname{diag}(s)p_i\|_\infty\le\|p_i\|_2\sqrt{2\ln(4md)/d}$ for every bank row. Returning the exact transforms adds $O(m(S+d))$. No fast reconstruction of arbitrary supplied Hadamards follows.
