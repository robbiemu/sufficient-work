# Identifying a table from products and sharp masks takes adaptive batches

Let $A$ be one hidden labelled order-$t$ raw sign Hadamard, with $t$ dyadic. A deterministic algorithm must identify $A$ exactly. It fixes every request of a batch before receiving any reply in that batch. Computation is free. Allow the following requests, including during setup, with $M=A$ or $A^\top$ chosen separately on each request. Call an integer input bounded if its entries have magnitude at most $t^C$ for fixed $C\ge 1$.

* Read one entry for charge one, or get $Mx$ on a bounded integer input for charge $t$.
* For $nt$ get one common sign word $z$ for any bank of $n\ge1$ real inputs, with the [sharp HS guarantee](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
  $$
       \|M(x_i\odot z)\|_\infty\le\lambda\|x_i\|_2,\qquad
       \lambda=\sqrt{2\ln(4nt)} .
  $$
  On bounded integer inputs also get **both** $Mx_i$ and $Y_i=M(x_i\odot z)$. On those inputs one may additionally require, for a chosen band $P_i=\{p:h_i\le |(Mx_i)_p|\le 2h_i\}$ per input,
  $$
         \sum_i\sum_{p\in P_i} Y_{ip}^2
          \le (1+\eta)\sum_i |P_i|\|x_i\|_2^2 .                    \tag{1}
  $$
  Use $P_i=\varnothing$ for other inputs. The algorithm must succeed for every legal choice of masks. Identical requests, including orientation, bands and slack, can be required to get identical replies.

Write $L=\lceil\ln(128t^2)\rceil$. For $N\ge1$, $0<\eta\le1$ and $r\ge1$, at all sufficiently large $t$, **$r$ batches of total charge at most $tN$ cannot suffice** if
$$
                      (2NL^4/\eta)^{3^r-1}\le t .                 \tag{2}
$$
Indeed two surviving tables can differ just on a rank-one rectangle of area $t$. With $\eta=L^{-c}$ for fixed $c\ge0$, fixed $r$ requires charge $\Omega(t^{1+1/(3^r-1)}/L^{c+4})$. Near-linear charge up to polylogarithms requires at least $\log_3(\ln t/\ln\ln t)-O(1)$ batches. This includes the [band request](quotient.md) with $C=32$ and $c=300(b+1)$ for any fixed $b\ge1$, since $L^b\ge\lambda$ for the bank sizes in (2).

## Keeping a smaller table completely free

Adapt the [hidden child construction](../hs-flags/rounds.md#the-lower-bound) and the [Walsh substitution and subset argument](../hs-actions/mixed.md#a-minimum-switch-surviving-the-list). After each batch the transcript works for **every** order-$m$ sign Hadamard $X$ in the following family. There are disjoint row sets $R_i$ and disjoint column sets $S_j$, each of size $a$, with $ma^2=t$. On $R_i\times S_j$ the physical table is
$$
                  A_{uv}=\alpha_u\beta_v X_{ij}
$$
for fixed signs. Everything outside these blocks is fixed. Start with $m=t$, $a=1$ and positive signs.

Take $H$ the least power of two at least $a^2 NL^4/\eta$. We will pass to $k=m/H^2$ and multiplicity $aH$. Indeed after $q$ substitutions the squared multiplicity is at most $(2NL^4/\eta)^{3^q-1}$ by induction, since each step at most cubes the old squared multiplicity and multiplies by $(2NL^4/\eta)^2$. Thus (2) guarantees $H^2\le m$ at each step and $k$ is a positive integer.

In the incoming batch there are at most $N$ input vectors in all. For real inputs without product replies use integer proxies obtained by rounding $t^3 x/\|x\|_2$ coordinatewise, using zero for zero. Keep integer inputs requiring products unchanged. In this step $x$ denotes the resulting integer vector. On the column side form the directions
$$
           d_j=\sum_{v\in S_j}\beta_v x_v
$$
for forward inputs, and analogously on rows using $\alpha$ for transpose inputs. Include bank vectors. All entries are bounded by $t^{1+\max(C,3)}$. For the corresponding axis also assign each label mass $\sum_{v\in S_j} x_v^2/\|x\|_2^2$ for this input, zero for a zero input. Each mass list sums to at most one.

### Avoiding reads and heavy coordinates together

Each scalar read still depending on $X$ marks one cell of $X$. We need row and column pools each of size $4m/H$, with no marked cell between them and total mass at most $64/H$ in **each** corresponding list.

Start with rows of marked degree at most $4a^2N$, at least $3m/4$ rows since there are at most $tN$ marks. After choosing the row pool, forbid its neighboring columns. This forbids at most $16ma^2N/H\le m/4$ columns. Thus on each side we can start with at least $3m/4$ candidates.

Delete labels of mass above $B=8N/m$ in any corresponding list, losing at most $m/8$. Independently keep the remaining labels with probability $p=16/H$. With probability $1-o(1)$ at least $4m/H$ survive by the variance bound for a binomial of mean at least $8m/H$. For the surviving mass $V$ of any list,
$$
        \mathbb E e^{V/B}\le e^{(e-1)p/B},\qquad
        \Pr(V>4p)\le e^{-(5-e)p/B},
$$
by $e^u-1\le(e-1)u$ on $[0,1]$. Since $p/B=2m/(NH)\ge 2H/N\ge 2L^4$, a union bound works for all lists. Trim to the required size.

### Small pieces with zero signed sums

Let $w$ be the least power of two at least $100(C+5)NL$, so $w\mid H$ eventually. On either side extract $kH/w$ disjoint signed indicators of weight $w$, each perpendicular to every corresponding direction. There are at least $4w$ available labels until the last extraction, since $kH=m/H\ge H$.

Indeed on $u\ge4w$ available labels, color all $(w-1)$-sets by their direction sums. There are at most $(2wt^{1+\max(C,3)}+1)^N<3^{w/2}$ colors. If no two sets in a color meet in $w/2-1$ places, the matrix
$$
            \binom{|E\cap F|}{w/2-1}\bmod 2
$$
on this color is the identity. For intersection sizes from zero to $w-1$ only $w/2-1$ and $w-1$ give odd values, by expanding $(1+z)^j$ in binary modulo two. Factoring through incidence with $(w/2-1)$-sets bounds the color size by $\binom u{w/2-1}$. But $\binom u{w-1}/\binom u{w/2-1}\ge3^{w/2}$. Subtracting the indicators of a pair with the required intersection gives one piece.

Group $H/w$ pieces together to make each of $k$ groups on each axis. Use row indices $(i,f,p)$ and column indices $(j,b,q)$ of widths $k,H,H$ in
$$
                    W_k[i,j] W_H[f,b] W_H[p,q],
$$
where $W$ is raw Walsh. Replace $W_k$ by any order-$k$ sign Hadamard $T$ just where $p=b=0$. For two rows with $p=0$ their inner product on $b=0$ is unchanged by the Gram identity for $T$. Against a row with $p\ne0$ that contribution vanishes by summing over $q$. All other row products are unchanged.

Permute and sign the axes of this table to make it $X$, placing the groups at $p=0$ and $b=0$ with the signs of their pieces. This gives exactly the desired new family, multiplying old signs by the new signs. Every marked entry is fixed. In a forward product the coefficient of each variable $T_{ij}$ vanishes because the signed direction sum vanishes separately on each column piece. The row pieces give the same conclusion for transpose products.

## One sharp mask throughout the family

For each new bank request, on the input axis give one independent fair sign to **each piece**, shared by its $aw$ physical coordinates. Give every remaining physical coordinate its own independent fair sign. All signed products on the integer vectors, including proxies, are still fixed across the family for each draw. Taking independent signs just once per whole group could have tied too many coordinates.

For any output coordinate, the sum of squared coefficients on these independent signs is at most
$$
           (1+\delta)\|x\|_2^2,\qquad
           \delta=64aw/H=O_C(L^{-3}\eta).
$$
Indeed only the tied coordinates can increase this sum, by a factor at most $aw$ there by Cauchy–Schwarz. They carry at most $64/H$ of the mass. Thus the expected left side of (1) is at most its right side. The sets $P_i$ are fixed by the unsigned products.

We give details that allow the **same** word to meet (1) and the sharp peak. First, a centered quadratic $F$ on independent fair signs is nonpositive with probability at least $1/324$. A polynomial of degree $d$ satisfies $\|F\|_4^2\le3^d\|F\|_2^2$. Induct on the number of signs, writing the multilinear form as $U+\epsilon V$ in the last sign. Expanding the fourth power and using Cauchy–Schwarz bounds its squared fourth norm by $\|U\|_4^2+3\|V\|_4^2$, proving the induction. Hence for centered degree at most two,
$$
      2\mathbb E F_-=\mathbb E|F|\ge\|F\|_2/9
$$
by Hölder. Apply Cauchy–Schwarz to $F_-$, with $F=0$ immediate. Use this on the left side of (1) minus its mean.

Second, the probability that **any** nonzero input misses peak $\lambda-t^{-1}$ in units of its integer vector's norm is $o(1)$. Here the extra factor in the Gaussian tail matters. For any sum $S$ of independent fair signs with real coefficients of squared sum at most one and $G$ standard Gaussian,
$$
            \mathbb E(S-h)_+^3\le\mathbb E(G-h)_+^3 .
$$
Indeed for $f(y)=(y-h)_+^3$ and fixed $y$, the average of $f(y\pm\sqrt u)$ is convex in $u\ge0$. Its derivative is half the average of $f''$ on $[y-\sqrt u,y+\sqrt u]$, increasing by convexity of $f''$. Jensen applied to $u=c^2G^2$ replaces a sign of coefficient $c$ by a Gaussian of the same variance. Iterate, then add independent Gaussian noise to reach variance one by convexity of $f$.

Divide one output by $\sqrt{1+\delta}\|x\|_2$ to get such an $S$. Put $v=(\lambda-t^{-1})/\sqrt{1+\delta}$ and $h=v-1/v$. With $\phi$ the standard Gaussian density,
$$
         \Pr(|S|>v)\le 2v^3\mathbb E(G-h)_+^3
             \le 12v^3\phi(h)/h^4=O(e^{-\lambda^2/2}/\lambda).
$$
Use $\phi(h+y)\le\phi(h)e^{-hy}$ for $y\ge0$ and $v^2=\lambda^2+o(1)$ since $n\le N\le t$. Summing over $nt$ proves the claim. For real inputs the proxy divided by $t^3$ differs from the unit input in $\ell_1$ by at most $1/(2t^2)$. Both the norm change and the output error fit within the reserved $t^{-1}$, uniformly over all extensions.

Thus some draw works for the whole family. With no ties, no rounding and $v=\lambda$ the argument also gives existence on arbitrary tables. Choose separately on each new request and reuse earlier answers on repeats. All earlier replies remain legal by nesting. After the final batch take the free table to be Walsh or Walsh with one row negated. The lifted difference has rank one and support of size $a\cdot ma=t$ in the final parameters, proving (2).

## A small instance and a boundary

Take $k=H=w=2$ in the substitution at order eight. Sign the rows at $p=0$ by $(-1)^f$ and the columns at $b=0$ by $(-1)^q$, leaving all other signs positive. For $x=\mathbf1$, the active columns cancel in pairs even after signing by $z_{j,b,q}=(-1)^j$. Before signing the four rows with $i=0$ have magnitude four and the rest vanish. After signing the roles reverse, so the $[4,8]$ band has signed energy zero. Both products ignore $T$, although negating a row in $T$ changes eight entries. This illustrates cancellation independently of the asymptotic pool sizes.

Allowing exact signed products on **all** real inputs would destroy the bound. With $x_j=2^j$ the signed product together with the word determines every row by binary expansion. The result concerns direct requests on the hidden source. It leaves open the cost of producing an HS mask and identification with unrestricted adaptivity. Can stronger round bounds survive when requests use auxiliary supplied tables built from the source?
