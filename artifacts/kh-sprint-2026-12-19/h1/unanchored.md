# Recovering sparse row changes near Walsh without an agreeing column

In known coordinates let $G=\mathbb F_2^k$, $d=2^k$, $W[x,y]=(-1)^{x\cdot y}$ and $B$ be a sign Hadamard given by scalar reads. Let $\Delta=(W-B)/2$, $Q=\Delta W^\top/d$ and $E$ the binary change indicator. Assume each changed row $x$ has $b_x\le b$ distinct cosets of $V_x^\perp$ as its disagreement set. Put $F_x=x+V_x$, $m_x=|V_x|$ and assume $|F_x\cap F_z|\le h$ for distinct changed rows. The subspaces, cosets and changed rows are hidden. Supply positive integer bounds $b,h$ capped at $d$. Take $V_x$ minimal by shrinking to the span of the Fourier support of $E_x$, which only decreases $b_x,m_x$ and intersections. Indeed the old cosets merge into entire cosets of the full period space.

**Claim.** Without a distance promise or an agreeing column, one nonadaptive batch and $d\,\mathrm{poly}(b,h,k+1)$ deterministic work recover a short description of all rows. In the [exact-real convention](scan.md#statement) a shared mask meeting H1 and an enclosure certifying it then cost $md\,\mathrm{poly}(b,h,\log(4md))$ in total. Thus polylogarithmic bounds on both parameters suffice. This is a promised family. The theorem does not assert fast exact transforms in the unanchored case.

The proof samples whole row descriptions at several scales. Reciprocity determines the Fourier coefficients of other rows on enough addresses to decode their changed cosets.

## 1. The only rows needing reciprocity

Write $\rho_x=Q_{xx}=b_x/m_x$ on changed rows and zero on the rest. From $Q=-B\Delta^\top/d$ and the definition,
$$
 |Q_{xz}|\le\min(\rho_x,\rho_z),\qquad Q_{xz}=\widehat E_x(x+z).
$$
Use uniformly normalized Walsh coefficients. Each nonzero entry has magnitude at least $1/m_x$. If any off-diagonal pair incident to $x$ has $Q_{xz}+Q_{zx}\ne0$, one such pair has $Q_{zx}\ne0$. Indeed the squared norms of row and column $x$ coincide because $I-2Q$ is orthogonal. Removing the diagonal and skew pairs preserves equality. By the [paired inequality](common-column.md) for this remaining pair,
$$
 \min(m_x,m_z)\le 2hb^2,\qquad 1/m_z\le\rho_x,\qquad m_x\le2hb^3.
$$
This implication uses no agreement. A changed row with $m_x>2hb^3$ has $Q_{xz}=-Q_{zx}$ for all $z\ne x$. In a nonzero pair at such a row the bounds both ways give $m_x/b\le m_z\le b m_x$.

## 2. Two sampling tools

Use the [linear rank disperser](dispersers.md). At each dimension a list of $\mathrm{poly}(k+1)$ subspaces is generated in polynomial time such that every subspace of complementary dimension has a complement on the list. This follows by transposing the maps for a full-rank system defining the given space. Include trivial dimensions explicitly.

**Certify a row at scale $s$.** For any integer $s\ge1$, in $s\,\mathrm{poly}(b,k+1)$ probes and operations we can report all changed cosets in a row if $m_x\le s$, and report nothing if the row is unchanged or $m_x>s$. The probes do not depend on the replies.

First run the [shifted restriction decoder](anchored-rows.md#recovery-by-shifted-restrictions) at capacity $\min(d,bs)$. Decode the indicator, setting aside inconsistent outputs. Keep only a nonempty union of at most $b$ cosets with minimal quotient of size at most $s$. This test is efficient. Span the proposed Fourier support, rejecting if too large. Invert on that quotient by the Walsh transform, checking that every value is binary and at most $b$ are one. Check all queried values. For $m_x\le bs$ the decoder is exact, as it is on an unchanged row.

For safety include a list hitting all affine systems of codimension up to $\min(k,\lfloor\log_2 s\rfloor+\lceil\log_2(b+1)\rceil)$, by enumerating the complement subspaces. If $m_x>bs$, a proposed changed coset maps onto more than $b$ points of the true quotient since its direction has codimension at most $\lfloor\log_2 s\rfloor$. Restrict it by $\lceil\log_2(b+1)\rceil$ independent coordinates of that image. Some pattern avoids all true changed cosets. The resulting affine flat is hit, contradicting agreement. Thus no false positive survives.

**Recover a sparse character sum.** There is a fixed sample $T\subseteq G$ of size $\mathrm{poly}(b,k+1)$ from which any sum of at most $b$ Walsh characters with arbitrary real coefficients can be recovered in that time. Construct linear maps $A$ by evaluating the polynomial with the frequency bits as coefficients at every element of a binary field of size the least power of two greater than $2b^2(k+1)$. Use binary coordinates for the output. The union bound over pairwise differences and the polynomial root bound ensure an injective map on any given set of at most $b$ frequencies. Use $T$ consisting of all $A^\top u$ and their shifts by individual coordinate bits. As in the shifted decoder, maximize the number of nonzero coefficients of the unshifted transform over $u$. Then read the individual frequency bits from the signs of the shifted ratios. This works also for zero and signed coefficients, dropping all zero terms. Field construction by trial division takes polynomial time in the field size.

## 3. Sample the other axis at every scale

First apply the row test at $s=2hb^3$ to every row. For each power $a=2,4,\ldots,d$, form a set $P_a$ of physical row addresses. Include $D+T$ for every listed complement $D$ at dimensions $k-\log_2 a$ and $k-\log_2 a+1$. For every $z\in P_a$ run the row test at $s=ba$. The number of rows tested per scale is at most $(d/a)\,\mathrm{poly}(b,k+1)$. All addresses, including the initial batch, can be generated in advance.

At scale $a$, enumerate the nonzero $Q_{zx}$ of certified rows $z$ there using their quotient transforms. Each gives at most $ba$ entries. Store the transposed list keyed by $x,z$, with a scale tag. Sort once for dictionary access. The full preparation costs $d\,\mathrm{poly}(b,h,k+1)$. In particular no individual neighbor list of a large **unsampled** row has been expanded.

Keep all rows ever certified. Fix an unresolved row $x$. An incoming nonzero from a certified row always witnesses a true change by the minimum bound on $|Q_{zx}|$. Its negative gives $Q_{xz}$ by Section 1. The diagonal cannot arise since $x$ was never certified.

Suppose $x$ is changed. At scale $a=m_x$ **all** its entries $Q_{xz}$ for $z\in P_a$ are obtained, filling gaps by zeros. Indeed $x$ cannot be in $P_a$ at that scale. For each other sampled $z$ giving a nonzero, $m_z\le b m_x$ and the row test certifies it. We do not need to recognize the correct scale at this point.

## 4. Recover the unknown scale and the changed cosets

On $F_x$ the function $z\mapsto Q_{xz}$ has the expression
$$
 Q_{xz}=m_x^{-1}\sum_{j=1}^{b_x}(-1)^{(z+x)\cdot y_j},
$$
with one representative $y_j$ from each changed coset. Thus it is a sum of at most $b$ characters in affine coordinates on this flat.

Consider any affine half $H$ of $F_x$ not containing $x$. The function is nonzero somewhere in $H$ by minimality of $V_x$. For a listed complement $D$ to its direction, let $\pi$ be projection along $D$ onto $H$. This is affine and onto. The pullback of the displayed sum is a nonzero sum of at most $b$ characters. Its samples at $T$ cannot all vanish by exact sparse recovery. Since $\pi(T)\subseteq P_{m_x}\cap H$, some observed incoming address is in this half. Thus the span of $x+z$ over **all** incoming nonzeros across the scales equals $V_x$. Otherwise a hyperplane of $V_x$ containing this span would have a missed opposite half. An empty incoming list means the row is unchanged because $m_x>2hb^3$ on any unresolved changed row.

Now $a=m_x$ is known. Project instead onto $F_x$ along a listed complement of dimension $k-\log_2 a$, computable by binary elimination. The transposed dictionary gives the full sample on $\pi(T)$ at this scale. Decode the pullback. For clarity, write $\pi(t)=x+P(t+x)$ with $P$ the projection onto $V_x$ along $D$. The recovered frequencies are $P^\top y_j$, with coefficients $(-1)^{x\cdot P^\top y_j}/m_x$. They are distinct because $\ker P^\top=V_x^\perp$. Each such frequency represents the corresponding changed coset since $P$ fixes $V_x$. Thus the output requires only $\mathrm{poly}(b,k+1)$ further work per row after processing the incoming lists.

## 5. Selection and boundaries

Use the [formula version of the residue algorithm](factor-codes.md#a-formula-version). The row features are its index bits, an active flag for each of at most $b$ cosets, and the coefficient and right-hand-side bits of at most $k$ padded affine equations per coset. For fixed column $y$ evaluate these systems by XOR and AND, OR the enabled memberships, and XOR with $x\cdot y$. Each formula has size $O((b+1)(k+1)^2)$ even counting repeated leaves. This proves the selection bound with setup charged. It avoids expanding a large Fourier support per row.

An initial successful row test at every change is sufficient in the [anchored case](anchored-rows.md). For a case requiring reciprocity in principle, an orthogonal $I-2Q$ with skew off-diagonals has exactly the same number of changes in every column. No agreeing column then exists if any entry changes. The [order-64 example](overlap_two_check.py) has $b=1,h=2,m_x=8$ with eight changes per column. Its quotient sizes exceed the cutoff of four. By contrast a single whole column flip has $F_x=G$ for every $x$, so $h=d$. This proof does not give a uniform near-linear bound on all inputs.
