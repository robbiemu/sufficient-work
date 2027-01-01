# An adaptive action obstruction for unrestricted final masks

In the aligned block layout of [profile](profile.md), take $B\asymp t\log^6 t$ dyadic, $d=Bt$, and positive outer row signs. Absorb the first flat input's signs. The other differs on a prescribed half of every block, indicated by the negative entries of the diagonal $D$. Each unknown raw order-$t$ sign Hadamard $A$ is independent. As in [action](action.md), allow one call to a block to give either a whole physical row or column of $A$, or $Cx$ for $C=A D A^\top/t$ and arbitrary integer $\|x\|_\infty\le t^c$, $c\ge0$ fixed. Calls can adapt and interleave across blocks. All other computation is free.

Write $W_k$ for raw Walsh, $W_k[e,x]=(-1)^{e\cdot x}$ with binary indices. The full matrix has blocks $M_{a',b'}=W_B[a',b'] A_{b'}$. For a returned sign vector $z$, the peak is $\max(\|Mz\|_\infty,\|MDz\|_\infty)/\sqrt d$, using $D$ also for the direct sum.

**Result.** At the widths below a deterministic strategy with at most $Bq/2$ calls in all has a compatible completion with actual normalized peak $\Omega(\log t)$ on its returned pair, **for arbitrary masks**. The sharp target is $\sqrt{2\ln(8d)}$. Charging each call its length therefore gives $\widetilde\Omega(d^{1+1/22})$ for sharp selection. This is a restriction on access. It leaves arbitrary scattered scalar reads and products through $A,A^\top$ open. Even a hidden permutation within each disagreement class matters.

Write $p=2^\ell$ with $\ell$ large and $W$ the least power of two at least $\ell$. Put
$$
 s=p^3,\quad m=2s,\quad N=p^5 W^4,\quad n=Ns,\quad
 t=2mn=4p^{11}W^4,\qquad q=\left\lfloor\frac{p}{32(c+4)\log_2 t}\right\rfloor .
$$

## Few coincident inner labels

Use the binary field $K$ of size $m$ and binary space $Z$ of size $s$. Take a linear surjection $\phi:K\to Z$ and linear bit $\tau$ nonzero on its two-element kernel. Write $\chi(a,j)=(-1)^{\tau(aj)}$. Physical rows are $r=(a,i,u,z)$ in $K\times\{0,1\}\times[N]\times Z$, with zero-based indices. Define
$$
 L_j(r)=(u,z+\phi(aj+i j^3)).
$$
Two different rows coincide on at most six $j$, since a nonconstant polynomial of degree at most three has at most three preimages of each of the two field values allowed by $\phi$. Equal $a,i$ and distinct $(u,z)$ never coincide. Use $H$ for the $s$ inner labels with $u=0$, and $R$ for all physical rows with $u=0$.

At each $j$ use two raw order-$n$ Hadamards $P_{j,i}$. Columns have latent labels $(j,b,x)$ in $K\times\{0,1\}\times\mathbb F_2^{\log_2 n}$. Set
$$
 A[r,(j,b,x)]=\chi(a,j)(-1)^{ib}P_{j,i}[L_j(r),x],\qquad D(j,b,x)=(-1)^b.
$$
For each $(b,x)$ separately permute the latent $j$ among the $m$ physical slots there. Even the physical $(b,x)$ can be public while the permutations and private bases stay hidden. A fixed relabeling matches any prescribed balanced $D$.

Let $O_i[r,(j,w)]=m^{-1/2}\chi(a,j)1_{w=L_j(r)}$ on rows of type $i$. This square matrix is orthogonal. For different $a$, the character cancels on the fiber of $\phi((a+a')j)$ left by summing over $w$. At equal $a$ the diagonal count suffices. It respects restriction to $H$ and $R$. Thus $A$ is Hadamard by the factors $O_i$, the $P_{j,i}$ and the order-two Walsh mixing on $b$. Use
$$
 U_j=P_{j,0}P_{j,1}^\top/n=I\qquad\text{or}\qquad U_j=I-2vv^\top/(4p)
$$
with $v$ a signed indicator on $2p$ labels in $H$ and $2p$ outside. Conjugating $C$ by the $O_i$ leaves at each $j$ zero diagonal blocks and both off-diagonal blocks equal to $U_j$. The hidden permutations do not affect $C$.

## Reserving reflections against later probes

Work up to $q$ calls per block. Keep on the $n$ inner addresses at each $j$ a growing list of integer labels. A $C x$ request appends the two vectors $\sqrt m\,O_i^\top x_i$ at $j$. A row request appends the indicator of its label $L_j(r)$. A column request appends nothing.

On any $6p$ addresses there is a signed indicator on $2p$, with $p$ of each sign, annihilating the labels. Indeed the $(2p-1)$-subsets have fewer than $2^p$ possible label totals since there are at most $3q$ coordinates bounded by $t^{c+1}$. If a class has no two meeting in $p-1$ indices, its matrix $\binom{|X\cap Y|}{p-1}$ modulo two is the identity by the power-of-two binomial rule. Factoring through the $(p-1)$-subsets bounds the class by $\binom{6p}{p-1}$, whereas $\binom{6p}{2p-1}/\binom{6p}{p-1}\ge2^p$. Subtract a colliding pair as in [action](action.md).

Sample the low addresses (outside $H$) independently with probability $1/(256q)$. Call a low address available if, conditional on its inclusion, with probability at least $1/2$ the sample contains such a relation through it. In any sample fewer than $6p$ members lie on no relation by applying the lemma to those members. Taking expectations, at most $M=3072pq$ low addresses per $j$ are unavailable. At an available address we can sample a relation through it by conditioning on success. Every other low address then has probability at most $1/(128q)$ to occur in that relation.

Call a physical low row bad when fewer than $m/2$ of its labels are available, ignoring any reservations. The bad set increases as labels are appended. Its size $l$ is at most $8M$ eventually. Indeed count these rows by their unavailable addresses at each $j$. The total multiplicity exceeds $lm/2$ when $l>0$, and the sum of squares is at most $lm+6l^2$ by the coincidence bound of the layout, as in [lists](lists.md). Cauchy gives $l^2m^2/4\le mM(lm+6l^2)$ and $M=o(m)$. Initially there are no bad rows. In fact every included low address lies on a relation whenever at least $2p$ low addresses are sampled, since there are no labels yet, and the conditional sample mean is much larger than $2p$ with variance no larger than its mean.

On each request consider its new labels before replying. For every newly bad row $r$, reserve **$p$ distinct fresh positions $j$** where its label was available under the *previous* labels. Reserve a reflection through that low label at each of them. Its two support parts are relations for the previous labels. Thus no earlier requested row label is affected and no earlier transformed product reply changes. A requested low row becomes bad at the latest on that request, by its new indicator.

Here is the protection against future observations. For each target $r$ choose the $p$ positions successively, uniformly among the eligible fresh $j$. There are at least $m/3$ choices at each step by the count below. At each position sample the low relation as above. Choose the high relation uniformly among $128q$ disjoint high relations, available by repeated application of the lemma since $s\gg pq$. Fix any set $S$ of at most $q$ physical rows. Count a position as lost if two different rows in $S\cup\{r\}$ collide, or if a label of $S\setminus\{r\}$ meets the reflection support. Conditional on all preceding draws the probability of loss is at most
$$
                18\binom{q+1}2/m+1/128\le1/64 .
$$
The first term pays for coincidences, the second for the other labels. Thus $p/4$ or more losses have probability at most $2^p64^{-p/4}=2^{-p/2}$ by a union over subsets of draws. There are at most $(t+1)^q<2^{p/4}$ choices of $S$. Fix good choices by enumeration. They work even for the eventual adaptive row set.

## Hiding the reserved positions

Use a pool $E$ of $p$ Walsh frequencies with no nonempty even subset of size at most six summing to zero, whose complement is covered by $O(\ell)$ affine binary spaces disjoint from $E$. Here is a short version of the construction in [flat](../hs-safe/flat.md). Use the graph on $x\in\mathbb F_2^\ell$ of $7\ell$ bits, each the product of two independent random linear forms, padding by zeros. Each gate failure has four affine tests fixing the two inputs and the wrong output. Each padding failure has one.

For distinct $x_1,\ldots,x_j$ summing to zero, $j=2,4,6$, the binary matrix $F=\sum_a x_a x_a^\top$ is alternating of rank at most four. The coordinate columns on these labels lie in the even subspace where the dot product has rank $j-2$. If $F=0$, adjoining the ones column gives a totally self-orthogonal column space of dimension at most $j/2$. The augmented rows span a space of dimension at most $j/2$ and each row has first coordinate one, giving at most $2^{j/2-1}<j$ possibilities, a contradiction. Thus $F$ has rank at least two. There are at most $2^{4\ell+6}$ choices of $F$ by writing $F=V G V^\top$ with four independent columns of $V$ spanning a space containing its image and $G$ alternating of order four (use a left inverse of $V$). A gate with coefficient vectors $a,b$ passes the relation exactly if $a^\top F b=0$, of probability at most $5/8$. Since $2^{4\ell+6}(5/8)^{7\ell}<1$ eventually, the pool exists.

Each $j$ is hidden or exposed. Initially all are hidden with provisional identity actions. Exposed positions have complete fixed tables and physical slots at every $(b,x)$, and cannot be reserved anew. On a column request in an unassigned slot expose one hidden position there. Cache duplicate requests. On a row request expose any still hidden position with a coincidence among distinct requested rows, and every hidden reflection meeting any requested label other than that of its own target. Include the new row in these tests. When exposing a position choose its slots among the still free ones, respecting any current column request, and complete its tables keeping the reserved action or using identity. On product requests use the current actions, including provisional identities.

The total number already reserved or exposed is at most $8Mp+q+6q^2=o(m)$ since exposures due to reflection supports use reserved positions. This verifies the supply of fresh choices. For an individual target fewer than $p/4$ of its positions can be exposed by row conflicts and at most $q=o(p)$ by columns. Thus at least one stays hidden. Many hidden positions remain unreserved too.

Assign each distinct requested physical row $r$ a fresh $e_r\in E$. At every still hidden $j$ give it the **same physical answer**
$$
                    (-1)^{ib} W_n[e_r,x].
$$
For identity actions use a common signed row permutation of Walsh, giving $L_j(r)$ frequency $e_r$ and sign $\chi(a,j)$. In a reflection use signed Walsh for the target's type, and apply $U_j$ on the other type. Off its support proceed exactly as for identity. On the support use an affine coset of $4p$ frequencies with signs $v$ or $-v$. If the target has been requested, put its frequency there with the required sign, avoiding all other pool frequencies. A random subspace translated through the target frequency works with positive probability since $4p|E|/(n-1)<1$. Until that request, defer the coset choice, using one missing the entire pool if needed on exposure. The coset sum at each Walsh column vanishes or has modulus $4p$, the latter only when all unsigned entries on the coset agree. Thus the reflection preserves signs and changes only rows on its support.

These are consistent assignments. A new reflection avoids earlier requested labels. While hidden, only the target can have been requested on its support. On exposure only **earlier** row requests must have the common answers, and no earlier column request used that position. All remaining permutations at each $(b,x)$ are still free. Complete a block arbitrarily before any further call beyond $q$.

## Forcing the peak on a returned word

In a block with at most $q$ calls, take at each $(0,x)$ one unassigned physical slot and call its returned sign $f(x)$. The whole word $f$ can be routed to **any one** hidden $j$ by the remaining permutations.

If $f$ is within $n/(256p)$ edits of a signed character in $E$, use an unreserved hidden position when its frequency is unused or belongs to a requested high row. Assign an unused frequency to a free high label. The exact character has unit energy on $H$ in units of $n$. For a requested low row take a hidden reflection reserved for it. On the opposite type the exact character gives $U_j e_{L_j(r)}$ up to sign, of squared energy $1/(2p)$ on $H$. The perturbation in $P_{j,i} f/n$ has norm at most $2/\sqrt{256p}$. Hence some type retains squared energy at least $1/(8p)$.

Otherwise choose an unreserved hidden $j$. The mass of $f$ outside $E$ is $\Omega(1/p)$ in the uniform Walsh norm. Indeed put $\delta=1-\max_{w\in E}|\widehat f(w)|\ge1/(128p)$, let $g$ be its projection on $E$ and put $e=1-\mathbb E g^2$. By the six-term property only even multiplicities survive in the fourth and sixth moments. Hence
$$
 1+2\delta-6e\le 3(1-e)^2-2(1-\delta)^2(1-e)
      \le\mathbb E g^4\le3,\qquad \mathbb E g^6\le15 .
$$
Factoring $g^4-f^4$ and applying Cauchy gives $|\mathbb E g^4-1|\le8\sqrt e$, whence $e\ge(\delta/16)^2$. For $\delta<1/16$, subtract the best signed character from $f$. The difference has squared norm $2\delta$ on a fraction $\delta/2$ of the sites. Each unit vector in the span of $E$ has fourth moment at most three, so by Hölder its squared pairing with the difference is at most $2\delta\sqrt{3\delta/2}$. Therefore $e\ge\delta$ in this case, giving the claim as in [saturated](../hs-transcripts/saturated.md).

Some covering flat $w+V$ disjoint from $E$ carries mass $\Omega(1/(p\ell))$. Its projection is $W_n[w,:]g_0$ where $g_0$ is the average of $W_n[w,:]f$ on cosets of $V^\perp$. Thus $\mathbb E|g_0|\ge\mathbb E g_0^2\gtrsim 1/(p\ell)$. Multiply all Walsh rows of the flat by $\operatorname{sign}g_0$ pointwise, choosing plus at zero. This multiplier has spectrum in $V$, preserving their span and orthogonality. Use this same completion on both types, assigning frequency $w$ to an uncommitted high label. Its normalized response has magnitude $\mathbb E|g_0|$. Every requested frequency was retained.

In both cases, with $z$ the full block sign word and $f_j$ its completed restrictions at $b=0$, orthogonality of the $O_i$ gives
$$
    \|1_R A 1_{b=0} z/t\|^2
    =\frac1{4m}\sum_{j,i}\|1_H P_{j,i} f_j/n\|^2
    \gtrsim\frac1{m p^2\ell^2}.
$$
Thus even the two identical local weights $1_R+t^{-1}\mathbf1$ can force a factor $\Omega(\ell^2)$ above the mean $2(1/N+1/t)$ of the total weighted squared load, by the parallelogram identity.

Complete all blocks independently. At least $B/2$ used at most $q$ calls. The half-sum of the two responses restricts to $b=0$. If the pair peak is $\lambda$, outer Walsh Parseval at each physical inner row bounds the sum over blocks of its squared class responses in units of $t$ by $(B/t)\lambda^2$. Summing over $|R|=t/N$ gives
$$
    \frac{B}{m p^2\ell^2}\lesssim\frac{B\lambda^2}{N},
    \qquad \lambda^2\gtrsim\frac{W^4}{2\ell^2}\ge\ell^2/2 .
$$
This proves the result. One can instead take $N=p^6$, padding the pool by more zeros. Then $t=4p^{12}$ and the forced peak is $\Omega(\sqrt p/\log p)$ for the corresponding $q$.

The [product algorithm](escape.md) explains why this is a restriction on access and gives a finite check.
