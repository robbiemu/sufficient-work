# Choosing the projection after seeing the signs

[One fixed projection](oneflat.md) cannot force mixed parities from one full flat input. Here the choice of projection may depend on the word, with no advance bound on the number of choices or the real coefficients used. In the [digit argument](degree.md) one might want **different** linear combinations of the available responses on different returned signs.

## Which projections are allowed?

Embed $B$ independent order-$n$ private raw sign Hadamards $F_b$ into a raw order-$D$ sign Hadamard $M(F)$, valid on the full Cartesian product. Use dyadic orders. Every lifted cell is constant or a signed copy of a **single** private entry. Suppose $D\le B n\log^a n$ for fixed $a\ge0$, with $n$ tending to infinity. Prescribe for each factor a vector $p_b$ with at least $n^\alpha$ zeros and at least $n^\alpha$ ones for some fixed $0<\alpha<1$. A constant factor reduction in both counts is fine.

Allow any real $n$-row matrix $L$ satisfying the following **operator identity** for all private choices.
$$
               L M(F)=C+\sum_b F_b R_b.                         \tag{1}
$$
The real $C$ and $R_b$ can differ for every projection. This includes extracting one factor, a sum of independent actions as in amplification and arbitrary linear combinations of such projections. Given the returned word $s$, call $b$ usable if for **some** such projection
$$
              z_b=R_b s\in\mathbb Z^n,\quad z_b\equiv p_b\bmod2,
                    \quad \log_2(2+\|z_b\|_\infty)\le\log^c n      \tag{2}
$$
for a fixed $c>0$. Each factor can choose its projection separately.

**Claim.** On a fraction $1-o(1)$ of uniform sign words only $o(B)$ factors are usable. For each fixed table almost every word is good at the single-flat HS peak on that table and has only $o(B)$ usable factors, assuming $D\to\infty$. For almost every word both the bound on usable factors and goodness on almost every table hold too. Thus the good-word guarantee alone cannot force these digits on a constant fraction of the factors. This restricts a proof strategy. It gives neither a probe bound on finding a word nor a selector. In particular an identity for the returned word alone, with no corresponding operator identity, is a different requirement.

## The number of independent choices and the number of sites touched

For real $x$ write
$$
                  M(F)x=c(x)+\sum_b V_b(x)\operatorname{vec}(F_b),\qquad
                  r_b=\max_{x\in\mathbb R^D}\operatorname{rank} V_b(x).
$$
The column ranges for distinct $b$ at a fixed $x$ are orthogonal, by the fixed norm of the response and averaging against independent row and column signs as in [the comparison](tie.md). All ranks are maximal **simultaneously** for some $x$. For each nonzero maximum select one witnessing minor, then take the product of these nonzero polynomials. Hence $\sum_b r_b\le D$. Put $q_b=r_b/n$. Discard the $o(B)$ factors with $q_b>\log^{a+1} n$.

Fix a remaining $b$ and drop the subscript. The possible matrices $R$ in (1) form a linear space $\mathcal V$. For every $R,R'\in\mathcal V$,
$$
                              R R'^\top=\gamma I_n.                \tag{3}
$$
Indeed multiply the two left sides of (1), transposing the second. Their product is fixed. Fixing all other factors and averaging over $F_b$ and $-F_b$ proves that $F_b R R'^\top F_b^\top$ is constant. Independent row signs and permutations force a scalar matrix, and $F_b F_b^\top=nI$. This works even for a nonsymmetric cross term. Choose a basis $R^1,\ldots,R^k$ orthonormal for the positive definite scalar product $\operatorname{tr}(R R'^\top)/n$. All $nk$ rows together are orthonormal.

For generic real $x$ the vectors $R^u x$ span $\min(n,k)$ dimensions by that orthonormality. In the range of $V_b(x)^\top$ are all coefficient matrices $e_i(R^u x)^\top$ by (1) and independence of the entry functions under sign changes. Thus $n\min(n,k)\le r_b$. Since $q_b<n$ we have $k\le q_b$. If $k=0$ this factor never works.

For a physical input coordinate $p$, put
$$
                J_p=\{j:R_{jp}\ne0\text{ for some }R\in\mathcal V\}.
$$
For each $j\in J_p$ all $n$ different entries $F_b[i,j]$ must occur somewhere in physical column $p$, by comparing coefficients in (1). Their coefficient vectors have disjoint nonempty supports by the cell rule. Therefore
$$
                   n |J_p|\le\operatorname{rank}V_b(e_p)\le r_b.
$$
In particular **one bit of $s$ influences at most $q_b$ output sites across the entire space of choices**. This uses the rank maximum at a real input, even though our experiment uses sign words.

## A random sample fixes the real coefficients

The following argument works more generally. Suppose the $nk$ orthonormal rows above have any fixed $k=\operatorname{polylog}n$, and every $J_p$ has size at most $q=\operatorname{polylog}n$. Even when **any** $e=\operatorname{polylog}n$ of the $n$ requested sites may be ignored after seeing $s$, the probability that the span of the $R^u s$ contains an answer satisfying (2) at all other sites tends to zero. We may take $q\ge1$. We do not assume any height bound on the basis.

First prescribe the exceptional set and use only the other $N\ge n-e$ sites. Pair sites requesting opposite parities, forming $h$ disjoint pairs, with $h\gtrsim n^\alpha$. For any successful
$R=\sum_u a_u R^u$, **each pair must have a nonintegral coefficient somewhere in one of its two rows**. Otherwise the two outputs on signs have the parities of their rows' squared norms, equal by (3). Flipping the sign at such a coefficient changes that output by a number outside $2\mathbb Z$.

Choose $l=\lceil (k+1)^4\log^2 n\rceil$ sites $T$ uniformly without replacement among the $N$, independently of the signs. Expose just the physical signs whose $J_p$ meets $T$. Two facts allow us to use this choice.

* For a fixed $T$, let $Y$ be the $l\times k$ matrix with columns $(R^u s)|_T$. Its Gram has mean $lI_k$. Each entry has variance at most $2l$. Indeed a quadratic form $s^\top P s$ has variance at most $2\|P\|_F^2$ by pairing distinct signs, and the cross product of two row restrictions here has squared Frobenius norm $l$. Thus the probability of rank loss is at most $2k^2/l$ by the expected squared Frobenius error.
* For fixed successful $s$, choose one witnessing $R$ and one offending coefficient in each pair **before** sampling $T$. The probability of exposing its bit is at most $ql/N$ for each pair. Thus the probability of exposing at least half of these witnesses is at most $2ql/N$.

We give a strong version of the first fact to allow arbitrary exceptions. Take $L_0=\lceil\log^{A} n\rceil$ disjoint groups of $l$ sampled sites each in place of just one sample, with $A$ a large enough fixed exponent that $L_0>2e$. Sample in the **full** set of $n$ sites. The expected fraction of groups losing rank is at most $2k^2/l=o(1)$, so with probability $1-o(1)$ more than half have full rank. The bound on exposure of the fixed witnesses of a successful $s$ is at most $2q l L_0/n=o(1)$, for the union of all groups, independent of the chosen exceptional set. Hence, except with probability $o(1)$ in this joint experiment, a success would have one full-rank group avoiding its exceptions and at least $h/2$ of its witnesses still unexposed.

Now condition on the groups and the exposed signs. Try every exceptional set of size at most $e$, every full-rank group missing this set and every allowed integer vector on the group. There are at most $2^{\operatorname{polylog}n}$ choices in all. Each determines **at most one** real coefficient vector $a$ by the exposed matrix $Y$. For each candidate $R$ find all pairs having a fractional coefficient at an unexposed bit. If fewer than $h/2$ exist, this candidate is irrelevant to the event just identified.

Otherwise choose such a pair and bit, remove all pairs touched by this bit and repeat. This gives at least $h/(2q)$ ordered pairs with distinct unexposed bits. Each bit has no effect on the later pairs, by the removal rule. Reveal all other bits, then these bits in **reverse** order. Each selected pair succeeds for at most one of the two signs. Thus the conditional success probability for this fixed candidate is at most $2^{-h/(2q)}$. The union bound tends to zero, since $h$ grows as a positive power of $n$. This proves the general assertion.

Apply this with $e=0$ to each factor not discarded. All estimates are uniform, so the expected fraction usable tends to zero. Markov gives the same in probability, without independence between factors. Use the [single-flat tail estimate](oneflat.md#good-words-already-force-a-matrix-identity) for goodness, and average the bad fraction over private choices to get the two assertions about good words.

## Example and limit

Set $B=1,D=2n$, with rows $(a,i)$ and columns $(v,j)$, for bits $a,v$. Use
$$
           M[(a,i),(v,j)]=(-1)^{av}F[i,\pi_a(j)]
$$
where $\pi_0$ is the identity and $\pi_1$ adds one modulo $n$. Orthogonality follows by summing in $v$ first. Either row slice gives an entire product with $R_a s$ obtained by permuting $s_0+(-1)^a s_1$ into private positions. Any real linear combination is an allowed projection. Ask for the first half odd, the second even, and allow all integer magnitudes. The [replay](after.py) checks the span of these two products on every sign word at $n=4,8$. At $n=8$ exactly 1,024 of 65,536 words allow that parity in the span, while $R_0s/2$ alone works on 256. Adapting the projection can help.

The general proof permits arbitrary real combinations even when no basis of short integer matrices is given. It uses the height bound on the **answer** only. Prescribing just a few exceptional parities, requiring them only on some private factors chosen after the signs, restricting private tables before reading the answer or using more general nonlinear information can change the question. Signed inputs related by an extra known diagonal as in [the two-flat test](profile.md) are outside (1).
