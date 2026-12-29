# Choosing between two supplied masks can require identification

For a raw sign Hadamard $M$ of order $D$ and one nonzero real input $x$, call a mask passing if
$$
 \|M(x\odot s)\|_\infty\le\lambda\|x\|_2,\qquad \lambda=\sqrt{2\ln(4D)} .
$$
Consider deterministic adaptive scalar probes, including setup, with unrestricted computation. Write $I(n)$ for worst-case depth to identify an arbitrary **labelled** order-$n$ sign Hadamard. Write $C(D)$ for worst-case depth to choose a passing member of a supplied pair of masks, promised that at least one passes on the actual table.

**Result.** For every sufficiently large power of four $n$ there is a dyadic $D=\Theta(n\log n)$ with
$$
                         I(n)\le C(D)\le I(D).
$$
The lower bound uses one fixed positive input with largest to smallest entry ratio $1+O(1/\ln D)$ and two fixed masks differing at just one coordinate. All decisions on the constructed family are strict. A public **third** mask passes on that whole family without a probe.

Thus near-linear choice and near-linear identification are equivalent across dyadic widths. To include the other dyadic source orders, use $A\otimes W_2$ to double to a power of four, with one source probe per entry. The upper bound follows by testing both masks after identification. Even deciding eligibility of one prescribed mask on unrestricted tables would suffice for choice by checking the first mask. The [labelled count](matched.md#how-much-is-still-unknown) gives $I(n)=\Omega(n\log^2 n)$ by counting leaves, hence $\Omega(D\log D)$ probes for choice at these widths.

The distinction from [generating a short list](list.md#using-a-short-list) is important. Here the promise of a passing member is supplied externally. We do not show that a cheap transcript of unrestricted entry probes enforces this promise for these masks. A selector could use the list generator's observations, make different requests or return a different mask. The implication from cheap sharp real lists to one freely chosen mask remains open, as does [HS in charged time](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

## The table

Take $q$ the least power of two satisfying $q\ge4\ln(32nq)$, and put $D=8nq$. Thus $q=\Theta(\ln n)$ and $2\lambda^2\le q<4\lambda^2$ by minimality. Use raw Walsh tables $W_t$, with indices starting at zero. Let $L$ be the nearest even integer to
$$
               L_*=\lambda\sqrt{2q}\in(q/\sqrt2,q].
$$
Choose signs $\chi_b$ on $q$ positions summing to $L$. Every nonconstant Walsh coefficient has magnitude at most $q-L$ by subtracting the all-positive word. Also choose signs $\tau_b$ of Walsh peak at most $\sqrt{2q}$, using tensor copies of $(+,+,+,-)$ and possibly one $(+,+)$. At order $n$ the four-entry factors alone give peak and every absolute coefficient equal to $\sqrt n$. Multiply the columns of $W_n$ by that word and orient its rows to get a public sign Hadamard $P$ with all row sums $\sqrt n$.

Use the [paired columns inside an outer Walsh transform](sensitivity.md#private-matrices-behind-exactly-those-answers). Let $\alpha,\beta,h,k,u,v$ be bits, $\gamma,b<q$ and $z,j<n$. Set
$$
 M[(\alpha,\beta,\gamma,u,z),(h,k,b,v,j)]
   =(-1)^{\alpha h+\beta k}W_q[\gamma,b]\,Q_{hkb}[(u,z),(v,j)] .
$$
The inner tables have the following entries.

| Blocks | $u=0$ | $u=1$ |
|---|---|---|
| $(h,k)=(1,0)$ | $\chi_b P[z,j]$ | $(-1)^v W_n[z,j]$ |
| All others | $(-1)^v B_{hkb}[z,j]$ | $\tau_b P[z,j]$ |

Take $B_{hkb}=W_n$ except in the four private blocks $h=0$, $k,b\in\{0,1\}$, where $B_{0kb}=(-1)^b A_{kb}$ for arbitrary order-$n$ sign Hadamards $A_{kb}$. Each inner table has orthogonal rows by the sum over $v$ and inner orthogonality. Different column blocks are orthogonal by the outer Walsh sum. Thus $M$ is a sign Hadamard and each entry needs at most one private probe.

## Tuning the input

Put $\epsilon=1/(q2^{n+3})$ and $w_j=2^j\epsilon$, so $\|w\|_1<1/(8q)$. Use the following entries for $x$.

* Give every coordinate in the $(1,0)$ blocks value $a$.
* Give the private coordinates value $1+(-1)^v w_j$.
* Give the remaining coordinates value one, adding $1/(q-1)$ at $(h,k,b,v,j)=(1,1,b,0,0)$ for every $b\ne0$.

The candidate $s_\sigma$ has all signs positive except that its sign at $(1,1,0,0,0)$ is $\sigma\in\{+1,-1\}$. Define
$$
 U=8\|w\|_2^2+2+1/(q-1),\qquad T=2\sqrt n\,La,\qquad
 g(a)=\lambda\sqrt{2nq(a^2+3)+U}-T-1.
$$
The square root equals $\|x\|_2$ by adding the two copies in each pair of columns. Choose $a$ with $\epsilon<g(a)<2\epsilon$. Indeed $g(1)=2\sqrt n(L_*-L)-1+o(1)=O(\sqrt n)$ and
$$
     -2\sqrt n L\le g'(a)\le\sqrt n(L_*-2L)=-\Omega(\sqrt n\,q)
                  \qquad(a>0).
$$
Thus $a=1+O(1/q)$ suffices. A dyadic grid of mesh at most $\epsilon/(8\sqrt n\,q)$ works by rounding the solution of $g(a)=3\epsilon/2$. Common scaling can even make the input integral with $O(n+\log D)$ bits per entry. This precision exceeds the polynomial magnitude regime of the earlier list conversion.

## Which comparison the sign selects

At $u=0,\gamma=0$ the output vector in $z$ for $s_\sigma$ is
$$
 (-1)^\alpha\big(T+\sigma(-1)^\beta\big)\mathbf1+\Delta_{(-1)^\beta},
 \qquad
 \Delta_t=2\big[(A_{00}-A_{01})+t(A_{10}-A_{11})\big]w .
$$
The $(1,0)$ blocks give $T$ up to sign. The $q-1$ added weights in the $(1,1)$ blocks sum to one and the single sign flip subtracts two. In each private pair the constant parts cancel. Maximizing over $\alpha$ therefore gives $T+\sigma(-1)^\beta+\|\Delta_{(-1)^\beta}\|_\infty$ after also maximizing over $z$.

Every $\Delta_t$ has peak at most $8\|w\|_1<1/q$, with each entry a multiple of $4\epsilon$. Since the allowed peak is $T+1+g(a)$, only $(-1)^\beta=\sigma$ can matter, and the mask passes these tests exactly when $\Delta_\sigma=0$.

All other rows have strict slack for large $n$.

* At $u=0,\gamma\ne0$ the peak is at most $2\sqrt n\,a(q-L)+3+1/q<T$ by the nonconstant coefficient bound and $L\ge q/\sqrt2-1$.
* At $u=1$ the private perturbations cancel. Each of the three block families outside $(1,0)$ contributes at most $2\sqrt n\sqrt{2q}$ from its constant inputs. The added weights and sign flip cost at most three in total. Thus the peak is at most $6\sqrt{2nq}+3<T$.

For the third mask use signs $\tau_b\chi_b$ throughout each $(1,0,b)$ block and positive signs elsewhere. The $(1,0)$ blocks now use $\tau$ in place of $\chi$. Every $u=0$ peak is at most $2a\sqrt{2nq}+1+1/q<T$, even at $\gamma=0$. The $u=1$ bound is unchanged. This works for all four private tables independently.

## The diagonal run

Run a chooser with all four sources equal to a single unknown $A$, answering its probes from $A$. Both candidates pass. Suppose some other $B\ne A$ agrees at every source address queried. If the chooser returned $s_+$, change $A_{00},A_{10}$ to $B$. If it returned $s_-$, change $A_{00},A_{11}$ to $B$. Every physical reply stays the same. For the returned mask $\Delta_\sigma=4(B-A)w$, while $\Delta_{-\sigma}=0$. Distinct sign words have distinct sums against the binary powers in $w$, separated by at least $2\epsilon$. Thus the returned mask fails by a change of at least $8\epsilon$ from its diagonal peak, and the other mask still passes. This contradicts correctness even under the promise. Each diagonal run therefore identifies $A$.

For a small check take $n=4,q=64,D=2048,L=48,a=0.99452243$. Here $T=190.94830656$ and $1.5028<g(a)/\epsilon<1.5030$. To verify by squaring, use $\lambda^2=26\ln2$ and the first twelve terms of $\ln2=2\sum_{i\ge0}3^{-2i-1}/(2i+1)$ with remaining sum at most $2/(25\cdot3^{25}(1-1/9))$. The two other row bounds are below $T$. Take $A=W_4$ and negate its first column to form $B$. Each indicated change raises just the targeted peak from $T+1$ to $T+1+8\epsilon$. The construction uses an exponentially small separation as $n$ grows, even though it never requires equality at the HS threshold.

## A precision tradeoff using all the private blocks

There is a stronger conclusion. Write $P(n,b)$ for the worst optimal probe depth to return $Av$ exactly on an arbitrary supplied order-$n$ sign Hadamard for one given integer vector with $|v_j|\le2^b$. Write $C(D,b)$ for choice with one positive integer input of maximum entry at most $2^b$. For $n,q,D$ as above and any integer $b\ge0$,
$$
        (q/2) P(n,b)\ \le\ C(D,b+O(\log D)),\qquad
             C(D,b)\ \le\ P(D,b).                                   \tag{1}
$$
The second inequality checks the first mask by an exact product. For the first inequality the two masks still differ at one entry, the input still has ratio $1+O(1/\ln D)$, and the third public mask still works. Thus the polynomial-magnitude versions of the two problems have equivalent near-linear probe guarantees across dyadic widths. Doubling a source to a power of four uses $A\otimes W_2$ with a zero-padded input on the second inner coordinate.

Take $v$ realizing $P(n,b)$. Retain the construction except that **all** blocks at $h=0$ are private. In this paragraph rename the block coordinate $b$ to $2i+t$ with $0\le i<q/2$ and $t=0,1$, reserving $b$ for precision. Use $B_{0,k,2i+t}=(-1)^t A^{(i)}_{kt}$. Put
$$
   J=2^{b+4+\lceil\log_2(nq)\rceil},\qquad
   w=v/J,\qquad U=4q\|w\|^2+2+1/(q-1) .
$$
On each private pair set the two entries, in order of the copy bit, to $1+w_j,1-w_j$. Since $\|w\|_1\le1/(16q)$ they are positive.
 Tune $a$ by the same derivative bound to give $1/J<g(a)<2/J$ on a dyadic grid of mesh at most $1/(8J\sqrt n\,q)$ and greater than $1/(16J\sqrt n\,q)$. The grid denominator $8J\sqrt n\,q$ is a multiple of $J$. Scaling by this denominator times $q-1$ gives positive integers bounded by $2^bD^3$ at large widths.

The nonconstant-frequency error from all private perturbations is at most $4q\|w\|_1\le1/4$, still negligible against the slack there. At the active frequency the new $\Delta_\sigma$ is the sum of the previous expressions over $i$. Its peak is at most $1/4$. Each nonzero entry has magnitude at least $4/J$, so again only exact cancellation passes. At $u=1$ the perturbations still cancel. The third mask retains its strict slack with the same $1/4$ replacement for the small error.

On the diagonal in each group $i$ take all four sources equal to a single unknown $A_i$, allowing these $q/2$ sources to vary independently. If the transcript fails to fix any $A_i v$, choose a consistent $B_i$ with $B_i v\ne A_i v$. Make the same two-block change as before **just in group $i$**, defeating the returned mask and preserving the other. Thus the diagonal run must determine every $A_i v$. Each simulated probe reads at most one source cell. In each independent source choose replies lowering the optimal remaining depth for this product by at most one. The sum of the depths starts at $(q/2)P(n,b)$ and must reach zero, proving (1).

Taking $b=n$, the vector of powers of two makes the product injective on sign tables, so $P(n,n)=I(n)$. In particular the counting lower bound improves to **$\Omega(D\log^2 D)$** for real choice at these widths. In the opposite regime, for $b=O(\log D)$ the two alternatives in the construction have inverse-polynomial normalized margins since the unscaled input norm is $O(\sqrt D)$ and $J$ is polynomial. The lower bound there concerns bounded products, with no claim that they identify the matrix.
