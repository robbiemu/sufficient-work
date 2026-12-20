# The sharp order of the common-mask radius at Walsh

Let $G=\mathbb F_2^k$, $d=2^k$, $W[x,y]=(-1)^{x\cdot y}$ and $\lambda=\sqrt{2\ln(4d)}$. For the single all-ones input, the [H1 peak test](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) on a sign Hadamard $M$ is $\|Ms\|_\infty\le\lambda\sqrt d$. Distance counts individual entries differing from $W$.

**The largest integer radius on which a single mask works for every sign Hadamard is $\Theta(d\sqrt{\log d})$.** This improves the [parity-partition upper bound](partition.md) and matches the [sufficient radius](majority.md#a-sufficient-condition-using-a-single-candidate) in order. It also holds if alternatives must preserve both anchors. This is a statement about robustness of a certificate. The alternative may depend on the proposed mask and can disagree with a general adaptive transcript.

Here is a stronger upper bound. Fix $0<c\le1$. Prescribe any row set $A$ with $|A|\le d^{1-c}$ and a column set $B$ of either type

1. $\dim\operatorname{span}(B)\le (1-c)k$, or
2. $|B|\le c k^2/(2^{15}\log_2 k)$ with arbitrary positions.

For every sufficiently large $k$ depending on $c$, and every sign mask $s$, a sign Hadamard $M$ agreeing with $W$ on all of these rows and columns satisfies
$$
 \operatorname{dist}(M,W)\le (2\lambda+O(1))d,\qquad \|Ms\|_\infty>\lambda\sqrt d.
$$
The alternative preserves row and column zero as well and has dephased binary rank at most $k+2\lambda+O(1)$. For the upper bound alone one may replace $s$ by any real $f$ with $\|f\|_2=\sqrt d$ and $\|f\|_\infty\le d^{\min(1/8,c/4)}$ in case 1 or $\|f\|_\infty\le d^{1/8}$ in case 2. Thus it applies after masking any such normalized input. The lower bound below concerns the all-ones input.

## The sufficient radius

For even $k$, take the tensor power of $(1,1,1,-1)$ on pairs of bits. For odd $k$ append a factor $(1,1)$. Their Walsh peaks are respectively $\sqrt d$ and $\sqrt{2d}$ by the two small transforms. For $D=(W-M)/2$, the identity $DW^\top=-MD^\top$ gives each absolute row sum of $DW^\top$ at most $\operatorname{dist}(M,W)$. Hence
$$
 \|Mf\|_\infty\le (1+2\operatorname{dist}(M,W)/d)\|Wf\|_\infty.
$$
The displayed mask works to radius $(\lambda/\sqrt2-1)d/2$ at every sufficiently large order, even before imposing any panels.

## A cube with a separate witness for each character

Suppose $W$ itself passes at $f$, since otherwise take $M=W$. Set $b(x)=(Wf)_x/\sqrt d$, with a possible global reversal of $f$. Use uniform expectations on $G$. Then $\mathbb E b^2=1$, $|b|\le\lambda$ and
$$
 \widehat b(y)=\mathbb E_x b(x)(-1)^{x\cdot y}=f_y/\sqrt d,\qquad
 \|\widehat b\|_\infty^2\le d^{-3/4}.
$$
In case 1 the stated assumption gives also $\|\widehat b\|_\infty^2\le d^{-1+c/2}$. Sign masks satisfy both bounds.

Put $a=1-1/\lambda$, $e=1/\lambda$ and $\gamma=(a-2e)/2$. Choose the global sign so $S=\{x:b(x)\ge a\}$ has density $\alpha\ge(1-a^2)/(2\lambda^2)\ge1/(2\lambda^3)$, by the second moment. Choose $t=2^\ell$ to be the largest power of two at most $c k/(64\log_2 k)$. Eventually $t/\lambda\to\infty$. Let $X,h_1,\ldots,h_\ell$ be independent uniform elements of $G$, write $H u=\sum_i u_i h_i$, and put $V=\operatorname{im} H$. The probability that
$$
 X+H u\in S\quad\text{for every }u\in\mathbb F_2^\ell                                \tag{1}
$$
is at least $\alpha^t\ge d^{-c/32}$ for large $k$, as $\log_2(2\lambda^3)\le2\log_2 k$ then. Indeed, given the first $\ell-1$ directions, the two starting points $X,X+h_\ell$ are independent uniform. Squaring the density of good starting points and applying Jensen proves the estimate by induction. The probability of any linear dependence of the directions is less than $t/d$.

When the directions are independent, the functionals $\eta\in V^*$ label disjoint cosets of columns
$$
 C_\eta=\{y\in G:v\cdot y=\eta(v)\ \text{for all }v\in V\}.
$$
We will show that some full cube (1) has the following properties. Put $F=(A\cup\{0\})+V$. The whole cube avoids $F$. In case 1 call every nonzero tag $\eta$ eligible. In case 2 require also $|B\cap C_\eta|\le k/32$. For **every** eligible tag and **every** $x\in X+V$, there is a $z\notin F$ with $z+V\ne x+V$ such that
$$
 (x+z)\cdot y=0\quad(y\in B\cap C_\eta),\qquad
 b_{C_\eta}(z):=\frac1{\sqrt d}\sum_{y\in C_\eta}f_y W[z,y]\ge\gamma .             \tag{2}
$$

## The counting step

Fix a nonzero functional of the **parameter** space $\mathbb F_2^\ell$. By a change of basis on the independent random variables, use the first $\ell-1$ directions for its kernel and the last direction $v$ for a point where it is one. Condition only on the first $\ell-1$ directions, writing $U$ for their span. Thus $v$ remains uniform. The starting point $x=X+H u$ for any one fixed $u$ remains uniform independent of the directions. We need only bound failures on tuples of full rank. The following probability estimates are unconditional on full rank and on (1).

Put $T=\{z:z+U\subset S\}$. For a linear projection $\pi$ of labels, partition $T$ into its nonempty fibers $L$ under $\pi$. For each such fiber of density $\beta=|L|/d$, define
$$
 g_v(z)=\mathbb E_{w\in U} b(z+w+v),\qquad m_L(v)=\mathbb E_{z\in L}g_v(z).
$$
Since the Fourier coefficients of the uniform measure on $U$ have magnitude at most one, Parseval gives
$$
 \mathbb E_v m_L(v)^2
 \le \|\widehat b\|_\infty^2\sum_y|\widehat{1_L/\beta}(y)|^2
 =\|\widehat b\|_\infty^2/\beta .
$$
Consequently the probability of $x\in L$ and $m_L(v)>e$ is at most $\|\widehat b\|_\infty^2/e^2$ for a **fixed** fiber. Multiplying by $\beta$ before summing over fibers is important.

In case 1 use the projection to dot products with a basis of $\operatorname{span}(B)$. There are at most $d^{1-c}$ fibers, so the probability summed over them is at most $\lambda^2 d^{-c/2}$. In case 2 use the dot products with a basis of $\operatorname{span}(B\cap C_\eta)$. This choice can depend on $v$. To bound that dependence, fix a basis drawn from $B\cap U^\perp$ for its span. The bits $v\cdot y$ on the basis determine which elements of $B\cap U^\perp$ belong to $C_\eta$, since membership there means $v\cdot y=1$. For eligible tags at most $k/32$ of the basis bits can be one. The number of lists is at most
$$
 \sum_{j\le k/32}\binom{k}{j}\le (32/31)^k31^{k/32}<d^{1/4}
$$
by the binomial theorem. Discard every bit list whose induced intersection has size above $k/32$. Take one fixed projection per remaining list. Each has at most $2^{k/32}$ fibers. A union bound over **all** these fixed fibers gives at most $\lambda^2 d^{-15/32}$ in case 2. This argument fixes the projections before using the uniform distribution of $v$.

Now fix all directions. For the actual projection at an eligible tag let $\rho=e/(4\lambda)$. The probability that $x\in T$ lies in a fiber with $|F\cap L|>\rho|L|$ is at most $|F|/(\rho d)$, since the fibers are disjoint. Here $|F|\le 2t d^{1-c}$, and the probability that $X\in F$ is at most $2t d^{-c}$. These estimates need no independence between $F$ and the projection.

On (1), $x\in T$. In its fiber outside the two bad events, the mean of $g_v$ on $L\setminus F$ is at most $(e+\rho\lambda)/(1-\rho)\le2e$. Choose a $z$ attaining at most this mean. It agrees on the required dot products and cannot lie in $x+V$, where every $g_v$ is at least $a>2e$. The character formula for the coset indicator gives
$$
 b_{C_\eta}(z)
 =\mathbb E_{w\in V}(-1)^{\eta(w)} b(z+w)
 =\tfrac12\left(\mathbb E_{w\in U}b(z+w)-g_v(z)\right)
 \ge\gamma.
$$
There are fewer than $t^2$ pairs of a nonzero functional and a choice of $u$. The sum of all failure probabilities, including dependence and $X\in F$, is $o(d^{-c/32})$. Thus (1) and (2) hold together. The proof uses a different witness $z$ for each tag and starting point.

## Turning the witnesses into a sign Hadamard

In case 2 at most $32|B|/k\le c k/(1024\log_2 k)< t/8$ tags can be excluded by size. Choose any
$$
 N=\lfloor\lambda/\gamma\rfloor+1=2\lambda+O(1)
$$
eligible tags, possible for all large $k$. For each nonzero tag the mean of $b_{C_\eta}(x)$ over $x\in X+V$ is zero because translation multiplies it by the corresponding nontrivial character. Choose $x$ there with the sum of the $N$ original contributions nonpositive. The untouched contributions sum to at least $b(x)\ge a$.

For each chosen tag use its witness $z$ from (2). In $C_\eta$ switch just the columns
$$
 D_\eta=\{y\in C_\eta:(x+z)\cdot y=1\}
$$
on the rows $R_\eta=(x+V)\cup(z+V)$. Each $D_\eta$ is half of its own $C_\eta$, and the $C_\eta$ are disjoint. Indeed $x+z\notin V$. Thus $D_\eta$ is a coset of $\operatorname{span}(V,x+z)^\perp$ and $R_\eta$ is a coset of $\operatorname{span}(V,x+z)$. For any two rows on opposite sides of $R_\eta$ the product character sums to zero over $D_\eta$. Other row pairs retain their products there. Disjointness of all $D_\eta$ proves orthogonality after all changes.

The prescribed rows avoid both row cosets, the prescribed columns avoid $D_\eta$ by (2), and column zero has tag zero. Each switch costs exactly $d$ cells and adds a binary matrix of rank one. In the target row the signs on $C_\eta$ now equal $W[z,y]$, so the resulting normalized sum is at least $a+N\gamma>\lambda$. Undoing the optional global reversal preserves its absolute value.

## Boundary

For a flat mask each original $|b(x)|=1$. The perturbation inequality already allows $(\lambda-1)d/2$ changes, explaining why an order smaller than $d\lambda$ cannot suffice to defeat every mask. The proof does not give the optimal leading constant. It requires no algorithm to locate the cube cheaply. Although the panel can be chosen after observing a transcript, entries elsewhere need not be respected. For example, a probe in a switched rectangle changes its answer. The [adaptive identification bound](cofactors.md) still applies to this small ball when computation between probes is free.

A deterministic selector's entire Walsh transcript cannot lie in the union of panels of the indicated sizes. If it did, apply the theorem to its returned mask, taking the panels after this run. On the alternative input every probe would have the same answer in the same order, by induction. The selector would return the same mask and fail. This does not limit an algorithm which distributes probes outside those panels.

There is also a short list that blocks these particular switches. Each $D_\eta$ has codimension $\ell+1$. Take a power of two $q>2t k$ as small as possible, and a nonzero binary linear functional $L$ on $\mathbb F_q$. Read all rows at each column
$$
 y(a,b)=(L(b a^j))_{0\le j<k},\qquad a,b\in\mathbb F_q
$$
as in [the small-bias construction](parallel.md). Given $\ell+1$ independent defining equations, each nonzero combination of their left sides gives a nonzero polynomial of degree less than $k$ in $a$ before applying $L$ and the multiplier $b$. Avoiding all their roots is possible since $(2t-1)(k-1)<q$. Then the $\ell+1$ evaluated values are binary independent. Multiplication followed by $L$ is a nondegenerate pairing, so varying $b$ obtains every right side. Every changed row is detected by comparison with the known Walsh center on these columns, because no switched column is changed twice in that row. Reading at most $(N+1)t$ detected rows fully recovers the alternative. This costs $O(d q^2+d(N+1)t)$ probes plus polynomial-in-$k$ column generation by trial construction of the field. Here $q^2$ can exceed the arbitrary-column budget in case 2 by a large factor.

## Checks

Run the two scripts here using Python 3.11 or newer.

* [cube_check.py](cube_check.py) counts all $16^3$ choices of starting point and two directions on each of three inputs. It checks the cube lower bound, the eligible-list argument, and the exact second moments directly against Fourier sums, including nonflat magnitudes. The threshold and normalization for these integer tests are local to the fixtures. The order-256 example uses the bent signs on two four-bit labels and $V$ varying in the lowest three bits. All eight labels of $128+V$ have correlation 16. For each nonzero tag $j$ the witness $128+16j$ has correlations 16 on the kernel half and $-16$ on the other half. Three switches at tags 1, 2 and 3 increase the target from 16 to 64, over the cutoff 59.57, while preserving 192 rows and 32 columns. Two would give only 48 there.
* [cube_switch.py](cube_switch.py) tests the switch independently on a bent mask and two nonflat ones. It selects strong cosets directly, allowing the desired character to be negated on a tag. At nonzero tag this is equivalent to translating the character label within its $V$-coset. The targets are 80, 84 and 170 at distances 1,024, 1,792 and 4,096. It checks all pairs of rows and both panels. These examples need no full positive cube. Neither script substitutes a finite example for the large-$k$ existence argument.
