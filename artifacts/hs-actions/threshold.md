# How little of the response will recover all row sums?

Write $A$ for an arbitrary raw sign Hadamard of dyadic order $n$, $y=A\mathbf1$. Use deterministic access, counting setup and all table reads. There are two answers with different cost models.

* **Charged work.** It suffices to return just the locations of **positive** overloads on one flat word. Equivalently, it suffices to classify rows by majority sign. Each comparison can include a fixed polylogarithmic uncertainty around its threshold and a polylogarithmic number of unmarked errors.
* **Probes.** One bit indicating whether at least half of the row sums are zero is enough. So is the scalar sum of absolute values, or the sum of fourth powers. This part uses free computation between reads.

In each case the reverse implication is immediate. The questions are asked on supplied Hadamards built during the reduction. The [one-bit flat HS check](flat.md) also has a probe equivalence. The distinction here is between **locating** overloads and merely detecting one. Obtaining either answer in near-linear work is open.

## Charged comparisons

Allow a fixed known bound $L(N)=\mathrm{polylog}(2N)$, enlarged to at least one. On any raw sign Hadamard of order $N$, return membership flags for
$$
                \{i:(M\mathbf1)_i>\tau(N)\}.
$$
Take either $\tau(N)=0$ or $\tau(N)=\sqrt{2N\ln(4N)}$. Only values at distance greater than $L(N)$ from the threshold require the right decision, and at most $L(N)$ further answers can be wrong arbitrarily. Errors can change on every call. In the second case the exact positive list contains at most $N/(2\ln(4N))$ indices by orthogonality. No information about negative overloads is needed.

**Claim.** A deterministic $\widetilde O(N)$ routine with this specification gives exact row sums and bounded-integer products in $\widetilde O(n)$ work in the [charged model](../kh-sprint-2026-12-19/h1/scan.md#statement). Use $O(\log n)$ calls, with one original sign per simulated read at most. For a polynomially bounded integer product, take one all-positive word and the $O(\log n)$ column signings for its binary digits (using positive and negative parts). Batch these tables as the blocks of a single larger Walsh table of the form below, padding to the next power of two by $A$. Once its row sums are known, inverse Walsh on the block index gives all the digit responses in $\widetilde O(n)$ work. Differences give the indicator products. This preserves the call count and the simulation cost per entry. Conversely, given exact sums one can report exact flags. The same equivalence holds in scalar probes.

Double the order by $A\otimes W_2$ when needed to make $n=4^m$, using raw Walsh throughout. Each first sum in a pair is twice the original answer. Put $k=\log_2 n$. We can handle a bounded set of small orders by inspection.

### Adaptive comparisons with an energy budget

It suffices to learn the answers to
$$
        \epsilon_i y_i>t_i,\qquad \epsilon_i\in\{-1,1\},\quad
        t_i\in\{0,\ldots,n-1\},\quad \sum_i t_i^2\le 4n^2.       \tag{1}
$$
Start with $y_i>0$ and orient each row so its sum is nonnegative. Compare magnitudes with $1,2,4,\ldots,n$ using strict threshold one less than the tested value. Stop a row after the first failed test. This determines the highest set bit or zero. Test the remaining bits in decreasing order using the recovered prefix plus the new bit, again subtracting one from the threshold. Use zero thresholds and ignore replies on inactive rows. At every active comparison $t_i\le2|y_i|$. This is why the search first increases the tested magnitude. By orthogonality $\sum_i y_i^2=n^2$, so (1) holds at every round.

### A Walsh table for one comparison

Use
$$
       M_0=(W_R\otimes I_n)\operatorname{diag}(B_0,\ldots,B_{R-1}),
$$
where $R$ is the first power of two at least $1024k$. Each $B_j$ is a raw order-$n$ sign Hadamard. This is a sign Hadamard since the block diagonal has Gram $nI$ and the left factor has Gram $RI$. At the first outer row the output is the sum of all block outputs.

First consider exact flags. Take $N=nR$ and $T=4\lfloor\tau(N)/4\rfloor$. Target the first outer row at
$$
                        T+4(\epsilon_i y_i-t_i).                   \tag{2}
$$
This exceeds $\tau(N)$ precisely at a true comparison. Use four copies of $\operatorname{diag}(\epsilon)A$. We construct the other offsets independently. For a dyadic $b\le n$, four public blocks can contribute $4b$ with any prescribed signs on any set of at most $\min(n,n^2/b^2)$ rows and zero elsewhere.

1. For $b\le\sqrt n$ take two column signings of Walsh that agree off the first $b^2$ columns and are opposite on that subspace. On it use the signs $(-1)^{\sum_j x_{2j}x_{2j+1}}$ on $2\log_2 b$ bits. Subtracting the two responses gives magnitude $2b$ everywhere, by tensoring the four-point answer $(2,2,2,-2)$. Row signs on the pair choose either sign of the difference. Two such pairs add or cancel at each position.
2. For $b>\sqrt n$ take as column signs the same paired-bit function on $2\log_2(n/b)$ low bits, constant on all higher bits. Its Walsh transform has magnitude $b$ on $n^2/b^2$ rows and vanishes elsewhere. Permute these rows to include the chosen set. Four copies with row signs give the desired response, cancelling on unused positions.

For $-4t_i$ use the bits of $t_i$. Each bit of value $b$ occurs on at most $4n^2/b^2$ rows by (1). Split into at most four groups and use one quadruple per group. This uses at most $16k$ blocks. For $T$ use signed copies worth $4\sqrt n$ each and the binary remainder in units of four. This uses at most $|T|/\sqrt n+2k$ blocks. Fill unused pairs by opposite tables.

### Unreliable flags

Replace $M_0$ by $M=M_0\otimes C_r$, where $C_r$ is a row and column signing of Walsh of order $r=4^h$ with all row sums $\sqrt r$. Use the same paired-bit signs and orient rows toward positive sums. Choose $r$ polylogarithmic with $\sqrt r>2L(nRr)$, possible since $nRr\le n^2$ eventually and we can use a known polylogarithmic majorant. Set $N=nRr$ and choose
$$
        T=4\left\lfloor\frac{\tau(N)/\sqrt r-2}{4}\right\rfloor .
$$
Thus $2\le\tau(N)/\sqrt r-T<6$. Replace the factor four on the comparison in (2) by eight, doubling just those blocks. After replication all $r$ entries are above threshold by more than $L(N)$ on a true comparison and below by more than $L(N)$ otherwise. A majority is correct. This is a separation in **raw** units. A tolerance of order $\sqrt N$ is a different problem.

In either version eventually $\ln(4N)\le 3k$ and $|T|/\sqrt n\le \sqrt{6Rk}+6/\sqrt n$. Thus $8+32k+|T|/\sqrt n+2k<R$. The layouts and offsets take $\widetilde O(n)$ work including the permutations and signs. All floors can use comparisons in polynomial ranges. The entry rule uses only public data or one sign of $A$, even after tensoring. It never computes a dense unqueried product.

For example, with $n=16$ and an order-16 raw Walsh table, $y=(16,0,\ldots,0)$. The test for magnitude at least 16 uses $t_0=15$. Its high bit eight exceeds $\sqrt n$ and one set of four blocks can place this digit on up to four rows. Starting instead with threshold 15 on every row would violate (1).

## A scalar statistic in the probe model

Take $n$ even. Let $W=W_n$, and $W'$ be $W$ with its first column negated. With the four-point Walsh in binary order form
$$
  F(A)=(W_4\otimes I_n)\operatorname{diag}(A,A,W,W').
$$
Put $c=2n e_0-2\mathbf1$. Its four blocks of row sums are
$$
             2y+c,\qquad 2\mathbf1,\qquad 2y-c,\qquad -2\mathbf1 .
$$
Each entry is twice an odd integer. Absolute values recover every $y_i$ because the difference of the first and third squares is $8c_i y_i$, with $c_i\ne0$. On two inputs use the order-$8n$ raw sign Hadamard
$$
    G(A,B)=\begin{pmatrix}F(A)&F(B)\\F(A)&-F(B)\end{pmatrix}.
$$
The two answers at a position are $a+b,a-b$ for the corresponding row sums $a,b$ of $F(A),F(B)$. At most one can vanish. At least half vanish in total **exactly when** $A\mathbf1=B\mathbf1$.

Run a deterministic decision procedure for the half-zero question on $G(A,A)$. One probe costs at most one original sign. A second possible table $B$ agreeing with all queried signs gives the same transcript also on $G(A,B)$. Hence $B\mathbf1=A\mathbf1$. This proves that the leaf determines the desired vector. It can be found by exhaustive search for any consistent table, costing no further probes. There is no corresponding time claim. The same argument sends any certificate at the diagonal instance to a row-sum certificate.

More generally let $f$ be strictly convex on the nonnegative reals. The single exact statistic $\sum_j f((G\mathbf1)_j^2)$ also suffices. Indeed,
$$
 f((a+b)^2)+f((a-b)^2)
 \le f(0)+f(2(a^2+b^2))
 \le f(0)+\tfrac12(f(4a^2)+f(4b^2)).
$$
The first inequality holds by convexity at fixed sum, the second is strict if $|a|\ne|b|$. Summing compares the mixed answer with the average of the answers on $G(A,A)$ and $G(B,B)$. All three answers agree at the same leaf, forcing $y$ to agree. Negation covers strictly concave $f$ too. Take $f(t)=\sqrt t$ or $t^2$ to obtain the two stated statistics. By contrast $f(t)=t$ only gives the fixed total energy.

For example at $n=4$, $A=W$, $B=W'$ the first coordinate changes from $y_0=4$ to $2$. The corresponding first and third sums of $F$ go from $(14,2)$ to $(10,-2)$. The mixed pair from the first block contributes no zero, which suffices to reject. Returning to the [HS criterion](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), most masks are unconstrained by these prescribed-word comparisons. A super-near-linear lower bound for even one of these tasks in scalar probes would transfer by [amplification](../h-geometry/amplification.md). The classifications above have no such bound here.
