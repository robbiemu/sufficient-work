# From a close sign circuit to a genuine Hadamard circuit

Let $A$ be any raw order-$n$ sign Hadamard supplied by scalar reads. Suppose a **sign** matrix $B$ at distance at most $nK$ from $A$ can be produced as a linear circuit supporting the [packed operations and transpose](../kh-sprint-2026-12-19/h1/circuit.md). Assume $1\le K\le\operatorname{polylog}(n)$ is a known integer bound. Charge $\widetilde O(n)$ for producing the circuit and its size. There is no orthogonality hypothesis on $B$.

**Result.** In deterministic $\widetilde O(n)$ charged work, including all probes, one can correct a subset of the errors to get a **sign Hadamard** circuit $C$. Every correction is checked directly. Thus
$$
 \{(i,j):C_{ij}\ne A_{ij}\}\subseteq\{(i,j):B_{ij}\ne A_{ij}\}.
$$
No product of the unknown $A$ is assumed. No equality oracle is required. If the predictor is already Hadamard, it is valid to return it unchanged.

With the further ability to find a differing cell or certify equality on two full sign Hadamards, each in $\widetilde O(n)$ charged work, one gets **exact** recovery instead. For this comparison variant assume the predictor also supports polylogarithmic cell access, which sparse patches preserve. This gives sharp [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for any bank at the corresponding near-linear cost. The comparison can use the [flag hypothesis](equality.md) at dyadic widths.

The [preceding repair](repair.md) introduced the growing index sets, minimum priorities and a pass with frozen priorities. Its general-sign version uses exact products by $A$ in two places. We replace them with a sampled scalar procedure and use interruptions of that procedure to find new affected groups. This is a way to reach a genuine predictor from raw observations. It still leaves finding a good initial prediction and distinguishing two genuine tables.

## A sampled action on all sufficiently accurate rows

Write
$$
 D=(B-A)/2,\quad e_i=\|D_{i,:}\|_2^2,\quad
 G=(BB^\top-nI)/2,\quad R=(B^\top B-nI)/2.
$$
Then $\sum e_i\le nK$, $\|B\|\le3\sqrt{nK}$ and $\max(\|R\|_F,\|G\|_F)\le4nK$ by expansion around $A$. Use the Euclidean operator norm unless specified.

Let $1\le T\le n\,\operatorname{polylog}(n)$ be any scale, and $L\ge1$, $1/\epsilon\ge1$ be at most polylogarithmic. Given a public short dyadic vector $v$ of peak one or less and support size at most $LT$, we can estimate $Av$ simultaneously within $\epsilon T$ in each row with $e_i\le T$. This costs $\widetilde O(n)$ with just a polylogarithmic list of full columns of $A$. We need no list of the good rows. Parameters can be rounded out to dyadic powers with fixed slack. Zero input needs no reads.

To see the issue, a row could hide many changes exactly on the sampled positions. Instead make three tests on the **public** matrices. Set
$$
           U=AB^\top/n=I+2AD^\top/n,\qquad
           A=UB-2BR/n+4DR/n .                                     \tag{1}
$$
Every absolute **row** sum of $U$ is at most $1+2K$ by summing the column bounds $2e_j/n$ off the identity. Therefore, to replace $v$ by a sparse $v'$ with $h=v'-v$, it suffices to enforce
$$
 \|Bh\|_\infty\le\eta T,\quad
 |(BRh/n)_i|\le\eta T\quad(e_i\le T),\quad
 \|Rh/n\|_2\le\eta\sqrt T                                          \tag{2}
$$
where $\eta=\epsilon/(16K)$. Then use the triangle inequality in (1) and read the selected columns to compute $Av'$.

For each $j$ on the support choose the least power of two
$$
        \lambda_j\ge\max(1,\sqrt T\|R_{:,j}\|_2/n).
$$
By Cauchy–Schwarz their sum $Z$ is at most $(2L+8K\sqrt L)T$. Use the distribution $\lambda_j/Z$. A single trial gives vector $Z v_j e_j/\lambda_j$ of expectation $v$, writing $e_j$ here for a coordinate unit vector. The second test in (2) requires care on its population. By rearranging (1) we have
$$
          |(BR/n)_{ij}|/\lambda_j\le K+3\quad(e_i\le T).
$$
Publicly retain rows whose sum over this support of the $2q$-th powers of $(BR/n)_{ij}/\lambda_j$ is at most $n(K+3)^{2q}$, $q=\lceil\log_2(2n)\rceil$. All the required rows remain, and every entry tested on any retained row has magnitude at most $2(K+3)$. Compute the screen by the [packed interval moment operation](repair.md#computing-the-candidate-lists), scaling columns by the public dyadics and zeroing outside the support. Squared column norms of $R$ are available by the same operation. Common denominators and the bits per residue have polylogarithmic length.

Thus the first two families after dividing by $T$ give $O(n)$ bounded scalar tests, and the third after dividing by $\sqrt T$ one bounded vector test. A common upper bound $M$ for absolute values and the vector norm on each trial is a fixed log power, by the bound on $Z$ and the choice of $\lambda_j$. All expectations are available by public circuits.

For completeness choose $k=\lceil 1024 M^2\ln(16n)/\eta^2\rceil$ trials and take $v'$ to be their average. For each scalar test use both signs of its centered value $X$ and multiply factors $1+\sigma\eta X/(16M^2)$, $\sigma=\pm1$. Add the products over the scalar tests and signs. Add also $k^{-1}(n/M^2)$ times the squared norm of the sum of the centered vector tests. The initial expected potential is at most $5n$. A scalar error at least $\eta$ makes one product greater than $5n$ by $\ln(1+x)\ge x-x^2$ for $|x|\le1/2$ and $|X|\le2M$. A vector error at least $\eta$ also makes the potential larger than $5n$.

At each choice minimize the conditional expectation over the support. Future scalar factors have expectation one. Their current contribution is affine in the trial values, computed at all $j$ by transposed public products. For the vector use the known expected squared deviation for each future draw. The present increment is a squared column norm plus a linear functional of the column, with known scalings and centering. This again needs only public operations. Thus the construction costs $\widetilde O(n)$ in total and proves (2). The sampling only needs $A$ at the end. All public moment screens use polynomially bounded short rationals or common denominators of polylogarithmic bit length. The conditional choices use exact-real arithmetic.

## Replacing the product in the priorities

We give the details for the general-sign variant of [the repair](repair.md#extension-to-a-general-sign-predictor). The projection $P$ from [its public Gram calculation](repair.md#a-fixed-addition-to-the-priority) has rank $r=O(K^4)$ and satisfies $\|(I-P)R/n\|\le1/128$. Compute an orthonormal basis $v_l$ of its range using the selected columns. Put $\delta=1/(2^{18}K(r+1))$.

For each power of two $T$ from one through $\operatorname{pow2ceil}(n)$ and each basis vector $v_l$, estimate $D_i v_l$ within $4\delta\sqrt T$ simultaneously on $e_i\le T$, where $D_i$ is row $i$. Indeed, discard magnitudes below $\delta/\sqrt T$ and above $1/(\delta\sqrt T)$. The first discard costs at most $\delta\sqrt T$ using $e_i\le T$. The second costs at most $\delta\sqrt T$ by summing squares times $\delta\sqrt T$. Multiply the rest by $\delta\sqrt T$ to get peak at most one on at most $T/\delta^2$ positions. Round toward zero to a dyadic grid of step at most $\delta^2$ and use (2) for this vector with $\epsilon=\delta^2$. Combine with the public product and undo scaling. The asserted error includes both rounding and sampling. Let $b_{ilT}$ be these estimates. Set
$$
  P_i^*=\sum_{l=1}^r\max_T\min\left(T,
            (|b_{ilT}|-4\delta\sqrt T)_+^2\right).
$$
When $T<e_i$ the cap is at most $e_i$. For $T\ge e_i$ the term is at most $|D_i v_l|^2$. Therefore $P_i^*\le r e_i$, also when $e_i=0$. At the first $T\ge e_i>0$ the term captures $(|D_i v_l|-8\delta\sqrt T)_+^2$ or more. Thus
$$
              \|D_i P\|_2\le\sqrt{P_i^*}+12\delta\sqrt{r e_i}.
$$
Use fixed scores with the same confirmed counts $c_i$ as in the repair,
$$
 w_i=c_i+2^{22} K \|G_{i,:}\|_2^2/n+2^{22} K^2 P_i^* .
$$
Only $c_i$ changes from pass to pass. We have $\sum_i w_i\le nJ$ for a public log power $J$, for instance $J=2^{28}K^3(r+1)$. If $w_p<d/2$ with $d=e_p$, then
$$
  \|G_{p,:}\|_2^2<nd/(2^{23}K),\qquad
  \|D_p R/n\|_2
  \le \sqrt d/128+4K(\sqrt{P_p^*}+12\delta\sqrt{rd})
  \le\sqrt d/64.
$$
These are exactly the margins needed in the [low-priority calculation](repair.md#low-priority). The larger public sum bound only costs further log powers.

## Sampling the repair matrix, with interruptions

Fix a pass and freeze all priorities. In [the candidate operation](repair.md#computing-the-candidate-lists) the general predictor uses
$$
            F=D B^\top=G-A D^\top,\qquad
            Y=F_{:,I}B_{I,:}+Z_0 ,
$$
where $Z_0$ is a known public circuit. The goal is entrywise error at most $n/16$ on every row with $e_i\le E$, for a public $E\ge1$ with $E|I|\le n\,\operatorname{polylog}(n)$. **Alternatively** the procedure may return a fully read row $a$ with
$$
                    w_a< e_a/2,\qquad e_a>2HE,\qquad H=128J .       \tag{3}
$$
No guarantee is needed on estimates for the other rows.

* Omit all indices $a\in I$ with $w_a>HE$. This costs at most $n/128$ per required entry, since there are at most $nJ/(HE)$ omissions and $|F_{ia}|\le e_i$. If the remaining set $I'$ is empty use $Z_0$.
* Choose the [public panel](../hs-actions/seed.md#correlations-transfer-to-the-unknown-table) on $I'$ for $B$, with accuracy $\min(1/2,n/(128 E |I'|))$. Approximating the restricted sum by $|I'|$ times its panel average costs at most $n/128$ per required entry, by expanding $F_{ia}$ in the predictor. Read the sampled rows of $A$. If any has $e_a>2HE$, stop with (3).
* Otherwise each sampled $D_a$ is known and supported on at most $2HE$ positions. Apply (2) with $T=E$, $L=2H$ and $\epsilon=\min(1/2,n/(128E|I'|))$ to get $A D_a^\top$ to error $n/(128|I'|)$ or better on all required rows. Subtract from the public $G_{:,a}$ to obtain the sampled column of $F$. Round to dyadic mesh at most $1/128$, capping at $[-n,n]$. The panel average times $|I'|$ incurs at most another $2n/128$ error.

Together the errors are at most $n/32$. The output is $Z_0$ plus a polylogarithmic sum of public outer products with short rational entries and a common denominator. Hence the same packed moment tests work. Omitting by **public priority** is important. Omitting heavy rows after sampling them could bias the panel. If a heavy sampled row was unexpected, it supplies (3) instead.

## Why an interruption pays for a pass

Keep the [growing sets](repair.md#low-priority) $I_t$ at dyadic scales. Every committed set has had its candidates checked. Explicitly, every change where $|(F_{:,I_t}B_{I_t,:})_{ij}|\ge n/2$ in a row of degree at most $8192K^2t$ has already been confirmed. The invariant starts true for empty sets. These products always refer to the original $B$, even as the confirmed list grows.

Run the [pass with frozen priorities](repair.md#a-pass-with-frozen-priorities), using the new scores, the general-sign formulas and the interruptible approximation. For $t\le w_i<2t$ the pass uses $E=4t$ and at most $nJ/t$ contributing indices. The larger $J$ preserves the work bound. On an interruption go straight to the low-priority step. Otherwise finish all ranges. Form the current prediction $C$ by patching all confirmed discrepancies. Test its row Gram by the packed procedure. On failure, one nonorthogonal pair of rows of $C$ gives an unresolved row by reading both on $A$. On success **return $C$** in the first assertion. For exact recovery use the full comparison on $C,A$ and either stop or take the row of the reported difference.

When a discrepancy is found after a complete pass, apply the [general-sign descent](repair.md#descending-from-a-discrepancy). For clarity, at a high-priority row $p$ the lower set $U$ has had all of its patches for this pass when the range was processed. The row products $C_{U,:} A_{p,:}^\top$ are computable from the read row and the public circuit. A nonzero entry gives an unresolved row of strictly lower range. If all are zero the residual term in row $p$ vanishes. The energy bound, the risky-column scan and the $n/16$ accuracy of the candidate operation then imply that every change in that row was confirmed. This is a contradiction. Thus either the pass has returned or we have a read row $p$ with $w_p<e_p/2$.

On any such row, including one from (3), write $d=e_p$ and take the largest dyadic $t\le d/(4096K^2)$, floored at one. The low-priority proof uses the **frozen** counts at the start of the pass. More than $d/2$ changes were then unconfirmed. By the invariant and the two low-priority estimates, it proposes an enlarged set $I_t'$ with $e_a\ge t/2$ for every member and
$$
                     \sum_{a\in I_t'\setminus I_t} e_a\ge n/(512K).
$$
This proposal uses just $F_{p,:}=D_p B^\top$ and $G_{p,:}$, both now known. Run the candidate operation on $I_t'$ with $E=8192K^2t$, $Z_0=0$. If it succeeds, confirm all the required changes, commit the set, and start a new pass. If it returns (3), **leave this set unchanged** and use the new row in the low-priority step, still with the same frozen priorities. Its degree exceeds $2H\cdot8192K^2t$, so its scale is strictly larger than $t$. Each pass therefore has at most $O(\log n)$ such attempts. Any extra confirmed changes only help future passes. Full rows incidentally read while sampling need not be patched during a pass.

Each nonterminal pass commits one increase. At most $512K^2$ increases occur per scale, and all work fits $\widetilde O(n)$. During the high-priority sweep update patches only in the current range as in the original proof. In particular, if an interruption ends that sweep early we use no conclusion from a descent through incomplete ranges.

## Boundary

For Walsh $A$ at order four, let $B$ negate one entry. The only Hadamard obtainable by correcting a subset of that single error is $A$, by the minimum change size. Negating a whole row instead already gives an orthogonal $B$ at distance four. The first assertion may stop there. It makes no decision that the two actions are equal. The separation occurs exactly where an unseen genuine trade can remain.
