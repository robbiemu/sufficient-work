# One-axis integer codes by the Chinese remainder theorem

For a [common subset query](powers.md#interface), put $L=\log(4md)$.
Assume $m,d\ge1$, $1\le n\le 2d$, $1\le k\le\mathrm{poly}(L)$,
$1\le J\le(4md)^{O(1)}$ and total list length $W\le d\,\mathrm{poly}(L)$.
Use the [scan](scan.md) exact-real model. The integer subroutine below
needs only additions, subtractions, multiplications and comparisons on its
large registers, with short indices. It uses the [one-axis schedule](slices.md)
with ordinary Chinese remaindering and product and remainder trees in place
of Fourier convolution. It preserves the scan and [supplied circuit](circuit.md)
operation bounds. Per generated integer in a query the bit bounds are

* $O(\min(m,d)\,k^2 L)$ for the dense scan,
* $O(d\,k^2 L)$ for the circuit, excluding the supplied circuit's internals.

The bound concerns integer codes in the query, with no bit complexity
claim for the whole algorithm, exact real weights or arbitrary supplied
constants. A dense scan still reads $d^2$ entries.

## Encoding one axis

Use either $(C,D)=(X,P)$ or $(P,X)$, with output-axis lengths $a,b$
respectively, so $\{a,b\}=\{2m,d\}$ counting multiplicities. No padding
is needed. For fixed $u\in[1,b]$ the target for $1\le t\le a$ is
$$
 z_{tu}=\sum_{s=1}^n\prod_{f=1}^k
 \sum_{j=1}^d e_{sfj}
 (C^0_{tj}D^0_{uj}+C^1_{tj}D^1_{uj}).
$$
The lists $e_{sfj}\in\{-1,0,1\}$ are common to all cells. Entries of
$X$ and $P$ are integers bounded in magnitude by $J$ and $1$ respectively.
Thus $|z_{tu}|\le B=n(2dJ)^k$.

Take $a$ distinct small primes $p_t$ and the least positive powers
$q_t=p_t^{h_t}>2B$. Write
$$
 Q=\prod_t q_t,\qquad b_t=Q/q_t,\qquad
 E_t=b_t\,(b_t^{-1}\bmod q_t),
$$
where the inverse is represented between $1$ and $q_t-1$. Then
$0<E_t<Q$ and $E_t\equiv\mathbf 1_{t=v}\pmod{q_v}$. Construct once
$$
 c^\ell_j=\sum_t E_t C^\ell_{tj}.
$$
For each $u$ form $v_j=c^0_jD^0_{uj}+c^1_jD^1_{uj}$ for all $j$,
then compute one ordinary signed integer
$$
 R=\sum_s\prod_f\sum_j e_{sfj}v_j .
$$
Each reduction modulo $q_t$ preserves addition and multiplication,
hence $R\equiv z_{tu}\pmod{q_t}$. Reduce $R$ modulo $Q$ once and
recover all residues as below. For $0\le r_t=R\bmod q_t<q_t$, return
$r_t$ if $2r_t\le q_t$ and $r_t-q_t$ otherwise. This gives $z_{tu}$
exactly since $2B<q_t$. The same tie rule therefore preserves every
decision based on the recovered answers. An empty collection of
products returns zeros directly.

## Charged construction and decoding

1. Sieve primes up to a doubling bound until there are at least $a$.
   The needed bound is $O(a\log(2a))$. Indeed, for integer $h\ge1$,
   $4^h/(2h+1)\le {2h\choose h}\le (2h)^{\pi(2h)}$ where $\pi$
   counts primes. The lower bound uses the largest binomial coefficient.
   For the upper bound, each power of a prime $p$ up through $2h$
   contributes at most one to the exponent of $p$ in the binomial
   coefficient by counting multiples in the three factorials. Thus its
   entire prime-power contribution is at most $2h$. Taking logs gives
   $\pi(x)=\Omega(x/\log x)$ for even $x$. At bound $x$, even marking
   multiples of all integers from two on costs $O(x\log(2x))$ by the
   harmonic sum. All trials combined cost $O(a\log^2(2a))$. Repeated
   multiplication until $q_t>2B$ gives $q_t\le 2B p_t$ and
   $\log q_t=O(kL)$.
2. To divide a nonnegative integer $x$ by a positive integer $y$, double
   the pair $(y,1)$ until its first entry exceeds $x$. Visit the stored
   pairs in reverse, subtracting the first entry when it fits the running
   remainder and adding the second to the quotient. The remainder starts
   at $x$ and the quotient at zero. After each pair the remainder is less
   than its first entry, by induction. This gives Euclidean division in
   $O(1+\log(1+x/y))$ operations. Doubled divisors are at most
   $\max(y,2x)$. For negative inputs negate the positive residue modulo
   $y$, returning zero if it was zero. No digit extraction or floor is used.
3. Pair adjacent moduli, multiplying up a tree and carrying an unpaired
   node to the next level. Its height is $O(\log(2a))$. At a node of
   product $N$ maintain both $c=Q/N$ and $w=c\bmod N$. Start both at
   one at the root. For a child of product $F$ with sibling of product
   $G$, pass $cG$ and $(wG)\bmod F$. This works since $F$ divides $N$.
   At each leaf this yields $b_t$ and its residue, without performing
   $a$ separate reductions of full-length integers. Use extended Euclid
   on that residue and $q_t$ to obtain the inverse. There are
   $O(\log q_t)$ divisions since the remainders fall by at least a
   factor of two every two steps. For successive remainders $r,s$
   and their coefficients $u,v$ of the initial residue, one has
   $r|v|+s|u|=q_t$ by the Euclidean recurrence starting at $(u,v)=(0,1)$
   and alternating signs. Thus coefficient magnitudes are at most $q_t$.
   Each leaf costs $O(\log^2 q_t)$ operations including normalization.
4. For each $u$ use the division procedure once at the root for the
   signed $R$, then pass the current residue reduced modulo each child
   product down to the leaves. At a node of product $N$, either downward
   pass costs $O(\log(2N))$ operations locally, since $wG<N^2$ in
   construction and the parent residue is below $N$ in recovery. Across
   any one level the products are disjoint factors of $Q$. Thus the
   total per downward pass is $O(\log(2Q)\log(2a))$ operations.
   The single leaf case uses $E_1=1$ and requires only the root reduction.

## Sizes and operation costs

We have $\log Q=O(akL)$. Since $|v_j|\le2aQJ$, all partial sums,
products and the signed $R$ are bounded in magnitude by
$n(2daQJ)^k=B(aQ)^k$. Hence the root division and all arithmetic
fit $O(ak^2 L)$ bits per integer, including intermediate quantities
bounded by a constant times $Q^2$ in setup. The root division costs
$O(ak^2 L)$ operations per slice. No full-size reduction is performed
per list entry. With $k$ polylogarithmic the cost is
$$
 O\big((da+b(d+W+nk+a))\,\mathrm{poly}(L)\big)
$$
including preparation and all recoveries. Choosing $a=\min(2m,d)$
gives $\widetilde O(d^2+md)$ for the dense scan.

For a supplied circuit always take $C=P$, $a=d$ and $b=2m$. Here
$P^0$ is all ones and $P^1=A$. The first column code is the common
$\sum_t E_t$ and the other codes are exactly $A^\top E$. One real
transpose application per query, with rescaling if supplied for
$H=A/\sqrt d$, replaces the $da$ construction. The input and final
integer output magnitudes are at most $dQ$. Preparing and executing
the transpose costs $O(S+d)$ as in [the circuit argument](circuit.md#the-only-matrix-dependent-codes).
The other work is $\widetilde O(md)$, giving the original
$O(P_{\rm setup}+(S+md)\,\mathrm{poly}(L))$ selection bound over
polylogarithmically many queries, also allowing the degree-one check.
This assumes an exact circuit that handles the supplied large register
values. It provides no universal fast circuit for arbitrary inputs.

## Example and boundary

Take $m=1,d=2,k=2,n=J=1$, $C=P$ with $P^0$ all ones and
$P^1=((1,1),(1,-1))$, a label with $X^0=0$, $X^1=(1,1)$, and
one product of the two positive singleton sums. Then $B=16$,
$(q_1,q_2)=(64,81)$ and $(E_1,E_2)=(3969,1216)$. Multiplying
$5185$ by $2753$ gives residues $1,80$, decoding to $(1,-1)$.
Flipping the first input sign negates the packed product. At $d=1$
with $n=k=J=1$, both entries of the two summands can be $+1$ or
both $-1$. Then $B=2$ and modulus $2B=4$ would confuse $2$ and
$-2$. This explains the strict threshold.

Run `python3 -B crt_check.py` in this directory. The replay checks both
axis orders, the transpose identity via a dense reference, signed
cancellation, a single modulus and odd tree sizes. It checks the
integer query, with no measurement or end-to-end walk.
