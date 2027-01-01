# Fixed-table path entropy and the mass of small classes

Use scalar probes of raw sign Hadamards, charging every setup read and allowing unrestricted computation. Fix $0<\epsilon<1/2$. A **loose selector** returns signs for one real input with
$$
 \|M(s\odot x)\|_\infty\le d^{1/2-\epsilon}\|x\|_2 .
$$
Require this at all sufficiently large admissible orders $d$. Call deterministic depth $\widetilde O(d)$ cheap. For zero-error randomized identification use the same bound in worst-case expectation. The statements also work throughout with dyadic orders only.

Use the [amplified requests](many-masks.md#how-much-dependence-is-unavoidable-on-larger-tables) at each large admissible $t$. Let $J$ be the least power of two with $d=Jt$ and $d^\epsilon\ge t^5$. For arbitrary order-$t$ Hadamards $A_b$ take
$$
 M[(a,y),(b,j)]=W_J[a,b]A_b[y,j].
$$
On every block vary the coordinates of a common nonempty $S\subseteq[t]$ independently and uniformly in $\{0,1\}$ or $\{t+1,\ldots,2t\}$, with zeros elsewhere. Write $n=|S|$, $b_0$ for the alphabet size and $N=b_0^{Jn}$. **Fix the actual tuple** before taking probabilities. Let $P$ be the set of addresses read and $P_{\rm ord}$ their ordered sequence, including repetitions and termination.

## A converse for Shannon entropy

The following are equivalent.

1. There are cheap deterministic loose selectors with $H(P)\le (1-\delta)\ln N$ on every request and tuple, for one of the two alphabets and $0<\delta\le1$ with $1/\delta$ at most polylogarithmic.
2. There are cheap deterministic loose selectors and cheap zero-error randomized identification, both on unrestricted tables.
3. There are cheap deterministic loose selectors with $H(P_{\rm ord})=O(\ln d)$ on every request and tuple for **both** alphabets.

The [fixed-table implication](many-masks.md#from-many-blocks-to-one) gives 1 to 2. It also gives $\ln|\mathcal A_t|=\widetilde O(t)$ for the family $\mathcal A_t$ of all labelled order-$t$ tables. Statement 3 gives 1 since sets are functions of sequences and $\ln N\ge J\ln 2\gg\ln d$.

For 2 to 3, use the randomized identifier at the **physical order** $d$. Given an upper bound $T$ on its worst expected cost, truncate each run at $\lceil 2T\rceil$ probes. By Markov, $k=\lceil 6\log_2 d\rceil$ independent attempts, stopping at the first success, all time out with probability at most $d^{-6}$ on each table. A fixed tape for these attempts gives a bounded deterministic tree with an allowed timeout leaf. Almost surely every identification it makes is correct simultaneously on all tables, by finiteness.

There exists a list of $L=2^k$ such trees on which each table times out on at most an $\eta=d^{-4}$ fraction. Sample the list independently. For a particular table, a union bound over subsets of $\ell=\lceil\eta L\rceil$ slots gives failure probability at most
$$
 \binom L\ell d^{-6\ell}\le(e/d^2)^\ell .
$$
Since $\ell\ge d^2$, even a union over $2^{d^2}$ tables costs less than one for large $d$. The list can be fixed before any probes, or found by searching finite bounded trees.

Choose the slot **deterministically from the input**. Take one bit per block for the first $k\le J$ blocks, the parity of the sum of all integer coordinates in that block. This works without knowing $S$. Each alphabet has equally many odd and even elements since an admissible $t>1$ is even. Thus the slot is uniform on every request. The decomposition at a given amplified width is unambiguous since $t\mapsto J(t)t$ is strictly increasing. On other widths just use the original selector.

Upon identification, choose signs by enumeration with no further reads. Independent signs give the smaller raw peak $\sqrt{2\ln(4d)}\|x\|_2$ with positive probability by the usual tail and union bounds. Upon timeout, run the original deterministic loose selector. The worst depth stays cheap. For a fixed actual table the slot alone determines the path on success. Conditional on a timeout slot there are at most $N$ paths. Thus
$$
 H(P_{\rm ord})\le \ln L+\eta\ln N=O(\ln d)
$$
since $N\le d^d$. This changes the selectors. It uses the deterministic fallback even on variations of arbitrarily small probability.

## A tail sufficient for deterministic identification

For a fixed tuple let $C(P)$ be the number of variations with exactly that address set. Suppose cheap deterministic loose selectors satisfy, on every tuple and request for one alphabet,
$$
 \Pr[C(P)<N^\gamma]\le e^{-z_S},\qquad z_S\ge\ln 2,\qquad
 0<\gamma\le1,\quad 1/\gamma\le\mathrm{polylog}(2t).
 \tag{1}
$$
Bounds for ordered classes imply the same bounds for sets. Since $\ln N-H(P)=\mathbb E\ln C(P)\ge(\gamma/2)\ln N$, the log count above applies.

For each $S$ there is a **single list of variations** of size
$$
 r_S=1+\left\lfloor J\ln|\mathcal A_t|/z_S\right\rfloor
$$
such that on every tuple some listed variation has class size at least $N^\gamma$. Indeed, independent uniform draws miss on any one tuple with probability at most $e^{-r_S z_S}$, and there are $|\mathcal A_t|^J$ tuples. Choose the list by enumeration. Execute all its selectors with at most $r_S q$ probes if their depth is $q$. On the actual tuple the observations suffice to replay every selector in the large class, since all used the same cells. Neither the class nor the successful list position needs to be predicted.

By the [dimension bound](many-masks.md#extracting-dimensions), at least $\gamma J/8$ blocks now have action fixed on some subspace of $\mathbb R^S$ of dimension at least $\gamma n/8$. The guarantee holds against adaptive legal answers since the combined tree works on every fixed tuple and every completed transcript has a completion. If the optimal deterministic depth for this dimension on one table is $p(S)$, independent remaining-depth adversaries in each block give
$$
 p(S)\le \frac{8r_S q}{\gamma J}
       =\widetilde O\left(t\left(1+\frac{Jt}{z_S}\right)\right).
 \tag{2}
$$
Indeed each physical probe affects just one block and can be answered to lower its remaining depth by at most one.

Start with $S=[t]$. After a step, add the new subspace to the space of known action and delete its pivot coordinates from $S$. The known space stays complementary to $\mathbb R^S$. There are $O(\gamma^{-1}\ln(2t))$ steps. We may stop at any residual size $n$ and finish with $n^2$ probes by the [Hadamard pivot argument](product-entropy.md#on-hadamards-one-dense-grid-can-suffice). For known action on $U$, every difference of completions has rows in $U^\perp$ and columns in $(A U)^\perp$. A minor on pivot sets for the two complements determines the difference.

* If $z_S\ge Jt/\mathrm{polylog}(2t)$ whenever $n>\sqrt t$, (2) and the finish give **deterministic near-linear identification**. We retained (1) on smaller requests for the log count. Conversely cheap deterministic identification gives one path per fixed table by identifying first.
* Suppose instead the number of distinct address sets is at most $N^{1-\delta}$ on each tuple and request, with $\delta$ as in statement 1. Classes smaller than $N^{\delta/2}$ then have total mass at most $N^{-\delta/2}$. Use $\gamma=\delta/2$ and $z_S=(\delta/2)Jn\ln b_0$. This gives $p(S)=\widetilde O(t^2/n)$. Stop at $n\le t^{2/3}$ to get **deterministic $\widetilde O(t^{4/3})$ identification**.

## Why distinguish entropy from support?

On a public Walsh table at an amplified dyadic width, consider the full binary request. Read nothing except when the first $h=\lceil4\log_2 d\rceil$ bits are all one. In that case read the first-row cells at all active positions in increasing order. Choose signs from the public table. At $d$ large this gives one common path and $2^{d-h}$ singleton paths of total mass $2^{-h}$. Its entropy is at most $\ln 2+2^{-h}d\ln 2$, yet the support exceeds $N^{1-\delta}$ for every inverse-polylogarithmic $\delta$ eventually. This separates conditions on a given policy. The table itself needs no reads.

The open issue is whether the support bound alone suffices for near-linear deterministic identification on unrestricted tables. The list proof loses a factor of order $t/n$ up to logarithms on small supports. All bounds here allow unrestricted search between probes. They leave the charged time and sharp threshold in [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) open.
