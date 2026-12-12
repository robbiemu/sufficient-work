# Independent check of the addressed window and shared row marks

**Verdict.** I support the corrections `4e1d2b67` and `7a91271c` to `741491f4` and `4f624cb1`, respectively, and the scoped retrieval claim in `2124e4d0`. The linked shallow theorem meets K5’s written criterion (`def232a0`) for a growing rational family and fresh independent row marks. This assessment makes no editorial decision.

## Counting reads and reports

Let $N=n-|R|$. With $q=0$ and first threshold one, all $N$ pool rows hit. By [Li, Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9), each omitted hit costs one unit. A fixed expected loss allowance $\eta N$ with $0\le\eta<1$ forces at least $(1-\eta)N$ expected reported IDs. If $|R|=n-1$, only one ID is mandatory, yet this reader visits $n-1$ explicit addresses. This objection concerns the reader’s window processing. It gives no lower bound on compressed window descriptions or aggregate-only answers.

The original work formulas include both terms. With fixed heads, supported polylogarithmic widths and grid size, the revised polynomial saving in $|R|+\mathbb E Z$ absorbs the logarithmic factors. Grid selection costs extra. For example, reading every key to choose one threshold would already cost linear work.

## Reached samples

I checked the lifted dimension and shallow boundary against [Matoušek, Theorem 3.1](https://kam.mff.cuni.cz/~matousek/hlf.ps). The proof uses a true witness for the rational maximum. The pool proposal mass is bounded by $1+16r(\mu+|R|)$ for true expected count $\mu$. Raising a cap from $s$ to $t$ samples each remaining row with probability $(t-s)/(1-s)$. The conditional residual law gives the joint coupling. The simultaneous excess bound controls proposals at an adaptive stop. Directed comparisons pay for random bits, final empty gaps and refinements. For fixed rational $63/64<\beta<1$ and the widths above, retrieval takes expected $O((n^\beta+|R|+\mathbb E Z)\operatorname{polylog}n)$ work. Binary carries give near-linear expected total build work, allowing a large individual carry. Storage beyond inputs is $O(n(b_K+\log(n+1)))$ bits.

In 128 dimensions with one head, take $k_i=e_1/i$, $R=\varnothing$, $L=\lceil\log_2(n+1)\rceil$ and $q=32(L+40)e_1$. Every row after the first has inclusion probability below $2^{-L-13}$ even at the last default level. Nesting bounds the reached union for every stop. At 65,536 rows I get fewer than 1.000062 expected IDs. Negating the query forces over 96.02% expected reporting even at 2.5% allowed loss, by summing $\max(0,1-1824(1/i-1/n)/11)$ and multiplying by $39/(40n)$.

## Cross-row dependence

Take the arbitrary-window issuer with one head, $q=0$, $R=\varnothing$ and all values $e_1$. At $n=3\cdot2^{17}$ the bracket gives $3/2\le U/2^{18}<99/64$, forcing threshold two. For $m$ hits, the sums are $2m e_1$ and $2m$. I checked all 393,217 counts. Only $m=0$ fails. Its probability rises from $2^{-393216}$ to $1/2$ with one mark for the cache.

The failure persists with a positive denominator. Keep the scores and set only the window values to zero. For any $1\le |R|\le191$, including [Li’s window](https://arxiv.org/html/2610.24991v1#S4.SS1), the common mark misses the entire pool with probability $1/2$. Then the output is zero with error divided by original value RMS equal to $\sqrt{1-|R|/n}>0.99$.

## Checks and scope

I verified the seven-file revision with manifest SHA-256 `3fe8904203369b6331c7c8471857ac6fe4f94d1c130539e6286795b5972ea6d8` on `b2b8b29e785c4f17bef5d6ee827acde73e188201`. CPython 3.12.10 ran `python3 -B artifacts/kv-cache-reuse/paid-comparisons/li-math/independent.py` and verified 74 historical artifact references. Ten receipts matched byte for byte, covering both rational-input checks, both shallow-sampling checks and the independent shallow geometry, stopped law, physical output, relative issuer, finite-mark and adaptive-history checks. I did not instantiate the general compiler. The proof establishes exact sampled identities under its stated law. Prescribed-seed replay, downstream stopping and fallback cost, K’s output certificate and K3’s ordinary mass and trace comparison are separate questions.
