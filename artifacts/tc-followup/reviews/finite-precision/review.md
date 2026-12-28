# Finite precision and perfect-panel coverage

This internal Codex audit supports (34)–(36) in [Finite scores](../../probes/finite-coverage.md) at the [pinned revision](inputs.sha256). At 32 distinct probes, the optimal minimum release probability on perfect panels satisfies
$$
3/40+5\cdot10^{-647}<p_*<3/40+8\cdot10^{-303}
$$
for each of exact membership, raw update cosine at least $4/5$ and centered update cosine at least $4/5$. Risk is at most $1/20$ on each fixed failing panel. The finite family allows every assignment of distinct levels. Private randomization may have arbitrary precision. The result bounds unconditional release on perfect panels and gives no precision guarantee conditional on release.

## A finite count for (36)

Take $n\ge k\ge2$ and $2k\le b<k+n$. Set $q=1-(b-k)/n$ and $m=n-b+2k-1$, so $k\le m<n$ and $g=n/m$. Give each insider clock step $m$ equiprobable symbols, including $m-k$ distinct blanks. Give each outsider step $n$ symbols. At positive cutoff $a$, retain the $L-a$ insider steps above it and the $a-1$ outsider steps below it. Count both distinguished labels, even the unused outsider label in the perfect law. There are $k n^a m^{L-a}$ histories for each law. At zero there are $k m^L$ bad histories. Counting each with mass $1/(k m^L)$ gives exactly the unnormalized weights $g^a$.

Fix any $s$ insider and $t=b-s$ outsider labels and an observation in perfect support. The positive bad histories distinguishing an unqueried outsider already supply $(1-t/n)P_{\rm obs}$. The deficit to $qP_{\rm obs}$ is $(j/n)P_{\rm obs}$ for $j=k-s$. Take $j>0$. Let $R=m-s$ and $W=n-t$ be the symbol counts avoiding the queried labels. Then $R-W=2j-1\ge j$.

Let $y$ be the latest observed outsider time, zero for all reserves. If there is an observed insider time, let $x$ be the earliest and $d=x-y-1$. Factor out the common counts of outsider steps below $y$ and insider steps above $x$. The extreme labels have already been supplied, so further occurrences of those labels are ignored in both laws. Perfect histories divided by $n$ now count
$$
W^d+j\sum_{r=0}^{d-1}R^{d-1-r}W^r\le R^d .
$$
The first term distinguishes the named insider at $a=x$. The sum distinguishes one of $j$ unseen insiders at $y<a<x$, with $r=a-y-1$ outsider steps avoiding queried IDs. The inequality follows by factoring $R^d-W^d$. At cutoff $y>0$ the bad histories distinguishing the named outsider and an unseen insider count $jR^d$. At $y=0$ the special low insider must be unseen, giving the same count. In either case these additional histories cover the deficit.

If every queried insider is at reserve, including the case $s=0$, take $d=L-y$ and omit $W^d$. The sum now includes $a=L$ and the bad count stays $jR^d$. This proof uses only finite clocks. It also covers $W=0$ with $0^0=1$.

For any fixed seed, cache repeat replies and pad early decisions to the cap. Each assuring leaf specifies values on a fixed list of labels. Any panel with those values follows that path because other information is common and [each reply depends only on its own label and level](../../probes/finite-keys.md). Sum (36) over these disjoint leaves and average over independent seeds. Hence $q p\sum_{a=1}^L g^a\le\alpha\sum_{a=0}^L g^a$, giving (35). With free levels of unbounded cardinality one can take $L$ arbitrarily large. At 32 probes the uniform split $16+16$ thinned by $3/40$ matches that limit for exact membership.

## Two boundary failures

At $(k,n,b,L)=(2,4,4,4)$ observe one specified insider at the first regular time and three specified outsiders at reserve. Only cutoff one contributes to the perfect mass $g/2=2/3$. The positive bad mass is $1/6$ from missing the distinguished outsider. The zero cutoff adds exactly $1/6$ by hiding the low insider and hitting the observed insider at time one. Replacing that boundary with all high insiders loses half the required mass. Separately normalizing the two laws also fails, giving ratio $350/781<q=1/2$. The [independent replay](check.txt) checks 209,877 labelled observations in perfect support through every depth of six small games.

## Numerical certificates and scope

On any failing panel the best outsider beats the worst insider. Conditional on missing that outsider in the prefix, let $D$ be the smallest of 16 ranks drawn from the other 47, best first. Then $\Pr(D>i)=\binom{47-i}{16}/\binom{47}{16}$. Summing these tails gives $H=\mathbb E[(45/44)^D]$ and $15H>16$. Strict ordering makes the actual level distance at least $D$. If the best outsider was present, passing requires missing the worst insider and choosing another outsider. These two cases give the stated pass bound even with several exchanges. Exact fractions place the guaranteed gain in $(5888,5889)\cdot10^{-650}$ and the upper allowance at $L=32735$ in $(7678,7679)\cdot10^{-306}$.

In the [zero-logit graph](../../probes/same-function.md), $A\theta$ is evaluated first. The expanded variable block stays orthogonal to the private coordinates, and the padded query still vanishes on those private coordinates. Thus $S\theta=b^\top S=0$ and each shear perturbation has Frobenius norm $2^{-13}$. Reading hidden weights or an intermediate exposing a variable row for free would change the oracle.

The [checker](check.py) verifies lengths and term counts for all 64 fixed row components and 65,536 variable blocks separately. Their squared lengths sum to one for any pairing. The query norm is $3/2$. Every dot subtotal in units $2^{-40}$ has integer magnitude below $2^{24}$. Nonzero squares are at least $2^{-80}$. Candidate and query norms have at most 85 and 30 nonzero terms. Under the [binary32 contract](../../probes/rounded.md), at most 100 rounding factors per squared norm suffice. Taking square roots halves each exponent. Two root roundings, one multiplication and one division fit within the stated 110 factors per score. The ratio allowance $(1-2^{-24})^{-220}-1$ is below 14 parts per million. The smallest head and full gaps exceed 30 and 15 parts per million respectively.

The direction target compares exact full-gradient sums on the two sets. Private matrix coordinates ensure nonvanishing. Balanced cancellation axes leave norm at most $24/2000$ there before a swap and at least $\sqrt2-24/2000$ afterward. Off the axes the initial readout exceeds $9/100$ and the swapped sum has length below $24/31$. Splitting the dot across these blocks gives absolute cosine below $2234/3255<4/5$ in both conventions. This covers the single exchanges used by the upper bound. It gives no guarantee for rounded update arithmetic or the 12-hit criterion. The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) asks for deterministic individual cutoff decisions and exact evaluations saved under specified conditions. This release game leaves that question open.

## Replay

Both comparisons passed with Python 3.11.15. Run from the repository root.

~~~sh
set -eo pipefail
review=artifacts/tc-followup/reviews/finite-precision
shasum -a 256 -c "$review/inputs.sha256"
(cd artifacts/tc-followup/probes && python3.11 -B finite_coverage.py | cmp - finite_coverage.txt)
(cd "$review" && python3.11 -B check.py | cmp - check.txt)
(cd "$review" && shasum -a 256 -c SHA256SUMS)
~~~
