# Range-sampling precedents and a sparse-range control

This note checks two additional primary-source directions relevant to the exact Li candidate construction. It is a source-scope check and an independently reproducible counterexample to one tempting cost shortcut. It does not alter the frozen geometric or native methods.

## Uniform and weighted range sampling

Afshani and Wei's ESA 2017 paper treats independent samples from a geometric range, with independence across repeated queries. Afshani and Phillips' SoCG 2019 Lemma 3 supplies a general reduction using range maximum and an addressable superset whose cardinality is within a constant factor of the target range. Their main fast geometric structures concern 3D halfspaces and stored weights. These are direct precedents for superset proposals, rejection and reusable range samples. Attention instead changes relative weights when its query changes, and the shared row tape couples several heads and levels. The explicit chronological bit/line and stopped-output bounds require their separate arguments. [ESA 2017](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ESA.2017.3) · [SoCG 2019, Lemma 3](https://drops.dagstuhl.de/storage/00lipics/lipics-vol129-socg2019/LIPIcs.SoCG.2019.4/LIPIcs.SoCG.2019.4.pdf)

## A norm-only proposal set can be much too large

Aoyama, Amagata, Fujita and Hara's SIGIR 2023 algorithm sorts input vectors by norm, finds the prefix satisfying the Cauchy–Schwarz necessary condition for a requested inner product, and samples uniformly from it until the requested number of distinct qualifying vectors is found. Its §3 calculation gives expected proposals $j/(|Q|-k')$ for the next new result. The subsequent assertion of a constant from upper bounds on the three sizes is insufficient without a density assumption. [Published version, §3, printed p. 2381](https://ir.library.osaka-u.ac.jp/repo/ouka/all/92782/SIGIR-ProcIntACMSIGIRConfResDevInfRetr_2379.pdf)

Here is a fixed-dimension family that separates those sizes. Set $q=(1,0)$ and threshold one. For $1\le m\le n$, take the $m$ qualifying points

$$x_i=(1,i/n),\qquad i=1,\ldots,m,$$

and the remaining $n-m$ points

$$y_i=(0,1+i/n),\qquad i=1,\ldots,n-m.$$

All points are distinct rationals, use $O(\log n)$-bit fields and have norm at least one. Thus the norm prefix contains all $n$ rows, whereas the qualifying range contains exactly $m$. The next unseen qualifying row after $t$ distinct successes has probability $(m-t)/n$ per proposal. Therefore the expected number of proposals for $k\le m$ distinct results is exactly

$$\mathbb E C_k=n\sum_{t=0}^{k-1}\frac{1}{m-t}.$$

With $m=k=1$, this is $n$. Even with $m=\sqrt n$ growing and fixed $k=1$, it is $\sqrt n$. Both obey the defined condition that the requested result size is no larger than the qualifying range. For $m=k=n$, the coupon-collection cost is $nH_n$. In the one-answer family, the chance of a hit within $\log_2 n$ proposals tends to zero, since it is at most $(\log_2 n)/n$. A fixed iteration cap cannot produce an exact guaranteed answer on these instances.

The algorithm's uniformity among successful results is unaffected by this example. The control concerns its time bound on sparse qualifying sets. A constant proposal/target ratio, together with a target count bounded away from exhaustion, would support the advertised expected scale. The range index in the shallow proof explicitly supplies a bounded-cardinality superset rather than assuming one. This is why a simple norm ordering cannot replace that part of the argument for arbitrary inputs.

The [exact checker](check.py) constructs the points, verifies the predicates and computes the geometric/coupon expectations without simulation. It uses no code from either paper. Embedding the two coordinates in 128 dimensions leaves every assertion unchanged. [Receipt](receipt.json)

~~~sh
python3 -B artifacts/kv-cache-reuse/li-k-search/range-literature/check.py | diff -u artifacts/kv-cache-reuse/li-k-search/range-literature/receipt.json -
~~~

An independent reviewer must check this source reading and family before this note is used as a main novelty or correctness premise. The wider search does not establish exhaustive priority for the complete charged attention construction.
