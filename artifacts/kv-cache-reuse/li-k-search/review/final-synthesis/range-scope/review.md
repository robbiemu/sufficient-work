# Independent check of the range-sampling precedents

I support the sparse-range objection and the attribution to Afshani and Phillips. The submitted note's manifest has SHA-256 810bbc967ccdc49eb36d150798579fde289a2b276683a2a88a265aaf9fed8c37. All three entries match and the submitted exact receipt reproduces. I read the primary papers, checked the submitted rational vectors, and tested a second family with unit norms and strict score margins. [Submitted note](../../../range-literature/README.md) · [Independent checker](check.py) · [Exact receipt](receipt.json)

## The norm prefix

Aoyama, Amagata, Fujita and Hara ask for a fair set of $k$ distinct qualifying vectors. Definition 2, footnote 1, permits every instance with $|Q|\ge k$. The paper describes $k\ll |Q|$ as a typical use case. Algorithm 1 samples an index from the same norm-sorted prefix on each trial. Theorem 1 on printed page 2381 obtains $j/(|Q|-t)$ trials in expectation after $t$ distinct successes. Its inference of a constant uses upper bounds on $j$ and $|Q|$. The argument requires a lower bound on the eligible fraction $(|Q|-t)/j$. [SIGIR 2023, §2 and §3, pp. 2380–2381](https://ir.library.osaka-u.ac.jp/repo/ouka/all/92782/SIGIR-ProcIntACMSIGIRConfResDevInfRetr_2379.pdf#page=4)

In the submitted construction $q=(1,0)$ and $\tau=1$. Every input has norm at least one, so $j=n$. Only the $m$ rows with first coordinate one qualify. The remaining rows have first coordinate zero. Distinct second coordinates within either class ensure distinct vectors. Each coordinate has width $O(\log n)$. An iteration chooses one of exactly $m-t$ eligible unused row identities. The success chance is $(m-t)/n$, so the mean proposal count through $k$ distinct results is $n\sum_{t=0}^{k-1}1/(m-t)$. For $k=m=1$ it is $n$. For square $n$, $m=\sqrt n$ and $k=1$, it is $\sqrt n$ even though $k/|Q|\to0$. In the first family the chance of success within $C\log n$ trials is at most $C\log n/n$, for each fixed $C$.

The same issue occurs for normalized embeddings. Put $z(t)=((1-t^2)/(1+t^2),2t/(1+t^2))$, $q=(1,0)$, and $\tau=1/2$. Use $t=i/(4n)$ for $1\le i\le m$, and $t=1+i/n$ for $1\le i\le n-m$. All $n$ rational vectors have unit norm. The first group has first coordinate at least $15/17$. Every other first coordinate is negative. The inverse $t=y/(1+x)$ gives distinct points, and all coordinate numerators and denominators are $O(n^2)$. Padding with zeros gives the same example in dimension 128. Every ordering of norm ties has $j=n$. Both constructions yield identical proposal counts and first-success probabilities.

For a finite check, the independent program solves first-step equations for the full set of accepted row IDs. It also enumerates all four-proposal sequences on three small cases. With $n=8,m=3,k=2$, each of the three possible qualifying pairs appears on 486 of the $8^4$ sequences. The mean over runs allowed to continue is $20/3$ proposals. Fair selection among successes and the cost of obtaining a success are distinct properties. The counterexample applies to Algorithm 1's time guarantee.

## An explicit geometric precedent

Afshani and Wei study independent repeated range samples, including static three-dimensional halfspaces and weighted one-dimensional queries. Afshani and Phillips' Lemma 3 assumes a range maximum structure plus a structure that supplies the weight of a superset $Y$ on a stored subset $X'$, can sample from $Y$, and has $|Y|=O(|R\cap X'|)$. Their weight classes and rejection step produce proportional samples from a range. Their three-dimensional halfspace application uses weights attached to the stored points. [Afshani and Wei, ESA 2017](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ESA.2017.3) · [Afshani and Phillips, SoCG 2019, Lemma 3 and §3.2](https://drops.dagstuhl.de/storage/00lipics/lipics-vol129-socg2019/LIPIcs.SoCG.2019.4/LIPIcs.SoCG.2019.4.pdf#page=4)

The bounded-cardinality superset is therefore a direct methodological precedent. Li's queries change the row weights, coordinate the same row across heads and thresholds, and return all threshold hits. The new theorem separately prices building its query-specific spans, thinning their joint proposals, and stopping after a random set of reached levels. These comparisons establish the scope of the cited results. Priority for every possible combination of earlier work remains open. [Li, §§4.1 and 7 and Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9) · [Shallow theorem](../../../shallow-sampling/proof.md)

## Reproduction

Run the following from the checkout root with Python 3 and assertions enabled.

~~~sh
set -o pipefail
P=artifacts/kv-cache-reuse/li-k-search
R="$P/review/final-synthesis/range-scope"
sha256sum -c "$P/range-literature/SHA256SUMS"
python3 -B "$P/range-literature/check.py" | diff -u "$P/range-literature/receipt.json" -
python3 -B "$R/check.py" | diff -u "$R/receipt.json" -
(cd "$R" && sha256sum -c SHA256SUMS)
~~~
