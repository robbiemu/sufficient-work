# Exact release probabilities on the saved orders

**Reproduced.** All 480 exact release masses agree on the 240 retained first-query orders. The weighted fourteen-probe rule gives 33.8134 expected releases across the 104 suffix panels. On the same panels the uniform seventeen-probe rule gives 19.8310. The extension of the cap-13 lower bound to one finite classifier function also holds under its stated observations. This internal Codex review checked the following revisions.

| Evidence | SHA-256 of its manifest |
| --- | --- |
| [Coverage calculation](../../probes/known-coverage/SHA256SUMS) | `2e59f285ce2a1a657bea842cffe810d00afbb32120dd8710e36440ea27784a54` |
| [Finite classifier extension](../known-lower/SHA256SUMS) | `2ca1cb37b506cbd0714981dfd1bc4ce8535e2a45e4eec33a96ef319b49f4976f` |

## Orders and release counts

I reconstructed the orders from the packed numerical Gram arrays for the 64 primary, eight extra and 32 paired panels. The last group also has key-line Grams. Integer cross-products order the signed cosine scores on query ID 64. The suffix starts at the readout and stops at the first depth reaching 90% of full query energy. All orders were strict. Every depth, inversion count, top-16 overlap and displayed centered cosine agreed with the earlier first-query archive. Four readout orders, all 104 suffix orders and all 32 key-line orders met Kendall $\tau\ge1/2$. None of the 240 orders was perfect. [Plan](../../plans/known-coverage.md) · [Archived comparisons](../../query-orientations/prices.csv)

For each proposed position I counted increasing prefixes by their length and final reference rank, using a prefix-sum tree. For fourteen probes, entries one through seven must come from the first half and entries eight through fourteen from the second. Each inclusion multiplies the mass by the specified integer weight. A finite geometric product gives the independent half-sample denominator. For seventeen probes the denominator is $\binom{64}{17}$. Enumeration on eight rows, monotone and reversed orders, and a single transposition across the split checked the counting convention. Every computed numerator and denominator agreed exactly with the source. [Independent calculation](check.py)

| Proxy | Probes | Positive panels | Expected releases | Expected wrong releases | Continued visits | Restarted visits |
| --- | --- | --- | --- | --- | --- | --- |
| Readout | 14 | 54 / 104 | 0.00000265685 | 0.000000304886 | 47,615.9985 | 47,615.9985 |
| Readout | 17 | 18 / 104 | 0.00000000461044 | 0.000000000119022 | 47,616.00 | 47,616.00 |
| 90% suffix | 14 | 104 / 104 | 33.81341 | 0 | 41,429.46 | 57,358.29 |
| 90% suffix | 17 | 104 / 104 | 19.83104 | 0 | 44,333.88 | 62,401.90 |
| Readout and key lines | 14 | 32 / 32 | 6.22968 | 0 | 18,432.00 | 34,688.90 |
| Readout and key lines | 17 | 32 / 32 | 2.79647 | 0 | 18,432.00 | 36,005.26 |

The positive counts, all group maxima and their panel IDs agreed. With a uniformly chosen readout panel the bad fraction conditional on release was 11.4755% at fourteen and 2.58157% at seventeen. The largest release probabilities across the 100 fixed bad readout panels were $2.15575\times10^{-7}$ and $9.89140\times10^{-11}$, respectively. The probabilities have different conditioning events. The expected counts need only linearity of expectation across these overlapping panels. [Original report](../../probes/known-coverage/README.md) · [Check output](check.txt)

For depth $L$, paid proxy depth $d$ and cap $q$, I priced each branch separately. Continued execution pays $64d+q(L-d)$ candidate visits on release and $64L$ on refusal. Restart pays $64d+qL$ on release and $64d+64L$ on refusal. Reusing the $q$ full probes leaves $64-q$ additional rows on refusal. Weighting the two paths reproduces every reported initial probe count, expected additional-row count and visit total. Add 744 query visits for either readout or suffix and 288 for key lines. Direct candidate costs are 47,616 and 18,432 for the corresponding groups. Both policies acquire every candidate proxy up front. The zero incremental traversal price for simultaneous key collection requires retaining enough state. Storage, repeated forwards, sampling and elapsed implementation time require further measurement.

Bank averages allow opposite behavior on an individual good order. Reverse the first 32 ranks and leave the rest in place. There are $\binom{32}{2}=496$ inversions and $\tau=32/63$. The mandatory seven probes in the reversed half expose an inversion with certainty. A uniform seventeen-subset can take zero or one from that half, giving positive release probability $[\binom{32}{17}+32\binom{32}{16}]/\binom{64}{17}$. The promise of certainty on identical orders permits this example. Coverage on future imperfect orders remains open.

## The finite classifier

I used the zero-logit construction with the head order supplied, exact candidate replies, known candidate norms of one and query norm $3/2$. The head puts IDs in order $16,\ldots,1,64,\ldots,17$. At rank $r$ place the perfect panel at slot $81-r$, covering slots 17 through 80. For $a$ first-half marks and $b$ last-half marks, assign slots $1,\ldots,a$ and $81,\ldots,80+b$ in increasing rank within each group. The largest allowed $a+b$ is 14. Unmarked rows retain their original slots. Sorting by decreasing slot puts the second marked group first in reverse order, followed by the unmarked ranks and the first marked group in reverse order. Thus a pair $r<s$ inverts exactly when $r$ is a marked first-half rank or $s$ is a marked last-half rank. The overlap counts $ab$ pairs. All five exhibited class minima reproduce, respectively, 508, 506, 508, 507 and 510 inversions. [Lower-bound construction](../../probes/known-lower/README.md) · [Finite classifier](../../probes/same-function.md)

At slot $k$ set $j=8k$. In a fixed coordinate layout for the two dyadic completions I checked the full matrix row and gradient norm for every one of the $64\cdot96$ ID and slot pairs. Each signed input times the readout multiplier two and the zero-logit loss derivative gives unit scale. For candidates the gradient blocks are $H_i,A_i^\top,e_i\theta^\top$. The query blocks are $H_q,b,0$. All choices have the same $A\theta=\ell\delta\mathbf1$ and $b^\top\theta=0$. Evaluating these before contracting with the input preserves the forward activations and logits for every input. Every raw readout gradient, the query and every unmarked full reply therefore agree. The changed entries of $A$ are outside the stated observations.

Place the variable-row differences divided by $\ell$ in the private rows of a matrix $S$. Its nonzero columns lie in the variable block. Then $S^2=0$, $S\theta=0$ and $b^\top S=0$. The private block $\ell I$ makes $A(I+S)$ insert exactly the desired differences. Since all 64 variable rows have length $R$, the direct shear obeys $\lVert S\rVert_{\mathrm{op}}\le\lVert S\rVert_F\le16R/\ell=2^{-12}$.

The three nonzero full-dot terms are $a_i/2,-a_i/2,3j2^{-34}$. At stride eight every subset sum is a multiple of $2^{-31}$ with fewer than $2^{24}$ units in absolute value. The binary32 checks reproduced $k2^{-30}$ after division by the supplied norm product in all 36,864 term permutations and both parenthesizations. At ID 1 with unit stride and $j=1$, adding $3\cdot2^{-34}$ to $a_i/2$ first loses the increment. This is a concrete boundary for a floating-point reduction. Recomputing both norms in a particular framework needs its own check. [Classifier check](classifier.py)

Fix the private random seed and pad its probes on the perfect panel to thirteen. On a marked instance avoiding that set, every reply agrees until the same release. The unchanged information includes the fixed labeled inputs and forward function. The two replayed censuses give minimum avoidance $231449819300/4611371862904>1/20$ across all 74,880 probe histograms. Averaging over the marked law and the private seed gives a fixed failing classifier instance with at least that release probability for each adaptive rule having perfect-order coverage one. This transfers the cap-13 lower bound. The comparison-only upper rule can use the same finite orders. Its universal upper-bound certificate has separate review scope. Giving a tester hidden matrix entries, a different forward contraction, or extra gradient measurements changes the observation model. The deterministic score-cutoff criterion and a speed advantage remain open. [Upper rule](../../probes/known-order/README.md) · [Cutoff criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)

## Replay

Run from the repository root with Python 3.11.15. The check verifies the pinned manifests and the raw-bank manifest entries, replays the original calculations, and compares the independent calculations. [Inputs](inputs.sha256) · [Transcript](check.txt) · [Review manifest](SHA256SUMS)

~~~sh
set -eo pipefail
r=artifacts/tc-followup/reviews/known-coverage
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
