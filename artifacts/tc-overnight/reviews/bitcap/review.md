# Review of the capped scalar family

**Verdict.** The proof supports equations (1)–(4) of [bounded-bits.md](../../shared/theory/bounded-bits.md) with their stated encoder and cap assumptions. The original output reproduced exactly. The scalar examples and numbers in the [explanatory report](../../reports/attainment.md) agree with the calculations below. This independent Codex review uses the [pinned inputs](inputs.sha256) on project base `40977a9`.

The decoder uses three fixed index fields, one shared weight, two product outputs, finite public real books, identity transforms and no per-draw decoder side information. A magnitude cap leaves precision free. The result addresses a family of scalar laws within the [finite-rate criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The full criterion remains open. The checks here exclude literature priority, external citations, measured checkpoint results and general matrix or vector codes.

## Four states at finite cap

With local deterministic encoders, any collision among three second targets $0,4,8$ costs at least $8/4=2$ when the two colliding predictions coincide. Hence below 2 the highs use distinct second words, and neither zero nor low can share the high weight. They must share the remaining weight. Its absolute ratio to the high weight is $t$. Merging second input 0 with $l$ costs at least $l^2g(t)$ after minimizing over the common high prediction. The first input 2 gives the independent quadratic $2(z-8)^2+t^2z^2$, minimized at $16/(2+t^2)$. At input 4 the prediction magnitude is at most $Mt$ for $M=A^2$. These yield both lower bounds together, even for signed books.

For $0\le t\le4/M$ the proposed words attain both bounds and fit at $M=8$ as well as larger $M$. On this interval
$$
 f'(t)=128t/(2+t^2)^2-M(4-Mt)/2.
$$
This expression is strictly increasing since $2-3t^2>0$ on the interval. The endpoint signs differ. Beyond that interval $f$ increases. Inverting the increasing $g$ and cutting off at the unique root gives (1). In particular $g(t_*)<2$ and $f(t_*)>0$. The exact-first code at budget 2 explains the jump. Negative budgets are infeasible.

At $A=4$ and $B=4/33$, $f'(1/8)<0$ and $f(1/8)=161/129$. At the same cap and $B=0$, the local optimum is 4. A joint encoder can use weights $(2,2,2,4)$ in state order, first decodes $(5/3,5/3,4,5/3)$ and second decodes $(0,0,2,2)$ for first loss $10/3$. This rules out extending (1) to joint encoding. The minimum second losses with exact first outputs are 2 locally and $4/3$ jointly.

## Why the grid and the leading pair are forced

On a fixed table with both errors tending to zero, each used pair has a unique limiting product. Tree normalization in a connected component of positive products makes every internal weight–private product converge to a nonzero value. This applies also to unused internal pairs.

* The high second products plus low require $mq+1$ different labels. The high first-to-second ratios plus low require $nq+1$ different private pairs, since low has diverging absolute ratio or zero denominator. Thus every weight and first word occurs on a positive first target.
* Zero's first pair forces two different components. Each component contains at least one weight and one first word. Its counts of those words are bounded by $m,n$. To cover $mq$ high second labels and $nq$ high ratios, every second word must be active and its component must attain both bounds. Two such components exceed capacity unless $m=n=1$. Even then, each component has only one first product and the high and low targets differ.
* All highs now exhaust the $mnq$ triples of one component because their target pairs are distinct. At a fixed first word, weight ratios are powers of $Q$. At a fixed second word, the $m$ second products are distinct. Their ratios force a common $l$ because $1\le l\le q<Q$. Ordering weights by magnitude therefore recovers every $a_i$ up to common scale. The remaining factors follow by exhaustion at a fixed row.

All second words belong to the high component. Zero and low therefore need the other weight, with $\liminf A|u|\ge c$. Zero's first word is high. The largest high row gives $\liminf A|v|\ge a_*b_0$ for each high first word and $\liminf A|w|\ge a_*$ for each second word. The first residual at zero and both second residuals yield $C_1,C_2$ exactly as lower bounds. The [local construction](../../shared/theory/attainment.md#the-family) attains both for $A^2\ge\max(c,a_* b_{n-1},a_*q)$.

For joint randomization, take a convergent subsequence of the probabilities of whole deterministic tables at common books. Each table with positive limiting mass has vanishing losses, so its coordinate bounds pass to the weighted sums by nonnegativity. This requires no uniform probability bound on disappearing tables. At $b=C_2$ the construction meets the budget exactly. At $b<C_2$ even a subsequence with first loss tending to zero would contradict the second bound. The unscaled lower limit is then positive, with eventual feasibility witnessed by $d=0$.

## Shrinking budgets

For each local table with positive limiting mass, $D_2=O(A^{-4})$ forces all $q$ second words and $m$ high weights. At second input zero a reused word must give vanishing products on both zero and low. Dividing by its products on each high row shows their shared remaining weight is eventually the unique smallest in magnitude. This selects the same index across those tables. All second words satisfy $A|w|\ge a_*-o(1)$. Summing the two costs over mass tending to one yields $\limsup A|u|\le\sqrt{Nb/2}/a_*$. The low first target alone gives (3), including common or private coins. Using the displayed $d$ realizes the limit.

For one-bit joint encoding, taking absolute values cannot increase either loss. On a subsequence with the smaller-to-larger weight ratio bounded away from zero, normalize the larger weight to one. Both products have bounded losses. Hence every private word used with positive limiting mass remains bounded in these coordinates. The limiting code is exact on the second task, giving the [exact-face bound](../../shared/theory/exact-faces.md#joint-encoders-with-one-bit-per-field) $10/3$. If the ratio tends to zero, a shared private word cannot fit both positive second targets. Each second word then has $A|w|\ge4-o(1)$ and has product bounded away from zero with the larger weight. Both zero second targets require the smaller weight, so $\limsup A|u|\le\sqrt{b/8}$. The low residual and the two available constructions give (4).

At $b=0$ the two limits are $4,10/3$. At $b=8$ they agree at $9/4$. At $b=128$ both vanish and the scaled first cost tends to $256$. The report's construction at $A=16$ gives $(1/256,1/512)$. For the uncapped example halving $t$ quarters both costs. The fixed-positive-budget interval uses $\eta=1/(8N)=1/32$. Read the report's fixed-assignment exponent $4/L$ under the [graph theorem](../../shared/theory/scale-graph.md#fixed-assignments) for vanishing infimum with no finite exact fit. At $L=0$ a passing assignment achieves zero eventually.

## Replay

The [independent checker](check.py) uses Python 3.11.15 standard-library rational arithmetic. It imports no project code. It solves the two private regressions by integer sufficient statistics. On an exact face, the three labels $0,4,8$ with only two private words force either a zero weight or a weight ratio of $1/2$ up to permutation. Enumerating both orders recovers the two endpoints on all 256 local and 4,096 joint tables, both uncapped and at $A=4$. The finite sweep matches all 35,840 evaluations and 1,152 second costs below 2, with 8,960 additional checks at $M=8$.

For the joint census, each positive entry in a private column supplies an anchor. Dividing each observed target there by its anchor imposes a finite limit on a weight ratio, including zero for a required separation. Multiplication along paths detects contradictions. All 31 survivors among 275,988 assignments modulo index permutations match the predicted grid assignments exactly. Direct capped witnesses meet the lower bounds from row and column maxima on every survivor. The [output](check.txt) also covers ten local constructions. These finite checks supplement the sequence proofs.

From the project root, with assertions enabled, run

```sh
set -e -o pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
review=artifacts/tc-overnight/reviews/bitcap
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
(cd artifacts/tc-overnight/shared/theory && python3.11 -B bounded_bits.py | diff -u bounded_bits.txt -)
python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
```
