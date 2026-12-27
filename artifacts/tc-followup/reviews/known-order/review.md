# Fourteen probes with the tentative order known

**Supported.** This independent Codex AI review checks the [upper proof](../../probes/known-order/README.md) and [integer certificate](../../probes/known-order/check.py) in the [bundle](../../probes/known-order/SHA256SUMS) with SHA-256 `09cd0a7005f113f40afac219f9ac01fd90dfbaf06656abb59c18127a9cd73195`. Fix two total orders on 64 IDs before sampling. Draw a seven-subset from each half of the tentative ranking, independently across halves and with probability proportional to the product of row weights within each half. The approval rule satisfies
$$
  \Pr(\text{approve})\le \frac{13987277527518}{2^{48}}
  \le 0.0496927923 < \frac1{20}
$$
when Kendall $\tau<1/2$. All identical orders pass. This establishes the upper side of the [planned comparison](../../plans/known-order.md). Necessity at 14 uses the [separate lower result](../../probes/known-lower/README.md). The cap counts probes through the decision. Refusal can still require the other 50 gradients.

## Deletions and the graph recursion

After resolving ties by the common priority, $\tau=1-2K/2016$. Agreement on a sample is exactly absence of an induced inversion. Swapping adjacent entries that are inverted in the reference list removes only that pair. The procedure samples from tentative ranks alone, so each swap can only increase the chance of agreement. This reduces every $K\ge505$ to $K=505$.

I checked the inclusion and exclusion arguments. For one distinguished weight $v$, the odds of inclusion are $v e_{s-1}/e_s$ on the other weights, with forced inclusion at capacity. The log-concavity argument in the proof makes the odds increase with $s$ and decrease with any competing weight. In particular the derivative sign for another weight is the sign of $e_{s-2}e_s-e_{s-1}^2$ on the residual list. This gives both inclusion endpoints and the avoidance bound by successive exclusions. On each positive-probability conditioning, factors for included rows cancel and excluded rows disappear. Counts in the two halves can differ after a hit.

Inside $F$, dropping arbitrary edges to reach $m$ enlarges the passing event. A maximum-degree vertex of degree $d$ leaves $m-d$ edges when missed. On selection, avoiding every neighbor is necessary. The sum of the neighbors' degrees counts every edge deleted with the closed neighborhood at least once, including edges at the selected vertex. Thus at most $d^2$ edges disappear, the degree cap remains $d$, and at least $s-1$ draws per side remain. A branch of probability zero needs no conditional law. For miss and hit bounds $L,J$ the maximum over the inclusion interval equals $J+(1-p_s)\max(L-J,0)$. Rounding $p_s$ down is safe even when $J>L$.

Inside $R$ the marks are fixed by the graph. A further deletion is defined even on samples containing the new vertex. Hence a provably impossible marked child rules out that choice of vertex. A feasible miss child already includes the probability of missing all the marks. Only the hit term needs the parent mark probability times the conditional inclusion and neighbor avoidance bounds. The graph bound can cap this sum for each degree before maximizing. Every feasible maximum degree is covered by $2m\le nd$, $d\le\min(m,n-1,D)$. Edge trimming occurs only in $F$. At depth 16 the remaining halves each have room for seven draws.

## Independent check of the marked maximum

Let $i\le j$ be the two mark counts and $h=i+j$. For a mark write $M$ for the larger unmarked side count. If it inverts $x,y$ pairs on opposite sides, all $xy$ cross pairs are residual inversions. Since $(M-x)(M-y)\ge0$, each mark contributes at most $M+\lfloor m/\lceil(64-h)/2\rceil\rfloor$ inversions with unmarked rows.

Scan each half from the center out. At a marked row let $c$ count earlier **unmarked** rows in this scan. In the smaller group the two side counts are $32-j+c$ and $32-i-c$. In the larger group the maximum is $32-i+c$. Including all possible pairs of marks therefore gives the necessary inequality
$$
 505-m-h\left\lfloor\frac{m}{\lceil(64-h)/2\rceil}\right\rfloor
 \le 32h-2ij+\binom h2
  +\sum_{i\text{ side}}\max(c,j-i-c)+\sum_{j\text{ side}}c.
$$

This also checks the submitted correction for reversed marks. The $c$ values are nondecreasing, so the terms using $j-i-c$ form a prefix of length $u$ with a consistent treatment of ties. Setting their $c$ values to zero can only increase the right side and the chance of avoiding the marks. A mark with $r$ inner marks has $w=32+r+c$. Substitution gives precisely (2). For fixed free distance sum, the balancing exchange in the proof is valid. The two new marked positions are free and distinct even at the minimum applicable separation of three. The two weights returned to the unmarked list have the same product and larger sum than the pair removed. The degree-seven coefficient cannot decrease. The stated balanced pattern advances one mark by one at each sum increment, justifying the early exit once the other sum reaches its minimum.

For an example at the actual threshold, mark $32,49,50,51,53,54,55,56,57,58$ and move them to the front in reverse order. The unmarked list stays sorted. Each mark inverts with every earlier ID, giving $31+474=505$ inversions. Ignoring reversals gives only $\sum w-ij=497$. Row 32 has 31 unmarked rows before it and 23 after it. The correction recovers all eight missing inversions. Any sampled mark forces a disagreement since the sample contains seven first-half rows. Direct avoidance gives approval probability about $0.0433885740$.

## Arithmetic and reproduction

The [independent calculation](check.py) uses the side-count inequality directly. For each prefix, mark count and score it retains every coefficient vector through degree seven of the unmarked polynomial that survives componentwise dominance. The next mark's score depends only on prefix length and count. Every unmarked update multiplies by $1+W_t X$ with nonnegative coefficients. A dominated vector can therefore be dropped for every continuation. Combining the two scans gives the exact maximum under the displayed necessary condition. Actual inversion graphs may impose more constraints.

The replay works upward in degree cap and downward in mark count, retaining the hit term even when the miss child has bound zero. It uses the exact lightest-row exclusion fraction in $F$ and rounds upper bounds outward at scale $2^{48}$. Packed polynomial coefficients cannot carry since through degree seven each is below $2^{32+7\,\mathrm{bitlength}(W_{31})}$. Only after obtaining the answer does [the replay](check.txt) compare with the submission. At scale $10^{10}$ the submitted bounds exceed or equal the independent ceilings by 0 to 19 units across all 32,384 cells of $F_7$ and by 0 to 2 across the 40,986 marked cells. Both methods agree on every empty marked support.

Both transcripts matched under Python 3.11.15 with assertions enabled. Run from the repository root.

~~~sh
set -eo pipefail
x=artifacts/tc-followup
for d in "$x/probes/known-order" "$x/reviews/known-order"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
done
~~~

The bound does not identify the worst permutation. Can the mark calculation and the conditional graph bound be tightened together to certify the exact risk of this sampling rule?
