# Independent review of common-rate clocks under regional mass inflation

I support the conditional retrieval theorem at repository revision `cd2a99f71a3226c7a119c3f5137653f484e9cf67` and frozen proof SHA-256 `2a1702d34b6117ad0681598b557c41914b0a841ebfb04de885e3c1d3a3423583`. I reproduced all three panel receipts. This gives an exact-real coupling and a bound on distinct headers and pool keys through the last sampling request. K3 additionally requires a deterministic ordinary-mass certificate or an exact scan, an indexed source of caps, and fully charged pinned costs.

## Adaptive sampling, pivot and work

Conditional on the rates and fixed call inputs, $T_i=-\log(1-U_i)/v_i$ are independent exponentials. The minimum has rate $V_R$. Given its value, the winning child has probability proportional to its total rate and the other child has an independent exponential residual. Completing the vector after adaptive exposure therefore preserves the group’s shared uniforms. Exact member rates must be supplied when a physical leaf is refined.

Condition on the outside marks and suppress all true hits inside a tested region $R$. Until the first actual hit in $R$, the resulting shadow and actual request histories agree. A qualifying member passes its leaf and every ancestor on that request. Hence the events of ever triggering and ever having a true hit are each determined by applying the respective shadow cutoffs to the original marks in $R$. The argument uses sample-based request decisions, coefficients fixed for the call, and inheritance of coefficients and rate upper bounds. False-candidate outcomes cannot select the next request in this work argument.

There is a shorter bound for the threshold used in the frozen replay. With $\gamma=\max C_{Rh}/\tau$ over the shadow requests and any admissible $M\le V_R$, increasing $M$ increases the clock cutoff $-\log(1-\gamma M)/M$ up to the unconditional branch. At $M=V_R$ the shadow trigger probability is exactly $\min(1,\gamma V_R)$. Choose an attaining request and put $z=\sum_{i\in R}w_{ih}/\tau$. A saturated row gives true-hit probability one. Otherwise independence gives a lower bound of $1-e^{-z}$ on the true-hit probability, and $\gamma V_R\le\kappa z$. Concavity on $0\le z\le1/\kappa$ and monotonicity above that point give

$$
 \frac{\Pr(R\text{ triggers}\mid U_{\rm outside})}
      {\Pr(R\text{ has a true hit}\mid U_{\rm outside})}
 \le \frac{1}{1-e^{-1/\kappa}}
 \le \frac{\kappa}{1-e^{-1}} < 2\kappa .
$$

The first factor is sharp for the sum-only test. At a dyadic root of $m\ge2$ rows give every row weight $1/(\kappa m)$ and use a unit window pivot and request $\tau=1$. Choose $v_1=1$ and all other rates $(\kappa m-1)/(m-1)$. The tight coefficient at the root is $1/(\kappa m)$ and $V_R=\kappa m$. The root triggers surely. A subregion containing row 1 has mean rate at most $\kappa$ and minimum rate 1. All other subregions have constant rates. Thus the global mass condition holds. The true-hit probability tends to $1-e^{-1/\kappa}$ as $m$ grows. The earlier rule that descends at half the maximum-rate threshold has its separate $2\kappa$ proof, which also checks.

In best-first pivot search, either the maximum is already known or an unopened maximizer has an ancestor on the frontier. Every expanded node therefore has normalized cap at least one for an expanding head. Its true mass is at least $1/\kappa$. At a fixed size the disjoint nodes charge the first-level sample union, whose expectation is $\sum_i\max_h w_{ih}\le s$. The same charging applies across all physical leaves because those leaves are disjoint. The dyadic level sum gives the advertised header bound and $3B\kappa s$ bounds all whole-leaf reads. This accounting requires unnormalized cap access before the pivot and charges repeated scratch computation, window, index construction and dense fallback separately.

## Examples and the simultaneous oracle

The single-node optimum is $\sum_i\max_h w_{ih}/D_{Rh}$. For any positive trial vector, comparing it to a feasible vector at their minimum coordinate ratio proves the lower bound for $F$. Using the trial vector proves the upper bound. The positive matrix in the depth argument has column sums at most $H(d+1)$, so a Perron vector supplies the claimed existence result. The finite-iteration lower and upper endpoints on the panel are binary64 diagnostics. Their computation does not require a general convergence claim for the iteration.

On the two-head hot/uniform example, each dyadic spine node must allocate at least $1/(2\kappa)$ of its mass to its right half. Iterating bounds the hot row’s share from above. Assigning exactly this fraction, uniformly within each right half, makes the per-row shares smallest on the outer half and meets every constraint exactly when the displayed spine inequalities hold. This verifies the lower/upper order $\Theta(d/\log(d+1))$ on the full tree with constraints down to pairs. The eight-row-leaf panel uses fewer levels. For the specified append-stable ring rates the root mass inflation is at most $1+d/2$. With all requests bounded below by a common $\tau_{\min}>0$ independent of $n$, the expected true union is at most $1+(n-1)/(n\tau_{\min})$. A last-level bound supplies this hypothesis on Li’s decreasing grid. A single unit window puts ordinary mass $1/(2n)$ on every pool row of the uniform head, forcing at least $\lceil0.95n\rceil$ exact pool rows for the 2.5% ordinary limit.

Mass and peak inflation also separate at constant $\kappa$. With a uniform head of pool weights $1/n$, a unit window, and $n=2^d$, use $v_i=(2/3)^{\lceil\log_2 i\rceil}$. Off-spine rates are constant. At a size-$2^j$ spine node, $V_R=2(4/3)^j-1$ and $2^j\min_{i\in R}v_i=(4/3)^j$. Its mass inflation is $2-(3/4)^j<2$ but its peak inflation is $(3/2)^j$. At $n=8$ the root ratios are $101/64$ and $27/8$. This is a separation for that particular cheap profile.

I integrated an adaptive three-row example by exact rational rectangles. The two-row region has rates $(1,2)$ and a disjoint singleton supplies outside randomness. The first-level hit in any of the three rows can affect whether the next request occurs. The second-level sum-only test saturates although the two true member cutoffs are each $1/3$. The trigger and true-hit probabilities are $681/1024$ and $1801327/4718592$. Actual and shadow event indicators agree in every rectangle. The same script checks every dyadic region in the constant-$\kappa$ separation through $n=2048$. [Exact small checks](check_small.py)

## Decoder receipt

I reran `profile_replay.py` with maximum and sum-only rate bounds, and `sparse_tap.py` with its chronological updates, on the committed seventh-panel manifest and its 16 hash-verified BF16 capture files across eight prompts and two layers. All 256 calls appeared exactly once. Reruns used Python 3.12.10 and NumPy 2.5.5. Their SHA-256 values exactly match the originals.

| Receipt | SHA-256 |
| --- | --- |
| `full.json` | `24383a1ab63aa1f76cf04bcf09f120dbbf280453d51187dcec9187e0316dd578` |
| `sum-only.json` | `31cf110b55aa3418a0537d4e03699a9be8e88e122c638dae0757a6635812e95e` |
| `sparse.json` | `fb9811ebe1e87915f17ae12b6ce33ec58ca3a654e70932987178a4ba3fc3b505` |

I separately inverted the level grid using $\max(0,\lceil-4\log_2(w/U)\rceil)$, censored at each head’s frozen stop. All signed-control SHA-256 values for the six-head first-entry matrix, heavy matrix and sampled union matched across 128 PG-19 and 128 RULER calls. Every call avoided fallback. I independently regenerated both live-root heaps, candidates, whole leaves and header counts, reconciled every profile’s raw-row and whole-leaf costs, and summed the signed control’s directory, prefix, refinement and tail charges. All arms share the same exact tail and sampled values. The baseline’s existing physical paid-line audit covers 16 representative calls. The independent all-call check here uses its recorded component ledger. [Panel verifier](check_panel.py)

With maximum-rate headers, fifth-percentile live-root raw margins were 58.93333 and 61.81496 bytes per pool row on PG-19 and RULER. The live-root raw bill beat the simultaneous-tree fit on 128 and 123 calls, respectively. Replacing maximum summaries by sums raised the two p95 header counts from 7,598 and 7,255 to 7,838 and 7,566. Raw whole-leaf margins were negative at the fifth percentile. The sparse tap’s margins after modeled state transfers were −40.71 and −34.13 bytes per pool row. These are byte-accounting results with free current caps. Query-specific cap construction and scratch remain unpriced. The prompts and repeated offsets yield correlated observations at one nominal length.

Run the three original commands in the packet README and compare the output digests above. The packet’s `check_boundaries.py --lp` reproduced 5,184 rational inequalities, 35 dyadic ring allocations and 300 small independent feasibility checks. For the additional reviewer controls, give `check_panel.py` the checkout at the reviewed revision, the captured BF16 directory and the packet directory containing all three JSON receipts. Use the same single-threaded array environment as the packet.

~~~sh
rtk proxy python3 -B check_small.py
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 \
  "$python_bin" -B check_panel.py "$repo" "$captures" "$packet"
~~~
