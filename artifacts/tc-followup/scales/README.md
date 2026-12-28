# A change of coordinates can reverse the selection verdict

[LESSER §6](https://arxiv.org/html/2610.03702v1#S6) asks what makes output-layer gradients agree with a full-gradient reference. A necessary part of the specification is **the parameter metric of the reference**. Across 32 saved first-query comparisons, the readout met Kendall $\tau\ge.5$ three times in the trained coordinates. We varied one shared positive scale that leaves the function, residual stream and readout gradients unchanged. Exactly **17** requests can pass anywhere along this path, and a single scale attains all 17. The other 15 fail at every scale. Centered update agreement at .8 is possible for 14, with only one passing throughout.

These are [retrospective](../plans/scale-path.md) algebraic results on recorded numbers. The full model reselects its winners and defines the update metric at every scale. No second trial of a predictor, trained-model execution at the new scales or timing gain is claimed.

## One fixed intervention

Fix an orthogonal projection $P$ on one nonrotary output line per head, using the [weight-only rule](../selection/key_lines.py) at the original checkpoint. In every layer multiply the key affine map including bias by $I+(r-1)P$, and the query map by $I+(r^{-1}-1)P$. Use the **same** lines when moving between coordinates. The two operators are inverse transposes and commute with the rotary maps. Hence all attention scores, attention probabilities, residual outputs and logits are unchanged on every input in real arithmetic. The query and key projections themselves change.

This identity holds as a function of the parameters for fixed $P$. The chain rule multiplies parameter derivatives by the inverse transpose. Write $K,Q$ for the summed key and query gradient Grams on these lines, $G$ for the full Gram and $B=G-K-Q$. Orthogonality gives
$$
               G(r)=K/r^2+B+r^2 Q.
$$
The head Gram $H$ stays fixed. Only an orthogonal change of coordinates would guarantee preservation of every Euclidean gradient inner product for arbitrary vectors. An observer restricted to the function and the readout receives identical information at any two settings here. On a pair with opposite answers, no such observer can classify both perfectly. A randomized release rule with risk at most $\alpha$ on the failing instance can release with probability at most $\alpha$ on the other. Full query gradients, access to changed parameters and extra derivative probes need separate analysis. A [classifier construction](../probes/same-function.md) gives exact examples for an even stronger information model.

## The complete sweep

The [32 panels](../plans/depth-lines.md) are 16 matched prompt banks at each of two Pythia checkpoints, 70M and 160M. Each panel has 64 examples and four validation rows. Primary uses the first query. The companion averages all four before normalization. The head and full scores are the respective gradient cosines, sorted in decreasing order with zero-based candidate ID breaking ties. Centered updates for a set $S$ of 16 use coefficients $4\mathbf1_S-\mathbf1$ up to common scaling. Use the changed full Gram for both sets. The raw diagnostic uses $\mathbf1_S$.

| First query, 32 comparisons | Kendall ≥ .5 | ≥12 hits | Exact 16 | Centered ≥ .8 | Raw ≥ .8 |
|---|---:|---:|---:|---:|---:|
| $r=1/16$ | 1 | 0 | 0 | 1 | 2 |
| Trained $r=1$ | 3 | 1 | 0 | 1 | 8 |
| $r=16$ | 17 | 14 | 1 | 13 | 24 |
| Best common $r$ on $[1/16,16]$ | 17 | 14 | 3 | 14 | 25 |
| Best common $r>0$ | 17 | 15 | 3 | 14 | 25 |
| Some $r>0$ per request | 17 | 16 | 3 | 14 | 27 |
| Every $r>0$ | 0 | 0 | 0 | 1 | 2 |
| Query-balanced $r$ | 17 | 15 | 1 | 13 | 24 |
| Query-balanced by layer | 18 | 16 | 2 | 14 | 24 |

| Four-query mean, 32 comparisons | Kendall ≥ .5 | ≥12 hits | Exact 16 | Centered ≥ .8 | Raw ≥ .8 |
|---|---:|---:|---:|---:|---:|
| $r=1/16$ | 0 | 0 | 0 | 0 | 3 |
| Trained $r=1$ | 1 | 0 | 0 | 0 | 7 |
| $r=16$ | 17 | 13 | 1 | 15 | 24 |
| Best common $r$ on $[1/16,16]$ | 17 | 13 | 2 | 16 | 24 |
| Best common $r>0$ | 17 | 13 | 2 | 16 | 25 |
| Some $r>0$ per request | 17 | 13 | 2 | 17 | 29 |
| Every $r>0$ | 0 | 0 | 0 | 0 | 3 |
| Query-balanced $r$ | 17 | 13 | 1 | 15 | 23 |
| Query-balanced by layer | 17 | 13 | 2 | 15 | 23 |

Each maximum optimizes one column separately. Across **both** query definitions together, one common scale attains at most 34, 28, 4, 29 and 49 successes respectively. The [full report](report.txt) gives attained minima and maxima by model, changes of label and restricted-window results. These reuse the same data many times.

* On `70-program3` the native readout missed 891 pairs and kept five winners with centered cosine .04354. At 16 it missed 43 pairs but kept all 16 winners. Exact membership holds on just one open interval with endpoints near 10.00991 and 26.00173. The smaller ID wins each boundary tie and excludes a head winner in both cases.
* On `160-program1` centered agreement holds from about 3.85575 until about 4.67329 inclusive. The lower endpoint is a continuous crossing of .8 inside a fixed set. At the upper endpoint ID 8 still beats 16 by tie convention. Just beyond it the membership change ends agreement. At 16 the raw cosine is .94622 while the centered cosine is .73740.
* On `70-quartz1` the readout can achieve 12 hits only between about 23.37144 and 35.20942, **excluding the lower endpoint and including the upper**. At the lower tie ID 19 beats 25. At the upper tie ID 25 retains the last slot against 56. No positive scalar on this path reaches the Kendall or centered target.

## A choice before seeing candidates

Use the full validation gradient to compute $\kappa,\chi$, the squared lengths on $K,Q$. The query's squared length is $\kappa/r^2+\beta+\chi r^2$. For both coefficients positive its unique minimizer is $r=(\kappa/\chi)^{1/4}$. Apply the same formula per layer for independently variable scales. If both vanish every scale minimizes. If exactly one vanishes the infimum escapes to zero or infinity. Neither issue occurred. Under a prior change by $s$ the two coefficients become $\kappa/s^2,s^2\chi$, so the chosen relative scale becomes $r/s$. The resulting metric is invariant within the corresponding group with its fixed lines. Recomputing the singular lines would require a different argument.

Layerwise balancing can reach outcomes unavailable to **any** common scale even tailored to the individual request. In the 160M first-query comparison it attained 503 discordances on GSM8K (cutoff 504), 12 hits on `wiki2` and centered cosine .87490 on `wiki1`. These are three different panels. GSM8K still failed the centered target at .67537. The largest layer factor exceeded 652. We have no claim that a trained optimizer should use this metric. The formula is chosen without candidate data and still costs a full validation backward pass, direction extraction and projected query/key derivatives. Checking the result against the changed reference bought all candidate gradients. The separate [augmented key proxy](../reviews/depth-lines/review.md) addresses **the trained metric**.

## Certificate

All statements about the path are for the exact binary64 receipt entries treated as rational numbers. Rounding of the original derivatives and small gaps at crossings preclude extrapolation to exact derivatives or a floating execution of transformed weights. [Integer congruence](positive.py) confirms strict positive definiteness of the readout, the residual $B-H$ and both projected blocks in every layer, 640 matrices in total. A numerical Cholesky inverse only proposes an integer triangular matrix $Z$. Positive diagonal and strict row dominance of $Z^\top G_i Z$ are checked in integers. In particular these stored blocks admit a simultaneous orthogonal Gram realization. No zero norms or unresolved boundaries occurred.

Put $x=r^2/(1+r^2)$. Multiplying $G(r)$ by $x(1-x)>0$ gives the homogeneous quadratic
$$
                  (1-x)^2K+x(1-x)B+x^2Q.
$$
Let $d_i,n_i$ be a candidate's dot with the query sum and squared length in this scaled Gram. With common query normalization omitted, scores compare as $d_i/\sqrt{n_i}$. [Isolate](roots.py) roots of $d_i^2 n_j-d_j^2 n_i$ of degree at most six and discard those with opposite numerator signs. Numerator roots are separately isolated and disjoint from the relevant brackets. Coefficients of $(1-x)^{k-j}x^j$ obey Descartes' sign-variation rule via $x/(1-x)$. Zero variations exclude roots and one proves a unique simple root. For more variations subdivide at the midpoint by de Casteljau after converting to Bernstein coordinates. Refine with integer signs to open cells of width $2^{-72}$. The implementation refuses endpoints, exact grid roots encountered during isolation, unresolved multiplicities and relevant collisions.

Start with the order for $K$ at $x=0$ and [apply](path.py) each adjacent swap. Require the order for $Q$ at $x=1$. At a top-set change recompute the polynomials for squared lengths $X,Y$ and inner product $Z$ of the two updates. Positive $Z$ and $25Z^2-16XY\ge0$ decide agreement. Isolate this quartic on each mask, retaining its valid roots inside that mask's life. Equality passes there. At an order crossing choose the side with the smaller ID first. Across 64 requests there were **101,037** true swaps, 50,533 opposite-sign roots discarded, 1,803 top-set changes and only 310 points at which the five-label tuple changes. Every label-changing root has a distinct cell across the bank. Each root's full label tuple equals one adjacent tuple. Thus simultaneous extrema follow by merging ordered changes, including equality cases. The finite controls were checked by direct rational ordering, with the two prior scales reproduced before exploring the path.

In [path.json](path.json), `initial` and every `events` entry's second field list the five flags in table order. An entry `[a,after,side,cause]` identifies an interior root in $(a,a+1)/2^{72}$ on the $x$ chart. `side` is the tie winner L or R, `cause` a pair of IDs or a continuous threshold. [Balance](balance.py) encloses each multiplier $r^{\pm2}$ by consecutive multiples of $2^{-128}$ using integer square roots, propagates signs and certifies all adjacent comparisons and update thresholds. Ratios and cosines in the saved controls are for display only.

From the repository root, Python 3.11 and NumPy for positivity alone. The [inputs](inputs.sha256) include the paired acquisition receipts. No checkpoint or network access.

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/scales
shasum -a 256 -c "$p/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$p/panels.py"
python3.11 -B "$p/positive.py"
python3.11 -B "$p/roots.py"
python3.11 -B "$p/path.py" | cmp - "$p/path.json"
python3.11 -B "$p/balance.py" | cmp - "$p/balance.json"
python3.11 -B "$p/report.py" | cmp - "$p/report.txt"
~~~
