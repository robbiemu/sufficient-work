# What the sharp probe cap would buy on the saved rankings

On 104 saved first queries, the [fourteen-probe rule](../known-order/README.md) would approve the readout order on **less than three millionths of one request in total expectation**. With a proxy that reads deeper layers, approval rises to **33.81 of 104**. None of the 240 panel and proxy pairs had identical rankings. A guarantee of accepting every perfect order can therefore tell us little about typical coverage.

[Fixed comparison](../../plans/known-coverage.md) · [Panel source and assumptions](../../query-orientations/README.md) · [Exact calculation](check.py) · [Output](check.txt) · [Different prospective pilot](../../reports/measurements.md)

## Which probability?

Each proxy is ranked on the first validation query against 64 candidates. We compare it with the full gradient cosine order, breaking ties by ID. A bad order has at least 505 inversions, or Kendall $\tau<1/2$. Both policies approve exactly when the sampled orders agree on every pair. The fourteen-probe policy uses seven weighted positions per half of the proxy order. Its comparator uses a uniform 17-subset. All full orders are fixed before sampling. We integrate out all random choices on each panel. The [conditional study](../../query-orientations/prices.csv) was already available when the comparison was specified. These are retrospective expected counts on overlapping tasks, model sizes and loss views.

| Proxy and probes | Good / total | Panels with positive approval probability | Expected approvals | Expected wrong approvals | Maximum on a bad panel |
|---|---:|---:|---:|---:|---:|
| Readout, 14 | 4 / 104 | 54 | $2.657\cdot10^{-6}$ | $3.049\cdot10^{-7}$ | $2.156\cdot10^{-7}$ |
| Readout, 17 | 4 / 104 | 18 | $4.610\cdot10^{-9}$ | $1.190\cdot10^{-10}$ | $9.891\cdot10^{-11}$ |
| 90% suffix, 14 | 104 / 104 | 104 | 33.8134 | 0 | No bad panels |
| 90% suffix, 17 | 104 / 104 | 104 | 19.8310 | 0 | No bad panels |
| Readout and key lines, 14 | 32 / 32 | 32 | 6.2297 | 0 | No bad panels |
| Readout and key lines, 17 | 32 / 32 | 32 | 2.7965 | 0 | No bad panels |

Among the readout panels the maximum approval probability was $2.326\cdot10^{-6}$ for 14 and $4.490\cdot10^{-9}$ for 17, both on `160-bool`. With a uniformly chosen readout panel, the chance of a bad ranking **conditional on approval** is 11.48% for 14 and 2.58% for 17. These ratios are defined even though observing a release is remarkably unlikely. The 5% guarantee instead holds for the probability of approval conditional on any fixed bad panel. The other two proxies have zero conditional error on this bank because all their rankings met the target. Their maxima were .92045 and .82062 on `challenge1-text` for the suffix, .65630 and .51196 on `70-bool` for key lines. No direction or top-set claim follows.

## Count increasing subsequences

List the reference ranks in proxy order. On the first half let $T_{\ell i}$ be the mass of strictly increasing subsequences of length $\ell$ ending at $i$. With weights $W_i$ from the [sampler](../known-order/README.md#the-diagnostic) and reference ranks $r_i$,
$$
 T_{1i}=W_i,\qquad T_{\ell i}=W_i\sum_{j<i,\ r_j<r_i} T_{\ell-1,j}.
$$
Compute the analogous mass of length seven starting at each second-half position by reversing and negating the ranks. Sum products of the two masses for all increasing joins. Divide by the square of the elementary symmetric sum of degree seven on one half. For the uniform comparator use one pass with weights one and divide by $\binom{64}{17}$. These are exact integer counts. The calculation checks both extremes, a single inversion across halves, the nine-row reversal and a smaller instance by enumeration. The stored numerical Gram values are converted to integers before comparing signed squared scores. All panel depths, inversion counts, top-16 overlaps and displayed centered cosines match the previous archive.

## Costs with full fallback

Let $p$ denote a panel's approval probability, $q$ the cap, $d$ the number of candidate blocks already read and $L$ the full depth. Pay for the validation query, 64 candidate forwards and readouts, proxy computations and sampling. Then buy $q$ full gradients and complete all $64-q$ remaining ones on refusal, reusing the probes. Thus the expected number of completed rows is $R=64-(64-q)p$. With resumable passes the panel costs $64d+(L-d)R$ candidate block visits. Restarting every completed row after acquiring the proxy costs $64d+LR$ visits, plus any repeated forward work. For the readout $d=0$. For key lines every candidate already traverses all blocks. Charging only the traversal allows zero incremental visits with simultaneous collection, which may require computing and storing extra data on all candidates. Full restart shows the cost if no such state survives.

| Proxy and probes | Initial full probes | Expected added rows | Initial candidate visits | With continuation | With restart | Direct |
|---|---:|---:|---:|---:|---:|---:|
| Readout, 14 | 1,456 | 5,200.00 | 0 | 47,616.00 | 47,616.00 | 47,616 |
| Readout, 17 | 1,768 | 4,888.00 | 0 | 47,616.00 | 47,616.00 | 47,616 |
| 90% suffix, 14 | 1,456 | 3,509.33 | 20,608 | 41,429.46 | 57,358.29 | 47,616 |
| 90% suffix, 17 | 1,768 | 3,955.94 | 20,608 | 44,333.88 | 62,401.90 | 47,616 |
| Readout and key lines, 14 | 448 | 1,288.52 | 18,432 | 18,432.00 | 34,688.90 | 18,432 |
| Readout and key lines, 17 | 544 | 1,372.57 | 18,432 | 18,432.00 | 36,005.26 | 18,432 |

Add 744 query visits for the first two proxies or 288 for key lines to both paths. Prices are rounded. Direct scoring may omit sampling and the separate proxy comparisons. Include any memory or recomputation required to keep the states live, verification and the actual update in a timed comparison. This calculation makes no runtime prediction. A practical next question is how many **imperfect** rankings can be released safely if the user can pay more than the sharp minimum.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/probes/known-coverage
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
