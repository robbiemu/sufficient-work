# Independent review of the K3 stopping certificate

The two Bennett stopping rules support a failure probability of at most 0.05 per head and call for error above 0.05 times the true weighted value RMS. This conclusion assumes a fixed query and cache, exact real arithmetic and sample membership, independent fresh ideal uniforms by pool row, a positive known weight sum at each tested level, and dense fallback. A nonempty exact window ensures the positive sum. A maximum-normalized grid starting at one also includes a maximum row in the known sum. An empty pool can return the exact window. The portable theorem should spell out this convention or its domain.

I audited proof revision d10956f9ab0353869f6413a458f6c3273e88aa018b0c2ec7b1efd6b09dd9bcb4, replay_stop.py revision 971621a5a52c3a2c7965ede2502c1a75fabc91816ffd55ffdc8dc7a639a18f4d, and receipt 76fac863ad34a52b7c9c62a32907f6a34c3fa7a2040003c145a9374430b9cb94. The original procedure and candidate generator appear in [Li, §§4.1–4.4](https://arxiv.org/html/2610.24991v1#S4.SS1). Li's approximate retrieval proposition bounds denominator bias using expected omitted Horvitz–Thompson mass. [Li, Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9)

## Probability argument

- For either sign of the exponential tilt, convexity on the unit interval bounds the exponential of a weighted Bernoulli observation by the chord between its endpoints. Taking products gives the stated Poisson cumulant bound on either scalar tail. The deviation grows as the candidate mean moves away from the observation. Inversion therefore gives the stated one-sided confidence limits, including zero observations. Both endpoint maps increase with the observation.
- At a level with budget η, the two count tails together spend η/6. The lower second moment and upper centered-variance events each spend η/6. The Hilbert-vector event spends η/2. The union bound needs no independence among these events. Each light summand is centered with norm bounded by τR and second moment τ²p(1−p) times its squared centered value. The Hessian bound follows from sinh(t) ≤ t cosh(t). Its radial and tangential limits agree at zero. Iterating the cosh estimate and optimizing gives the claimed factor 2. The same exponent appears in [Pinelis, Theorem 3.4](https://arxiv.org/pdf/1208.2200#page=11).
- Fix first the deterministic radius implied by the true variance. The exponent decreases with variance because log(1+x)−x ≤ 0, and increases with radius. Comparing the observed radius to the deterministic radius on the confidence events justifies reusing samples for the variance and the stop. Bounding a tail directly at a random threshold would require a separate argument.
- Expanding centered numerator deviations gives D times the output error vector as Z minus the product of the denominator deviation and the centered estimated output. The expression under endpoint minimization is concave as the sum of a square root and a negative multiple of absolute distance. The true D lies between the two endpoints on the scalar events. The claimed RMS scale follows upon dividing by positive D.
- The anchor uses exact known weights only. Its index can be fixed mathematically before sampling, including when a live implementation discovers it through exact candidate recovery. At most 32 of 161 thresholds receive bonuses, even if the live traversal stops before discovering the nominal anchor. The base payments sum to 0.005 and the bonuses to at most 0.045. The six heads can share the uniforms. A 95% guarantee simultaneously over the group or over repeated calls requires its own allocation.
- If R vanishes the weighted numerator is zero. If the pool value bound is zero and the known numerator is nonzero, the output can still move with unobserved denominator mass. The replay keeps the count terms active. A vanishing true centered variance makes Z identically zero, while a finite upper confidence bound can still yield a conservative stop. The first successful test or dense fallback covers every grid outcome.

## Certified lower weights

For a true light hit at a given level, any observed quantity in [0,w] may be used as its lower weight. The sample may influence this quantity, since the exact empirical variance statistic with fixed true coefficients is pointwise bounded by the statistic computed from lower weights. The known light contribution to D and Q is likewise bounded pointwise by the corresponding true total. Stronger lower weights weakly improve each test. They move the lower denominator endpoint inward, increase the lower second moment, and decrease the variance upper endpoint. Concavity gives the monotonicity of the minimum over the resulting smaller interval. An exact lower score bound can be combined with an entry lower weight by taking the maximum.

Suppose a fixed score shift and row uniform apply throughout one head's consecutive grid. A true light hit first included at level e satisfies τ_e U ≤ w. For e>0, absence at e−1 gives w < τ_(e−1) U = 2^(1/4) τ_e U. Thus τ_e U is strictly above 2^(−1/4)w, safely including equality ties at entry. For e=0 the lower weight remains sound and its ratio to w can approach zero. Use the actual head's first exact membership. A group-level candidate clock does not establish membership for the individual head. Skipped intermediate levels weaken the geometric lower-factor guarantee, and a subsequent promotion to heavy calls for the exact weight. Charging the entry-state and membership work belongs to the live reader.

## Independent reconstruction

The frozen script reproduced the receipt byte for byte. A separate implementation in direct.py recomputed complete heavy and light masks and direct squared centered values at each threshold on all 256 group calls. It used independently inverted scalar limits and did not import the author's decision functions or earlier replay helper. The 1,536 heads visited 56,833 head-levels across the five policies. All four frozen policies matched on every first-stop level and every group union. The largest absolute difference in realized error divided by RMS was 1.49×10^−15. No frozen policy fell back on this panel.

| Policy | PG-19 p95 sampled pool rows | RULER p95 sampled pool rows |
|---|---:|---:|
| Li 161-level grid | 7,526 | 6,655 |
| Li 41 dyadic tests | 8,460 | 7,499 |
| Exact sampled light weights | 5,741 | 4,943 |
| First-entry lower weights | 5,741 | 5,006 |
| Zero lower weights | 6,344 | 5,462 |

The first-entry policy used fewer pool rows than the 161-level Li control on all 256 calls. Its unions equaled the exact-weight policy on 164 calls and exceeded it on 92. Its maximum realized RMS-scaled errors were 0.0112982 on PG-19 and 0.0125476 on RULER. The independent direct-all.json retains the six first-entry levels and group union for each call, including per-call worst error. Its SHA-256 is 3722edaa33b8848cc68340bcac4da04aa0e14c99382d6b271413786b5cb77a16. The script SHA-256 is 5af253d1e56bb325a38ed4256a4ce87dafd536b9bebd70ef8f1dc2b2fb982d39.

To reproduce the independent mask check with the pinned NumPy and complete panel, run the following command from the repository root.

```sh
rtk proxy env VECLIB_MAXIMUM_THREADS=1 PYTHONPATH=/private/tmp/rekv-mlx-pinned /private/tmp/sufficient-work-kv-round/capture/venv/bin/python -B /private/tmp/k3-bridge.N6nQ3k/review-stop/direct.py /private/tmp/sufficient-work-rekv-engineering.1Fs0sTnw/seventh-bf16 /private/tmp/k3-hierarchy.nWAE5t/seventh-manifest.json /private/tmp/k3-bridge.N6nQ3k/stop/levels.json /private/tmp/k3-bridge.N6nQ3k/review-stop/direct-all.json --all
```

## Settlement scope

These rates describe a fixed 32K cohort and one reproducible perturbation seed rule, with 128 calls per workload and p95 at rank 122. The exact-real probability bound is a statement for fresh randomness for a fixed policy. The floating-point replay uses a pseudorandom generator, dense score materialization and an exact-data pivot. Its reported group union directly measures sampled value demand. A K3 reader needs a separate charged comparison for the pivot, candidate generation, exact heavy comparisons, key and value reads, physical granularity, fallbacks, index space and append work. Recovering the exact threshold sample eliminates retrieval misses relative to that random sample. An original-softmax-mass bound for the unsampled regions is a distinct requirement of the K3 settlement criterion. No trace row-count result alone establishes that claim or a latency speedup.

## Maximum-norm guard and dense-RMS diagnostic

I checked guard_screen.py (3f981e96d7403b496970ea8247af8895be36bff9682a9630d4f0e7fca2e370d5), guard-screen.json (2e55f1df3f2c1a320dbff0bc7640accfaf61afcc507728a068ed64f016795245), and the published native-reader receipt at revision b8cfa9896a969b7dba3adb365ce7827de0de1aee (44924ee7fcd2bdd942a1e902f4d81d45e46d03e0bde625ae58c6e5d7dabf8ea6). The native pressure P bounds error divided by the maximum visible value-row norm. If 20 P times that maximum is at most the minimum visible norm, then it is at most the true weighted RMS. This implication uses only positivity of the softmax weights. Obtaining or maintaining the extrema still needs accounting in a deployed reader.

I reconstructed the theoretical exact-RMS comparison directly from all 384 heads' BF16 operands with the repository's outward score, exponential and nonnegative-sum enclosures. Each head's minimum-norm and exact-RMS comparisons were unambiguous and agreed with the guard receipt. The smallest clearance between the squared-RMS interval and the interval for the squared required scale (20 P times maximum norm) was 0.7096. The guard passed all six heads on 7 of 32 PG-19 groups and 6 of 32 RULER groups. With the true RMS supplied, the same emitted pressure passed 11 and 12 groups respectively. Individual passing heads numbered 85 and 74 for the minimum guard, 111 and 134 with the true RMS. These outcomes bound what this pressure conversion can certify on these saved returns. A tighter pressure or a different reader can have different coverage.

## Positive-base residual screen

I checked residual_stop.py (4dc361bb758e07de9123fd98122b60775eb77d73f589e60fc8966c95cdb4a476), its floors helper (534c8382ff9bebc41fca2fdaa3ad9d71d0ffd8051a4fd3a4cde06b4b6ecc2352), and residual-stop.json (f24e8bf3dd0290c7e9656d16330f6a107a7689e41ecf0d935490226492ea1074). For a deterministic base 0 ≤ bᵢ ≤ wᵢ, splitting wᵢ=bᵢ+(wᵢ−bᵢ) keeps the exact numerator, denominator and second-moment targets intact. Supply all three base moments as known and apply Li's four-event rule to the nonnegative residual weights at the original thresholds. Zero residual gives the exact output. Otherwise the whole-grid union and dense fallback give the same 5% weighted-RMS target per head in exact arithmetic with fresh independent row uniforms. Both the regional constant minimum and the rescaled previous-query profile floor satisfy the required inequalities under the screen's oracle inputs.

I verified all 960 model ledgers across 256 calls. Constant floors cover all calls, and the previous-query floor covers the 224 calls with an available predecessor. Each candidate union contains the exact residual sample and no case fell back in the receipts. I independently reconstructed the 48 first stopping levels, six heads in four policies on one group in each workload, from the BF16 operands with explicit per-threshold masks and previous queries. The sampled-row and potential-candidate counts all matched. The largest realized normalized error difference was 8.77×10^−17.

| Region size and base | PG-19 paired Li / residual p95 sample rows | RULER paired Li / residual p95 sample rows | PG-19 / RULER p95 modeled fraction of dense K+V |
|---|---:|---:|---:|
| 32, constant | 7,526 / 7,180 | 6,655 / 6,264 | 51.52% / 48.38% |
| 128, constant | 7,526 / 7,390 | 6,655 / 6,467 | 58.72% / 56.16% |
| 32, prior query | 7,858 / 6,529 | 6,767 / 5,403 | 65.64% / 59.84% |
| 128, prior query | 7,858 / 7,159 | 6,767 / 5,936 | 61.77% / 59.86% |

The byte model charges 256 bytes for each regional-max candidate key and each sampled value, 512 bytes per exact window row, and 520 bytes per constant region or 6×528 per prior-query region. It grants the exact regional residual maxima, the per-query score minima or anchoring factors, the previous-query score profile, and any arithmetic-error metadata. The modeled percentages are p95 of per-call ratios. Each variant's p95 modeled absolute traffic exceeds its matched Li fixed scan plus optimistic window/sample-pair comparator in each workload. For 32-row prior-query floors, none of 224 individual calls beat that comparator. The lower-modeled Li comparator includes 84 bytes per pool row and exactly one key/value pair per original sample and window row. Actual Li refinement and pivot traffic have their own costs. The comparison screens these proposed floors and leaves room for cheaper summaries or different selection.

The independent screen verification uses screens.py (705930eaae653633b810132f791b18ab82de88aef399ee5c74cb5b438a311c9b), direct.py above, and the pinned interval library (982a33387972c98d1aff4d1bd6744f6d94d6d38594d53945f053b5e2997e3f5c). Its receipt screens.json has SHA-256 b057c5aeef6b8850f71bc3ac23e0eefc01e44580e200ce7786b447f3a3df4ecc.

```sh
rtk proxy env VECLIB_MAXIMUM_THREADS=1 PYTHONPATH=/private/tmp/rekv-mlx-pinned:/private/tmp/k3-hierarchy.nWAE5t/documented-repro/scripts:/private/tmp/k3-hierarchy.nWAE5t/documented-repro/artifacts/kv-summary-sprint /private/tmp/sufficient-work-kv-round/capture/venv/bin/python -B /private/tmp/k3-bridge.N6nQ3k/review-stop/screens.py /private/tmp/k3-bridge.N6nQ3k /private/tmp/sufficient-work-rekv-engineering.1Fs0sTnw/repo/artifacts/rekv-engineering/panel/results/heldout-native-reader.jsonl.gz /private/tmp/sufficient-work-rekv-engineering.1Fs0sTnw/seventh-bf16 /private/tmp/k3-hierarchy.nWAE5t/seventh-manifest.json /private/tmp/k3-bridge.N6nQ3k/review-stop/screens.json
```
