# Two successive requests for the same softmax candidates

A 7,133,184-byte summary built during the first request paid for itself on the second on both public panels. With setup and repair included, answering both calls took **13.29 vs 23.42 seconds** on code and **12.82 vs 22.46 seconds** on prose compared with recomputing twice. Keeping the full candidate distributions saved another 0.70–0.80 s for about 196 times the retained array payload. If both requests are available at the outset, a single joint computation was faster than the compact plan too.

[Plan](../artifacts/tc-decision-sprint/reuse-plan.md) · [Implementation](../scripts/replay_tc_t2_reuse.py) · [Code measurements](../artifacts/tc-decision-sprint/t-reuse-public_code.json) · [Prose measurements](../artifacts/tc-decision-sprint/t-reuse-public_prose.json) · [Audit](../scripts/check_tc_sprint.py)

## What arrives when

Use the same frozen 151,936-class head, width 896, 1,152 candidates, features and labels on both calls. The first four validation positions are 0, 12, 24, 36. The next four are 4, 16, 28, 40, different positions in the same four parent documents. These are offsets 0 and 48 in the [shared-pivot archive](../artifacts/tc_t_shared_spark.json.gz). Test both zero and the archived .90 cutoff for every query, interpreting the finite binary32 word as an exact dyadic. Both cutoffs share the same products. This is exploratory reuse of known candidates.

The harness validates the inputs and prepares both references in advance. Each online scorer finishes the first answer without access to the second validation panel. Each computes the full guarded candidate product on the first call. The fresh control repeats that work. The full control retains all computed off-label probabilities, the off-label sum and a guard per row. The compact plan stores a short list plus a bound on the rest. The joint control can see both panels before answering either. Every method computes a head norm bound once and pays for the same candidate maximum scan on each initial full-product pass, even if that maximum is subsequently discarded. All use the same FP32 candidate, FP64 validation, FP64 repair and exact fallback routines under the [strict arithmetic contract](tc-strict-product.md). None packs the candidate to BF16.

## Signed interval at a general cutoff

As in the [ranked-tail derivation](tc-ranked-tail.md), set each distribution's own label probability to zero, denoting the resulting vectors by $p^0,q^0$ and their sums by $P,Q$. For labels $y,t$ and $H=x^\top v$, the score is
$$
 S=H(A-B),\qquad A=(p^0)^\top q^0+[y=t]PQ,\qquad
 B=p_t^0 Q+q_y^0 P.
$$
The compact writer keeps the 512 largest computed off-label candidate probabilities with IDs $K$, a shifted maximum and partition, $P$, an error factor and the maximum and sum of the remaining probabilities. No query identities enter this summary. On the next panel let $J$ collect all validation labels and the top 512 off-label IDs per validation row. Probe the head once on the union, with the same FP32 lanes and frozen weights. Append the cached maximum for mass formation and divide by the cached total. Check exact numerical equality on all overlaps with $K$. The [kernel](../scripts/tc_strict_dot.cpp) must reproduce the original per-class products in these gathers. A changed head, feature or arithmetic contract invalidates reuse.

Compute the positive term on $J$ and $K\setminus J$ plus the label term, giving $a$, and compute all of $B$, giving $b$. In the computed arrays, zero $K$ on the candidate side and $J$ on the query side to obtain $u,w$. The unseen dot product is nonnegative and bounded by
$$
 t'=\min(\|u\|_\infty\|w\|_1,\ \|u\|_1\|w\|_\infty).
$$
This uses the single-block control from the ranked test. Including a queried coordinate in the candidate tail can only loosen this bound. It does not double-count the inspected sum.

For each logit radius $r<16$ use $F=s(1-r/32)^{-32}$ with $s=1+2^{-32}$, evaluated by reciprocal and five squarings. With $G=(F_x F_v)^2s$, enclose the alignment by
$$
 [\,a/G-bG,\ G(a+t')-b/G\,].
$$
Round endpoint operations outwards and multiply by the feature-dot interval using all four corners. The mass calculation has log error at most $T=2^{-38}$ before logit uncertainty, and a positive reduction has log error at most $R=2^{-35}$. Writing $u_0=2^{-53}$, a normalized entry or off-label sum has log allowance $2r+2T+2R+2u_0$. For two entries and the further positive reductions and scalar operations, the extra allowance beyond $2(r_x+r_v)$ is bounded by $4T+6R+68u_0<2^{-32}$. Both arguments of the minimum admit the same multiplicative inflation. Five factors of $s$ cover this and rounding in $G$. This argument imports the lane, range, mass and underflow conditions of the dense contract. It is a mathematical error budget. The [Lean budget theorem](../lean/DecisionCertificates/StrictCutoff/Inflation.lean) identifies how the term bounds and endpoint rounding imply a sound decision.

Accept when the lower endpoint exceeds the cutoff, reject when the upper endpoint is at most the cutoff and request repair otherwise. An incomplete candidate triggers a whole FP32 recomputation shared across all four queries and both cutoffs, with validation masses still resident. Replace only the pending flags. Then apply FP64 and, if needed, exact repair. A failed input or arithmetic check aborts. For example with a flat four-class head, $y\ne t$ and $H=\pm1$, the score is $\mp1/4$. Even when all relevant classes are inspected the inflated interval can straddle that exact cutoff. The exact repair rejects the tie. The small controls include the immediate representable neighbors of both cutoffs.

## Returned work and cost

On one Spark CPU worker rotate through four methods after one warm-up and record three full returns each. Times are medians in seconds. Setup includes the norm scan and any joint concatenation. Call 1 includes cache construction. The total uses each actual sample sum before taking its median. Wall adds inter-call bookkeeping and return auditing. The last column also adds the common input checks once (0.380 s code and 0.379 s prose). File I/O, pin verification, separate guarded FP64 reference construction and eventual cache destruction are outside these costs.

| Data | Method | Head products | Setup | Call 1 | Call 2 | Total | Wall | Wall + checks |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Code | Fresh | 352,643,456 | 0.162 | 11.643 | 11.618 | 23.417 | 23.417 | 23.797 |
| Code | Compact | 184,240,256 | 0.162 | 12.506 | 0.623 | 13.291 | 13.292 | 13.672 |
| Code | Full | 177,613,184 | 0.162 | 11.622 | 0.697 | 12.490 | 12.491 | 12.871 |
| Code | Joint | 177,613,184 | 0.163 | 12.340 | — | 12.503 | 12.503 | 12.883 |
| Prose | Fresh | 355,074,432 | 0.103 | 11.228 | 11.126 | 22.457 | 22.457 | 22.836 |
| Prose | Compact | 184,696,064 | 0.102 | 12.132 | 0.583 | 12.819 | 12.820 | 13.198 |
| Prose | Full | 180,044,160 | 0.102 | 11.234 | 0.784 | 12.120 | 12.120 | 12.499 |
| Prose | Joint | 180,044,160 | 0.102 | 12.061 | — | 12.163 | 12.163 | 12.542 |

The compact writer added 864 ms on code and 889 ms on prose inside the first pass. On the next call $|J|=1,796$, so each panel pays 2,068,992 candidate probes. There are $4\times151,936=607,744$ validation products per call. For $b$ rows needing FP32 rereads and $w$ needing wide repair, charge another $(b+w)151,936$ products. This includes the probed rows again, 53,880 duplicate probes on code and 30,532 on prose in the FP32 rereads. No measured treatment required an exact tie calculation. The compact reader skipped the dense second call on 1,122 code candidates and 1,135 prose candidates, saving 168,403,200 and 170,378,368 total head products against fresh scoring.

| Compact second call | Zero pending / 4,608 | .90 pending / 4,608 | $b$ | $w$ | Validation ms | Screen ms | FP32 repair ms | FP64 repair ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Code | 32 | 0 | 30 | 4 | 79.71 | 148.35 | 316.93 | 77.55 |
| Prose | 12 | 5 | 17 | 10 | 79.96 | 144.27 | 165.97 | 193.07 |

The compact cache holds $12\cdot512+48=6,192$ bytes per candidate. The full cache holds $8(C+2)=1,215,504$, or 1,400,260,608 bytes total. Each method keeps an 8-byte norm bound. Ordinary validation payload is 4,862,016 bytes for four queries. The compact second call's 11,921,056 bytes of validation state **include** 6,436,864 gathered weight bytes, ID and slot arrays and tail summaries. Working tiles, inputs, allocator overhead, output flags and masks are separate. This is an array inventory, not a peak memory measurement.

Every timed return matched a separate guarded FP64 run, across 18,432 comparisons per domain. First-call hashes also match the [precision replay](tc-head-replay.md). At the second .90 cutoffs the accept counts by query were (16,26,5,15) and (128,121,106,110), matching the shared-pivot archive. The [small exact controls](../artifacts/tc-decision-sprint/t-reuse-test.json) include 1,182 score intervals, 2,376 comparisons, 36 compact rereads and nine rational repairs. Agreement on these finite cases does not prove the arithmetic contract.

The favorable comparison here requires a second request with unchanged candidates and head. If there is only one call the compact writer adds work. If both panels are known in advance, compare to joint scoring. A future test should vary the retention budget and use unrelated new validation parents, keeping the full-cache and joint controls.

## Which equalities can be trusted?

The [overlap proof](../lean/DecisionCertificates/StrictCutoff/Overlap.lean) proves the gradient identity and the peak-times-sum bound for **arbitrary** inspected sets. The implementation chooses large entries for efficiency. Correctness depends on using the same probabilities where those sets overlap. In exact arithmetic, `Summary.Valid` equates the stored sums, peaks and entries to the corresponding quantities on a common vector. One should not apply those equalities directly to the cache words. On a flat six-class head the common off-label entry $f$ obeys $6f=1-2^{-54}$. The computed off-label sum exceeds $5f$ by $3\cdot2^{-55}$ and the three-entry tail sum exceeds $3f$ by $2^{-55}$.

The numerical route is `Inflation.checked_gradient`. Use the **true** normalized probabilities, actual inspected sets, exact inspected and negative terms $I,B$, and the exact peak-times-sum bound $U$. The stored terms need only satisfy
$$
 0<G,\qquad a\le IG,\quad I\le aG,\quad b\le BG,\quad B\le bG,\quad U\le t'G.
$$
Together with the feature interval these form `Budget`. The output interval must contain all four exact endpoint products (`Corners`). Under those hypotheses Lean proves strict agreement including the specified fallback on abstention. `Inflation.crossing` shows why two products can be insufficient. Take flat probabilities over four classes with different labels, $H=1$ inside $[-2,1]$, $G=2$, $a=1/8$, $b=3/8$, $t'=0$. The true score is $-1/4$. Pairing endpoints in order gives $11/8$ and $1/16$, both positive. The four-corner hull is $[-11/16,11/8]$ and requires repair at zero.

The [kernel check](../scripts/check_tc_t2_cache.py) exercised the inequalities individually on [288 cases](../artifacts/tc-decision-sprint/t-cache-boundaries.json) with 896-bit directed exponential bounds, exact feature products and dyadic corner calculations. The feature dot was negative in 108 cases, zero in 48 and positive in 132. The checks include a logit span of 256, near the arithmetic limits. They exercise the actual compact reader and do not substitute exact normalized sums for its computed reductions.

### A cache invalidation test

Take $d=16$, six classes, $k=2$, zero-based labels $y=0,t=1$. Set the first four columns of the head to
$$
 (0,11/16,11/8,35/32,0,0),\quad
 (0,11/16,11/8,35/32,0,4),\quad
 0,\quad
 (0,0,13/8,0,35/32,11/16),
$$
with zeros elsewhere. Use $x=e_0+e_2$, $x'=e_1+e_2$, $v=e_2+e_3$. For the first candidate, $K=\{2,3\}$ and $J=\{1,2,4\}$. Changing the candidate to $x'$ changes a logit outside both sets. The probe at class 2 agrees exactly. Reusing the old cache anyway gives an interval inside $[-0.056798,-0.005831]$, while the true new score is between 0.053946866852804731 and 0.053946866852804732. Refreshing gives an interval inside $[0.050450,0.064355]$. The failure is reproducible with the guarded reader when its immutability requirement is violated.

Even exact sums cannot establish that a probe is current. `Overlap.stale_probe` uses two candidate probability vectors $(1,2,4,3,1,1)/12$ and $(1,1,4,3,1,2)/12$ with **identical** retained state, and validation probabilities $(1,1,5,1,3,1)/12$. In units of $1/144$, the first has inspected term 26, negative term 33 and omitted contribution 1 with upper bound 4. Its score at $H=1$ is $-6$. Pairing the stored summary with the other candidate's probes gives a lower bound of $26-22=4$. Matching dimensions and overlap tests are useful diagnostics. The caller must bind each entry to the same candidate, label, weights and arithmetic throughout.
