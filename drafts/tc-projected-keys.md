# When a checked rounding prefix pays for a second bank

On four fixed activation panels, a projected prefix cost **1.21 ms** to write during a necessary first solve. By the second 16-row batch it had earned that cost back against recomputation and both equally capped key caches. Over five batches it took **71.10 ms** against **85.47 ms** for fresh solves. If 1.79 MB of checked keys can be retained, or all batches are available together, the corresponding alternatives took about **23 ms**. The smaller cache is useful in a specific online setting.

[Frozen comparison](../artifacts/tc-decision-sprint/projection-plan.md) · [Writer and reader](../scripts/tc_projection.cpp) · [Driver](../scripts/replay_tc_c2_projection.py) · [All samples](../artifacts/tc-decision-sprint/c-projection.jsonl) · [Receipt checks](../scripts/check_tc_sprint.py)

## What is reused

For [C2a](../investigation/e43f7303-397c-41ae-b761-b8ff66e7d86e.md), keep the original $n=248$ by $d=896$ activations $X$, damping $\lambda=\|X\|_F^2/(50d)$, natural order and [fixed grid](tc-directional-prefix.md). New raw weight rows arrive in batches. Each row uses its own scale, computed from the maximum absolute weight. The normalized target is $3b_j/W$, with $W=\max_i|b_i|$ or 1 on a zero row. Round to nearest with even ties, clipping to $[-3,3]$. The first code is direct, including equality.

On the first batch perform the [checked moment calculation](tc-moment-suffix.md) on the remaining 895 positions. Its trial keys $y_j$ are independent of the weights. For $T=X_{:,j:}$, $F=X_{:,:j}$, $x_j=T_{:,0}$ and $k_j=(\lambda I+TT^\top)^{-1}x_j$, verification gives $\|y_j-k_j\|\le e_j$ and $\|y_j\|\le L_j$. With the same keys, a new weight row would need a forward sweep over all activations.

Instead, take $w=229$. Compute only the $w\times w$ product of the first $w$ activation columns transposed against trial keys 1 through $w$. This costs $nw^2=13{,}005{,}368$ product terms. At position $1\le j\le w$ use the first $j$ entries of that product's column, denoted by $z$. The target slope is $g=-F^\top k_j$. Let $A$ be an upper bound on the Frobenius norm of the first $w$ activation columns and $u=2^{-53}$. With $U=2^{27}$ and $t$ the integer vector nearest to $-Uz$, use
$$
 \|t-Ug\|\le \|t+Uz\|+U\big(2(n+1)u\,A L_j + A e_j\big).
$$

Indeed the matrix error of applying $F^\top$ to the key error costs at most $A e_j$. In each computed dot every term crosses at most $n+1$ roundings. Applying the [strict product argument](tc-fast-prefix.md#arithmetic-assumptions-and-checks) to the entrywise absolute matrix bounds the dot errors together by $2(n+1)u\,A L_j$. The same outward norms, lattice bounds, exact packing differences and finite-range checks apply. Use the ceiling of an outward bound. Truncate before any coefficient or allowance that does not fit. The next call first reads this [packed triangle](tc-packed-prefix.md) with integer arithmetic. The shortest successful prefix seeds a new checked suffix solve for the whole batch. Such a solve still needs $X$.

### Why the three allowances matter

In [Lean](../lean/DecisionCertificates/Prefix/Projection.lean), `shared_gain` proves the one prefix norm covers every stored position. `valid_of_key` derives the packet condition. `projected_screen` uses the original key residuals and the dot, packing and budget hypotheses to prove prefix and restart agreement. `boundary` takes $X=(1,0,0)$, $b=(2,4,24)$ and $U=8$. At the second column the true key is zero. The trial $y=1/4$, projection $z=7/16$ and stored $t=-4$ have errors of $2,3/2,1/2$ respectively in packet units. They add in the same direction. Allowance 4 produces center $5/8$, radius $1/8$. It abstains at the true even tie $1/2$. Allowance 3 would wrongly certify 1. This is an adversarial rational case for the inequality.

[`Reuse.projected_suffix`](../lean/DecisionCertificates/Prefix/Reuse.lean) composes the prefix, a common cut, the checked moment sweep and exact restart at any earlier certified length on the same matrix. It requires `Projected.Checks` for the packet, `Moments.ChecksFrom` for the sweep, positive energy, row width and packet scale. These hypotheses concern decoded values. The [executable integer verifier](../lean/DecisionCertificates/Prefix/Verify.lean) accepts a different construction witness. It does not run the C++ residual calculation. Input identity is essential. Changing $(1,1,0)$ to $(1,-1,0)$ preserves dimensions and damping, but at weights $(1/4,3/8,3)$ it changes the second scalar from $189/304$ to $39/304$ and the second code from 1 to 0.

### Comparison with retained keys

The FP64 control retains 53 leading keys and their two bounds. The FP32 control holds 106. Require nearest-even binary32 conversion on the checked nonzero range $[2^{-80},2^{80}]$ in magnitude and exact widening on readout. For narrowed trial $z$ and $\delta=2^{-24}$, $\|y-z\|\le\delta L$ and $\|z\|\le(1+\delta)L$. Carry $e+\delta L$ and $(1+\delta)L$, rounded up, for the distance and length. `Reuse.conversion_bounds` derives the two norm inequalities from componentwise errors. `checked_of_rounding` accounts for the conversion in the center error against the **original** residual. The dot against the computed moment $P$ costs an extra $\delta L\|P\|$.

A narrowed key can pass the distance bound and fail the residual criterion with the very same allowance. For $X=(1,1,0)$ the second key is $75/76$. For $z=16556463/2^{24}$ its distance is $3/318767104$, while the residual divided by energy in the scaled normal equation is $3/4194304$. These straddle $2^{-24}$. See `key_distance_not_residual`. An ambiguous compressed position triggers a fresh checked suffix before any exact repair. Both partial caches also pay for solving the uncached tail and joining the arrays.

## Five successive returns

The four panels use the two original input splits and layers 1 and 22 from the [previous comparison](tc-moment-suffix.md#matched-results-on-new-layers). The activations and first 16 weight rows were seen. Rows 16 through 79 were new to this comparison. The [capture manifest](../artifacts/tc-decision-sprint/c-matched-capture.json) and earlier first-batch code hashes were checked. This is a reuse experiment, with no additional layer holdout.

For each method and panel take one warm-up followed by six full returns in rotating order on a single Spark CPU worker. Report the median of the four panel medians in milliseconds. Each cumulative time sums the shared energy pass and the actual calls through that batch before taking medians. The first call includes any writing. Joint scoring receives all 80 rows at once and has no intermediate returns.

| Method | Bytes retained | Through 1 | Through 2 | Through 3 | Through 4 | Through 5 | Wall |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Fresh | 8 | 17.218 | 34.274 | 51.356 | 68.408 | 85.475 | 85.600 |
| FP64 keys | 106,032 | 17.152 | 33.388 | 49.614 | 65.828 | 82.046 | 82.167 |
| FP32 keys | 106,880 | 17.240 | 32.726 | 48.230 | 63.727 | 79.233 | 79.356 |
| Projected prefix | 107,196 | 18.366 | 31.568 | 44.755 | 57.916 | 71.102 | 71.210 |
| All keys | 1,790,032 | 17.345 | 18.909 | 20.449 | 21.984 | 23.516 | 23.587 |
| Joint | 8 | — | — | — | — | 23.231 | 23.261 |

On each panel even the fastest projection sample through one call lost to every fresh and partial-key sample. The order reversed through two, three, four and five calls. Between the full cache and the joint call, small timing differences do not identify a winner. Comparisons share resident widened inputs and constants. They charge per-row scaling, damping once, scans, trial solves, verification, conversion, sweeps, integer retries, repairs and retention. Wall also includes orchestration and ledger construction. Capture, loading, input checks, resident widening, comparison of outputs and prefixes, extra integer packet replay and hashing are outside the timers. The comparison and hashing overhead was not separately timed as originally planned. The unblocked reference generation including widening cost 194.98 ms in aggregate and the [independent integer audit](tc-rounding-audit.md) took 35.445 s.

All **286,720** codes matched the integer audit, including all 57,344 previously checked first-batch codes. There were four singleton ties and the smallest positive clearance exceeded $1.1001\times10^{-6}$ grid steps. All 256 rows in the 16 later projected batches reached the cap of 230. Each first call used only the direct code before its sweep. The independent reader also checked the first batch's projected values against the final codes, without logging those hypothetical prefix lengths. Every checked suffix reached the end. Neither retry nor exact repair occurred on these inputs.

| Method | New keys, first + each later | Verifier terms | FP64 activation bytes | Packet read bytes | Scan ms | Solve and check ms | Sweep ms |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Fresh | 895 + 895 | 611,878,000 | 37,301,184 | 80 | 0.189 | 77.561 | 7.622 |
| FP64 keys | 895 + 842 | 587,226,800 | 36,459,968 | 80 | 0.182 | 74.149 | 7.596 |
| FP32 keys | 895 + 789 | 555,056,240 | 35,618,752 | 80 | 0.184 | 71.278 | 7.612 |
| Projected prefix | 895 + 666 | 485,646,000 | 34,575,168 | 6,859,088 | 1.213 | 61.868 | 6.699 |
| All keys | 895 + 0 | 122,375,600 | 15,985,088 | 80 | 0.175 | 15.644 | 7.591 |
| Joint | 895 once | 122,375,600 | 8,882,368 | 16 | 0.101 | 15.781 | 7.133 |

Stage times sum each stage across a return before taking medians. The separate projection write cost is included in the first table. Verifier terms count the [block residual](tc-moment-suffix.md#work), excluding projection and proposal terms. Logical activation reads include $d$ columns for shared energy, $d+2a$ for each positive new-key width $a$, $d-1$ per completed forward sweep and $2w$ for projection. Packet readout costs 16 bytes for a direct code or $16+16(107188-16)$ per full projected batch. In these two categories together, projection actually **increases** logical reads versus fresh or partial keys. They exclude key access, serialization, raw weights, intermediate arrays and hardware caching.

The 107,536-byte ceiling covers reusable state, including 8 bytes for damping. Key storage charges a further 16-byte descriptor and an 8-byte propagation bound, then 16 bytes plus $8n$ or $4n$ per key. The packed triangle uses 107,188 bytes including its header. Empty and joint controls retain only the charged scalar. Transient space is extra. During projection a 454,336-byte key copy, 419,528-byte product and two 107,188-byte buffers can overlap, totaling 1,088,240 bytes in addition to the original keys. The test harness retains 143,360 bytes of code snapshots for checks. Solvers, moment state, partial joins, inputs, language object overhead and returned codes are outside the reusable-state ceiling.

## Failures and small checks

No numerical proposal or exact budget failure is a valid answer. At 16 rows a single unresolved final position would cost 245,031,936 units by the [rational solver estimate](tc-complete-prefix.md), over the 1,000,000-unit cap. Exact continuation requires the original inputs and extra rational work. The guard therefore certifies a return or reports failure on the measured configuration. Removing the cap permits rational repair subject to resources.

The [frozen self-test](../artifacts/tc-decision-sprint/c-projection-test.json) covered 1,182 key checks and 591 projected records. Independent review found an unmeasured boundary error. If **all** keys were cached as FP32, the driver skipped the widening performed during a partial join and the next call failed the reader type check. A two-column regression reproduced this. [Current tests](../artifacts/tc-decision-sprint/c-projection-boundaries.json) check the correction and retries. The [source deltas](../artifacts/tc-decision-sprint/source-deltas.json) recover the timed driver exactly. All measured FP32 reads used partial joins.

For $X=(3+2^{-22},1+2^{-23},0)$ and raw rows $\pm(127,135,0)$, narrowing forces a retry on the second scalar. Its positive value is about $2.5+1.7633\times10^{-8}$. Two fresh keys give $\pm(3,3,0)$ with no rational work. With $X=(3,1,0)$ the tie persists. A cap of 11 aborts, while 12 permits four remaining exact scalar solves and returns $\pm(3,2,0)$. The [independent replay](../artifacts/tc-decision-sprint/c-projection-review.py) checks [12 small banks](../artifacts/tc-decision-sprint/c-projection-review.txt) by rational feature elimination and one- or two-sample adjugates, including 15 truncations and 46 integer read retries.

The next cost question is whether fewer bits per slope extend the shared prefix enough to repay extra decoding, without allowing a single near tie to erase the gains across a batch.


A later [short exact continuation](tc-short-tail.md) handles one or two remaining columns on these shapes using a different budget. Its forced-tie runs measure the cost on the original activations and on a coupled example. The earlier cap and the earlier timings above are unchanged.
