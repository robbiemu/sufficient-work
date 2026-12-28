# Selection manuscript audit

This internal Codex review supports the 31 and 62 adaptive caps in [the note](../../papers/selection.md) at SHA-256 `623a3cc2c6f7b45f8346b7d45023af68a6627c0e6c7868551522bc5704651d9f`. The [input pins](inputs.sha256) identify the local evidence. Rechecking the revision after `b02471ff` confirmed the clarifications about query access, stack endpoints, the adverse gradient family, conditional moments, fixed pairs and the readout-only scale sweep.

## Proof and scope checks

* **Observation model.** Supply the full query separately, all readout gradients and optionally the lengths. Charge each distinct full candidate before the decision. With an unchanging total order, sampling both sides of a displaced pair exposes it. Perfect sets need defined updates for the direction upper bound. Authorizing the selection can save $64-b$ full rows. Obtaining the actual full update can cost more.
* **One exchange.** Differentiating the five parameters gives the stated gradient times $\sigma(1)$. The full orders have exactly the one changed pair. The centered fourth coordinates, after dropping the common factor, are $3/32,-1/32$. The other coordinates satisfy the same ratio, giving cosine $-1$. The changing ID is public in this example.
* **Adaptive paths.** The current outsider marks are unused in the left perfect panel and the current insider marks unused in the right. Thus both transfers survive arbitrary numerical decisions. Independent relabeling acts transitively given the sorted bad levels. Defer each assignment until its ID is requested. In the simulation without marks, discard a path only when it requests a draw **past** the stack end. A completed prefix may consume the last ordinary value. Inserting uniformly shuffled marks independently on each side then misses that path with probability $x_s y_s$. Averaging completed masses over the sorted lists gives $\sum_s z_s\le1$. The convex weight is in $[0,1]$ since $A\le x_s+y_s$. It costs $M_s(A-M_s)_+z_s$. At 30 and 61 the lower bounds are $62149297/1240574400$ and $5/96$. The next splits give $1683/39104$ and $1/24$.
* **Small check.** Shuffle I levels $(2,4)$ and O levels $(1,3)$ independently. Probe I first, then O after 4 and I after 2. Conditional on a $1+1$ split, the chance of missing both marks 2 and 3 is $1/2$. The unconditional mass on that split missing both is $1/4$. The ordinary path uses both stacks to their ends. This illustrates the conditioning error the [finite proof](../../probes/finite-keys.md) avoids.
* **One function.** At zero logit the loss derivative cancels the factor two. The candidate matrix derivative is $e_i\theta^\top$ and the query's is zero. The private coordinates contribute two copies of $\ell^2$ to the candidate squared norm across the two parameter blocks. The query norm is $3/2$. The hidden $-a_i/2$ cancels the head dot. Complete $v_i$ using $\sqrt{R^2-9\tau_i^2/4}$, a function of that row's level. The unit norm, balancing and two-block cosine inequalities hold uniformly for either update. The positive roots here can be irrational. [Binary32](../../probes/rounded.md) uses a separate completion and query contract.

## How far the negative results reach

The unrestricted coverage values follow from the minimizing splits and [numerical reduction](../../../tc-overnight/t/theory/minimax.md) applied to the row decoder. The finite gains assume arbitrary-precision coins. The [65-level switch](../../probes/alphabet.md) crosses 5% at 53 probes. At 67 levels the [additional replay](../risk67/check.txt) matches the lower count $4610/96768=2305/48384$ to the worst profile at cap 61. At 68 levels, joint omission on the common base costs at most $2/768$, giving a lower bound of $95/1664$ at 61.

**Boundary for the direction table.** Requiring local replies and free level assignments alone would be insufficient. Take the first two coordinates as head, $q=(0,3/5,4/5,0)$ and $s=\pm1$ for I and O respectively. For one-based IDs and any distinct levels $0<\tau_i<1/4096$, put
$$
a_i=s/8+i/2^{18},\quad z_i=-3a_i/4+5\tau_i/4,\quad
g_i=(3/4,a_i,z_i,\sqrt{7/16-a_i^2-z_i^2}).
$$
All rows are unit, the head order is strict and the full scores are $\tau_i$. Against the prototype with $a_i=s/8,\ \tau_i=0$, the last three coordinates change by at most $(1,2,1)/4096$. For the last coordinate the squared value changes by less than $1/4096$ and both roots exceed $1/2$. Thus each row moves less than $1/1024$. The prototype distance is $5/16$, hence all pairwise cosines exceed $.8$ and so do all raw comparisons. After $r\le4$ exchanges the prototype centered sums point the same way with lengths $12(5/16)$ and $(12-r)5/16$. Each perturbation is bounded by $24/1024$. Thus the 31-probe recall screen suffices for centered direction here. The manuscript's converse holds on the full class containing its one-exchange failures.

For zero updates, summing the omission certificates yields $62\|d_S\|^2$. The [splice proof](../boundary-game/review.md) uses strictly separated stratum means of the lengths, a 64-dimensional hidden space, and translation continuity for the observed sub-Grams. Its two disjoint exceptional omissions give the $47\alpha/96$ increment limit. At 5% the other branch yields $83/1280$. A visible nonzero projection excludes some defined perfect panels from coverage. In the [wide-gap family](../../information/wide-gap.md), matching all 63 replies multiplies the good-path mass by at least $\cos(\pi/(2L+2))$ on the bad prior. Taking the union over $L$ gives the $\alpha$ ceiling. Centered lengths can approach zero.

## Conditional and measured claims

Condition on all selection information and use the square-root scale for positive predicted norms. Distinct pair dots have zero covariance by integrating an unshared endpoint. The pair variance is $\operatorname{tr}(K_iK_j)$. For the simplex, $Z-.8X=(37/40)(u^\top v+4619261/4625000)$ with equal squared lengths. The [strict-gap limit](../orientation-tail/review.md) preserves this slope and sends the threshold to $-1$. At the endpoint equality passes. The separate fourth-moment assumption needs every active pair. Doubled triangles and cycles have multiplicities 12 and 24. The [corrected count](../../probes/tail-correction.md) bounds their weight sums by incident and disjoint squared edge products respectively, giving $15\kappa V^2/(d^2\mu^4)$.

Both Qwen replays matched. The [angle replay](../qwen-angles/check.txt) gives 310 misses among 2,040 supplied pairs. At dimensions 64 and 1,024 it releases 1,380 and 1,513 with zero and one miss respectively. The matching bound uses the unrounded mean on 24 panels. The [robust replay](../robust-all/check.txt) gives 789 span approvals and 793 universal passes under 330 bounds per panel on squared lengths, dots and symmetric query entries. Each other pair admits its own adverse PSD completion. The box allows repeated inputs to separate and holds each pair fixed. Refreshed keys change membership at 1,058 of 2,075 interior knots.

The [panel cross-check](panels.txt) matches the aggregate labels. Qwen's tied readout contribution can differ from a projection. Kendall $\tau\ge1/2$ is a separate ranking target. The augmented all-layer proxy passes it on 32 first queries. Holding nonrotary lines fixed, inverse affine scalings preserve dots and transform derivatives by the inverse transpose. The readout-only controls match at $r=1,16$. Exactly 17 can pass on the recorded path. This checks stored labels and controls. Root isolation, model execution, timing, acquisition chronology and external papers were outside this replay.

[T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) requires deterministic individual cutoff decisions and savings. [T1c](../../../../records/7176d152-6714-4b3a-91ec-f008325c9add.md) asks when every selected row is guaranteed to beat every outsider. Neither criterion follows from the positive-risk limits or fixed-pair checks here. The [earlier T1c record](../../../../records/a3e61e6b-f580-43f8-b40d-e7a48623ff4c.md) uses separate cohort Grams. A follow-up could bound the probe cost when a positive lower bound on both centered lengths is supplied.

## Replay

Python 3.11.15 from the repository root, with standard-library code and assertions enabled.

~~~sh
set -eo pipefail
x=artifacts/tc-followup/reviews
r="$x/selection-audit"
shasum -a 256 -c "$r/inputs.sha256"
for s in check panels
do
  python3.11 -B "$r/$s.py" | cmp - "$r/$s.txt"
done
for b in "$x/risk67" "$x/qwen-angles" "$x/robust-all"
do
  shasum -a 256 -c "$b/inputs.sha256"
  (cd "$b" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$b/check.py" | cmp - "$b/check.txt"
done
(cd "$r" && shasum -a 256 -c SHA256SUMS)
~~~
