# Independent check of the two 96-bank certificates

**Supported, conditional on the supplied bank frontiers.** At the prespecified midpoint, sharing activations raises the optimum first squared error by about **34.993496** while saving **4,137,984 bytes** in the fixed W4A8 fields. Sharing also raises the optimum at every second-error budget feasible for both policies. This last statement follows from the exposed vertices alone.

The [study](../../plans/fused.md) and [midpoint extension](../../plans/fused-midpoint.md) use 168 isolated projections. This review checks the [stack](../../shared/fused/stack.json), the [separate](../../shared/fused/point-separate.json) and [fused](../../shared/fused/point-fused.json) proofs, and the corresponding numerical claims in the [report](../../reports/fusion.json). [Input hashes](inputs.sha256) identify the evidence on base `40977a9`. The [independent checker](check.py) uses only the Python standard library and imports no study code. All comparisons of losses use integers or rational numbers. Displayed decimals are rounded. [Replay output](check.txt) includes exact endpoints for the joint interval and uniform bounds.

## The midpoint

The second-error budget is the mean of the separate hull's two endpoint abscissas, about 102703.370479192210. The unit in both tables is $2^{-160}$. Each row below gives first-error values and the second-budget interval certified for that optimum.

| Policy | Expected lower bound | Deterministic optimum | Last exposed vertex | Interval start, included | Interval end, excluded |
|---|---:|---:|---:|---:|---:|
| Separate | 102668.073081415 | 102668.129376757 | 102668.368046769 | 102703.367834627 | 102703.370571687 |
| Fused | 102703.109224318 | 102703.122872593 | 102703.845355243 | 102703.348412651 | 102703.370531343 |

Both witnesses strictly improve on the last exposed vertex. Their difference is exactly $5288067579325553863235897/151115727451828646838272$, about 0.0340841% of the separate optimum.

For each witness, I summed one entry from each bank. I checked all split positions and recursively covered the Cartesian product with disjoint ranges. The 340 separate and 597 fused leaves all use prices. For a leaf with price $p/q$, write $(b,a)$ for second and first costs in integer ticks. Sum the local minima of $p b+q a$ in the leaf to get $M$. Any strict improvement on integer first cost $C$ at budget $t$ would force $M\le p t+q(C-1)$. Every leaf strictly reverses this inequality at the midpoint. The five separate and eight fused zero prices impose no upper limit. For the remaining leaves the smallest $(M-q(C-1))/p$ gives the exclusive endpoint. The witness itself sets the inclusive start. These intervals are maximal for the displayed witnesses and these literal strict tests. At equality a test expires. The true optimality interval could be longer.

## All budgets

I decoded all 444 exposed choices and verified the supporting linear inequality for each of 442 edges against **every** bank alternative. Endpoint sums certify the feasibility threshold and final first-error floor. Interpolation is attained in expectation by mixing the two endpoints. The deterministic optimum lies between that interpolation and the last feasible exposed first cost. For an edge falling from $A$ to $B>0$, those brackets give absolute and relative errors strictly below $A-B$ and $(A-B)/B$ before the right endpoint. At the endpoint the prefix changes. The maximum bounds are below 9.903166 and 0.009638% for separate, and 9.959577 and 0.009691% for fused.

For example, the first common cell starts at about 102620.553495 and ends just before 102620.557023. The fused interpolation at the right edge exceeds the separate feasible prefix at the left by about 171.177706. This proves strict loss throughout that cell. More generally, let $L$ be the interpolated curve, $U$ the exposed prefix, and $D$ the deterministic optimum. On each union cell $[b,e)$,

$$
L_f(e)-U_s(b) \le D_f(t)-D_s(t) \le U_f(b)-L_s(e).
$$

Both interpolations decrease or stay flat. I evaluated their supporting lines directly and checked each reported cell. Across 367 finite cells and the constant tail, the smallest lower bound is about 20.964459359 and is attained on the tail from budget 102837.691078460 onward. The largest upper bound is about 178.826083379. It is strict because only the first cell reaches this envelope bound and the separate interpolation strictly decreases there. Between the separate and fused feasibility thresholds, about 102594.338454 and 102620.553495 respectively, only separate is feasible.

## Charges and scope

Per projection with $m$ rows and width $k$, fixed weights cost $m(k/2+2)$ bytes. Each paid activation costs $64(k+2)$ bytes for two batches. The [registered fields](../../plans/shared.md) therefore cost 179,521,536 weight bytes in both policies and 15,750,144 versus 11,612,160 activation bytes. Totals are 195,271,680 and 191,133,696 bytes.

| Policy | Prior expanded pairs | Boxes | Build charges | Verification charges | Sum of point charges | Point reservation |
|---|---:|---:|---:|---:|---:|---:|
| Separate | 2,354,807 | 679 | 240,586 | 134,429 | 375,015 | 36,531,140 |
| Fused | 2,648,508 | 1,193 | 460,485 | 314,882 | 775,367 | 38,259,284 |

Both prior logs stop after 90 banks at the next memory precheck. I verified their width arithmetic, the proof sizes, cache interval counts and leaf reads. Build counts use logged ordering and finishing counters. The [driver](../../shared/measure_point_checked.py) tests a subtotal with two fewer 96-entry passes. The [report](../../shared/fusion_report.py) correctly includes initial feasibility, incumbent and witness passes. With $n$ local alternatives across $k$ banks, each box costs at most $n$ new local entries, $n-k$ edges, $n-k$ extra alternatives, $2k$ current entries and $n$ verification entries. Thus $4n$ per box plus $3k$ overall covers these charges even without relying on the two logged counters. Both reservations fit the 40-million point limit and remaining 50-million allowance.

This checks the saved optimization and fixed fields. I did not rerun a data search, time the solver, regenerate the bank curves, or independently establish the rank and compressed transport premises. The full deterministic staircases remain incomplete. The isolated calibration objective gives no end-to-end inference guarantee or lower-cost sketch comparison settling [C](../../../../investigation/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md).

## Replay from the project root

```sh
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=artifacts/tc-overnight/reviews/stack-point
(cd "$d" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$d/inputs.sha256"
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
```

The study's own small-instance tests also passed for 1,500 targets and rejected an incomplete partition. Both saved-answer replays returned 168 actions each.

```sh
python3.11 -B artifacts/tc-overnight/shared/test_stack_point.py
python3.11 -B artifacts/tc-overnight/shared/stack_point.py --policy separate
python3.11 -B artifacts/tc-overnight/shared/stack_point.py --policy fused
```
