# Adaptive appends and queries in the shallow index

**The expected writer bound survives feedback from earlier queries and builds.** Suppose the controller commits each new row before its rebuild draws fresh coins, and the index keeps the original binary-carry publication schedule. Through at most \(N\) appends with deterministic input width cap \(B_*\), expected writer work is at most a fixed compiler initialization plus \(\mathbb E[T]\operatorname{poly}(B_*+\log(N+1))\), where \(T\) is the actual number of appends. The proof also prices an unbounded stopping horizon and random widths through their joint moment. It uses the existing builder's uniform per-population success bound, deterministic quota construction and all-query validity. [Proposition and proof](proof.md#expected-construction-work)

| Operation | Guarantee under feedback |
| --- | --- |
| Publish a block | Every tape terminates and the published geometric guarantees hold for every subsequent rational query. Build work is bounded in expectation over the interaction. |
| Retrieve candidates | Conditional on the current snapshot, queries, window, preassigned grid and past, fresh marks give the exact joint law of the reached original IDs and dots. Expected costs add over started calls. |
| Issue a deterministic answer | The native FP32 and specified rational-value outputs keep their \(0.019\)-RMS bound on each realized prefix, simultaneously over queries. |
| Issue a sampled native answer | The paid one-level issuer retains its per-call group guarantee. The probability of a failure anywhere in a run depends on how many calls execute and their confidence budgets. |

One native example has only two initial rows. Equal first-bin coefficients make the deterministic issuer return zero, with error at most 691 parts per million of the original weighted RMS. Dense FP32 attention lies above the feedback threshold. The next append consequently has opposite signs in the two runs, whose next exact dense means are \(+1/3\) and \(-1/3\). The other examples isolate conditioning on a realized stop, advance knowledge of the current coin, reuse of a previous call's mark and selection of a stochastic answer. [Examples and derivations](witnesses.md) · [Exact receipt](receipt.json)

Li already states fresh perturbations for adaptive decoding and the \(Hj\delta\) union bound for certificates across \(H\) heads and \(j\) steps. The writer statement here is a conditional-expectation corollary of the existing checked shallow geometry. Its extra premise is uniform cost for each committed build population. [Li, Section 3](https://arxiv.org/html/2610.24991v1#S3)

The full 129-dimensional compiler, decoder quality, deployed construction and hardware traffic are outside the finite replay. The feedback example uses a specified threshold controller and the published native issuer on raw leaves. [Geometric premise](../shallow-sampling/geometry.md) · [Native issuer](../shallow-sampling/relative-issuer.md)

## Reproduction

Run from the checkout root with Python 3 and its standard library. The checker enumerates the small probability spaces and calls the pinned native arithmetic fixture for physical weight enclosures, coefficient bins and FP32 rounding. The hand proof of threshold separation uses rational inequalities. The input manifest pins the upstream statements and native fixture used here. Both manifests contain checkout-root-relative paths.

~~~sh
D=artifacts/kv-cache-reuse/li-k-search/adaptive-history
sha256sum -c "$D/inputs.sha256"
python3 -B "$D/check.py" | diff -u "$D/receipt.json" -
sha256sum -c "$D/SHA256SUMS"
~~~
