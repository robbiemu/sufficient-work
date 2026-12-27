# Scope of the PR 22 assessment and response

**Supported after revision.** T meets its written criterion on a prepared affine bank, C for fixed additive losses and C4 for one contraction with fixed nearest maps. GaugeFloors remains partial. This internal Codex check compares the [assessment](../../reports/closure.md) and [response](../../reports/review-response.md) to the criteria, results and evidence at `8e0069e1566e73d77940a5c363b619a09b0ceaa7` plus the [pinned follow-up](inputs.sha256). All 19 artifact hashes in the four result records matched. The [editorial steps](../../../../CONTRIBUTING.md#map-and-editorial-review) remain pending.

| Report | SHA-256 |
|---|---|
| [Initial assessment](../../reports/closure-first.md) | `e03570c48b82f552bf7df973244f3e8ab90e8836ecadead4bc31c28c9b4d9880` |
| Revised assessment | `59c01d279c8bce0df20047661313c9dc364a651a51b639503e1e4cb25a8abe28` |
| [Initial response](../../reports/review-response-first.md) | `aa4d7570feb696d0de3c7d5eece786d0fe140128cb0ea4d415db6002891d3a43` |
| Revised response | `981682ecceee2c9846df7bbf7aee0232c4592254704709959b61f43ac13874d7` |

## Challenges and recheck

* **T.** Both versions of the [affine score](../../affine/README.md) admit the strict tie rule. Only the separately rounded keys describe the original test. The 1,165 differing requests all occur at normalized roots. I recounted 184, 208 and 223 discordances on the supplied prefixes. The initial timing language overstated the cache result. Under pooled grid costs, direct leads through eight requests and endpoint trits through 42 normalized or 41 raw. Both revised reports specify the measured 257-request comparison.
* **First queries.** The revised stopping claim assumes positive lengths and space for independent hidden completions. Counting [surviving masks](../../progressive/README.md) gives 5,576 early negatives, 1,080 full evaluations and 28,196 resumed visits. Repeated restarts lose to direct by 2,848 blocks. A single restart loses 82 blocks on the extra cohort.
* **Selection.** The 31 and 62 probe caps require perfect-set coverage and separate targets. Among 2,040 fixed pairs all 789 span approvals occur inside the 793 robust passes. Adding anchor information raises the combined count to 815. I checked the [pilot](../../reports/measurements.md) totals and paired clock decisions. The scale sweep uses recorded Grams and the same panels as the augmented proxy.
* **C and C4.** Disjoint outputs make the two signed loss tables exact. The revision distinguishes the public fields and hidden inputs in the constructed 4,864 by 896 case. Recounting the repair comparison gives 8.2545% resident savings with common search charged on both paths. Lower total calibration cost remains open. For scalar books the orbit preserves the pairing and both zero flags. A positive diagonal can give two rounded ones at product $1/4$ only at the simultaneous midpoint for the positive ternary example, and ties toward zero exclude it. The [matrix corollary](../vector/review.md) now states the ranks, common scale and total-loss restriction.
* **GaugeFloors.** The [revised criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remains open. In-range entries alone were insufficient in the initial assessment. Take $A=(1,1)$ and both inputs $(1,1)^\top$. The Grams commute. Each product is 2, so the nuclear expression $2-4=-2$ cannot equal a squared loss. The revision requires product operator norms at most one and correct means in each mode. It also separates the identity-transform row runs from the [global menus](../../../tc-overnight/reports/fusion.md) with inner changes of basis. The seven new point counts sum to 784,791. The rounded budgets at 158 and 165 lie beyond the old proofs and inside the new plateaus.

## Evidence and replay

The attribution agrees with the [scope note](../../plans/scope.md) and supplied sanitized transcription, SHA-256 `085b59798282cdc26234a325443cc416dc94add54c77b68d4a5c0eb4fb187a76`. The block quote proposes successor wording. I checked the local claims and 53 link occurrences including seven heading fragments, excluding the planned follow-up index. The [recount](check.py) uses saved labels, masks and receipts. It relies on the linked proofs and numerical audits for their validity. I did not check live links, run Lean, reacquire model outputs, time new runs or regenerate full frontiers.

Run from the repository root with Python 3.11.15.

~~~sh
set -eo pipefail
x=artifacts/tc-followup
r="$x/reviews/closure-scope"
shasum -a 256 -c --status "$r/inputs.sha256"
for manifest in $(awk '$2 ~ /\.sha256$/ {print $2}' "$r/inputs.sha256")
do
  shasum -a 256 -c --status "$manifest"
done
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
python3.11 -B "$x/reports/measurements.py" | cmp - "$x/reports/measurements.txt"
python3.11 -B "$x/reviews/measurements/costs.py" | cmp - "$x/reviews/measurements/costs.txt"
~~~
