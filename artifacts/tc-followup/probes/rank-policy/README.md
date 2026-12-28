# Use the fourteen-row order test

[Proof](../known-order/README.md) · [Lower bound](../known-lower/README.md) · [Coverage on saved orders](../known-coverage/README.md) · [Implementation](policy.py) · [Controls](check.py)

Give `decide` a permutation of the integers 0 through 63 in the proposed order and a function `score(i)` that buys one full candidate score against the fixed query. Larger scores rank first. Break ties by smaller ID. Return Python integers, fractions or finite floats. The test compares exactly the supplied keys, including binary rounding in a returned float. For example, in this directory

~~~python
from policy import decide

proxy = tuple(range(64))
result = decide(proxy, lambda i: -i)
assert result.approved and result.order == proxy and result.full_rows == 14

reverse = decide(proxy, lambda i: i)
assert not reverse.approved and reverse.full_rows == 64
assert reverse.order == tuple(reversed(proxy))
~~~

Before using it, ensure both orders are fixed before the fresh draws. The proxy and full scorer must preserve the same priorities and semantics throughout this request. Dropout, reordering-dependent scores or picking the proxy after seeing a probe can invalidate the bound. Choose the proxy using the validation query alone or other information independent of the draws. The caller must guarantee one valid key for **every** ID, including all required nonzero denominators. The code checks the permutation, the ticket range and the keys it purchases. With two zero replay tickets it skips ID 7, so an oracle returning NaN only there can go undetected. Invalid or adaptive oracles are outside the guarantee, even if the code returns approval. An exception supplies no assurance.

If the two orders are identical the test approves surely. If the proxy has more than 504 inversions against the full order, it approves with probability at most 5% on that fixed panel. There is no guarantee for direction, membership or accuracy conditional on approval. The sampling draws exactly seven positions per half. The orientation of the second half is reversed when mapping the symmetric weight table to ranks. Each selected set of seven owns the product of its integer row weights in a table of 1,972-bit total mass. The first block of tickets includes the current row, with exactly its weight times the suffix mass. Integer division by that weight gives the next ticket. Subtracting the whole block gives the exclusion branch. Induction therefore gives the intended law. The two default draws use fresh system randomness. The optional draw function exists for replay. Fixed tickets, repeated tries or a biased generator need separate analysis.

Pay for the query, all proxy scores, one precomputed table, randomness, 14 full keys and 91 comparisons. A refusal purchases the other 50 keys and sorts all 64, keeping each earlier reply. The output contains the order and the authorization flag. Any additional cost to produce an update is separate. There is no timing claim for this code.

**Boundary.** Move the first nine IDs to the end in reverse order. This has 531 inversions. The test approves exactly when its first-half sample misses those nine, with probability .029830234684 rounded. The controls make that same bad order both pass and fail using different replay tickets. On the 104 saved readout rankings the rule almost always falls back. Where the [measured pilot](../../reports/measurements.md) tolerates modest disagreement, it may be the more useful screen.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/probes/rank-policy
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
