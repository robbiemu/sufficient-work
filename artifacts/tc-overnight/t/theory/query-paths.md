# One ranking pilot for a family of future requests

Here the **validation query** varies, not the candidate loss. Consider selecting from the same pool while a practitioner explores how much weight to give one validation prompt. A pilot can certify a whole family of requests with the same per-bad-family bound as for one preselected request. The pilot's task is harder, and it may abstain more often.

## Information and guarantee

Fix all model and candidate data before drawing the pilot. For any validation weight in a specified nonempty family, two numerical rules give total orders, one from the output layer and one from the full gradient. Break score ties by original candidate ID. A partial evaluation must reproduce those rules on the sampled IDs. The family need not be finite. It and its scored orders cannot depend on the pilot. Call a family **bad** if any member has Kendall $\tau<1/2$ on the full 64 candidates.

Probe a uniform 32-subset without replacement and get both features' keys there only. A single draw is used across the family. Approve iff every member has at most 48 inversions on those 32 IDs. Otherwise complete the full scores, retaining the probe results. A sound upper bound on the maximum may replace exact maximization. Missing data, invalid orders or failed preconditions are refusals. The chance of approving any fixed bad family is at most
$$
 \frac{1185067062696872321}{13\binom{64}{32}}<0.05.
$$

**Proof.** On a fixed bad family choose one fixed violating member. The acceptance event for the family is a subset of the acceptance event for that member. The inversion graph of this one pair of orders has at least 505 edges. The [hinge recurrence](pilot_kendall.md#an-upper-bound-on-subgraphs-with-few-inversions) bounds the sum over 32-subsets of $(61-e)_+$ by 1185067062696872321, where $e$ is the induced edge count. Each passing pilot contributes at least 13. See [the executable constants](../night_extra.py), [the transcript](uniform32.txt) and [the proof review](../../reviews/rank/review.md) for the recurrence and its assumptions. This argument also works with the same or different family of requests chosen **after** approval provided every request was included in the certified family. It gives no guarantee on requests outside the family. Trying several separate pilots or families until a pass changes the error analysis.

The implication is one-sided. Even if all the 64-candidate orders are good, a restricted order can fail the pilot criterion. The probability guarantee is over the pilot, on each fixed bad family. An observed fraction of false approvals among approvals is a separate empirical quantity.

## Exact test for held-out query paths

Four fixed validation examples give four columns of candidate dots in each mode. For request weights $w$ define
$$
 V_{mi}(w)=\sum_{j=1}^4 w_j p_{mij},\qquad
 p_{mij}=\operatorname{fl}_{64}\left(d_{mij}/\operatorname{sqrt}_{64}(n_{mi})\right).
$$
Here $d$ is the saved dot, $n$ is the positive candidate squared norm, and the finite binary64 coefficients are then held exactly. A positive common query normalization leaves each order unchanged. For $w=(1-t)u+t e_j$, $u=\mathbf1/4$, each key is affine in $t$. Check the positivity of $w^\top G_mw$ for the query Gram on the segment by endpoint and interior-vertex tests on a quadratic. A Gram is symmetrized in that calculation. This is a stored-score definition. It is separate from averaging the raw dots, computing a cosine with one final rounding and then sorting. The [validation plan](../../plans/query-paths.md) compares both at the center.

**Sweep.** For two IDs $i<k$ the sign test is $V_{mi}-V_{mk}\ge0$ in each mode. Their contribution to the inversion count is the XOR of these two bits. Each difference is affine, so only its root matters unless it is constant. At an interior root the bit is true exactly at equality, with adjacent signs determined by the slope. Process the roots for both modes together. Record the changes in the pair contribution from the left limit to the root and from the root to the right limit. Sum those changes across **all** pairs sharing the same root before inspecting either value. Count at the left endpoint and use just the right change there. At the right endpoint use just the change onto the point. Between distinct events every bit is constant. A scan in event order therefore gives the exact maximum, including isolated exceptions, and a witness. A maximum across finitely many paths gives the union result.

For example let the lower ID's two score differences be $t-1/3$ and $t-2/3$. The endpoint rankings agree. Between the roots they disagree. With $t-1/2$ versus a constant negative difference and a second pair using $1/2-t$ versus a constant negative difference, the two contributions sum to one on both sides and **two** at the common root. Separate large group offsets can keep those pairs in disjoint score bands. Sampling the endpoints or skipping exact ties would miss the worst case.

With $r$ probes and $P$ segments this uses $O(P r^2\log(r+1))$ arithmetic and $O(r^2)$ working storage by processing paths separately. Convert the dyadic keys per mode to common-scale integers. Fractions for event times come from integer differences. Charge the bit lengths, sorting, positivity check, full query features, pilot, head completion on acceptance and full completion on refusal. Four fixed gradients serve all $t$. No multiplication of full-scoring cost by the number of points on a path is justified. If the full coefficient table is already stored, a direct scorer also has that advantage. This proof imposes no favorable runtime or pass-frequency assumption.

The [single-query](../../plans/training.md) and [direction](../../plans/diagnostics.md) questions retain their own targets and uncertainty. The [strict-cutoff index](cut-order.md) instead uses a previously computed ordering of thresholds. It can certify individual decisions exactly with a different preprocessing charge.
