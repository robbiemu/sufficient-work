# Direction and winner sets on the retained panels

**Reproduced.** This internal Codex audit covers the [direction measurements](../../gate/README.md)
and [set prices](../../set-price/README.md) at [gate manifest](../../gate/SHA256SUMS)
SHA-256 `319d28a2afa2a56ffcd0dfbb841a4dd528f77ddadeb18373e1e314dd18d23532`
and [set-price manifest](../../set-price/SHA256SUMS)
`6db52a62c5250b31d588e83729632eccf21101953de8084b9a80fb35a7c9df55`.
Both JSON files and both count summaries reproduced byte for byte.

## What the comparisons establish

The first-query key lines with supplied exact lengths certified all 29 good
directions early and completed all 64 rows on the three failures. The
policies start with the same public information on 32 requests. The last
row uses the reference answers to price the best certificate on each
panel. Savings use 2,048 full candidate rows as the denominator.

| Route | Rows paid | Saved |
|---|---:|---:|
| Direction at zero and every prefix from 16 | 1,186 | 862 |
| Direction at the ten checkpoints | 1,243 | 805 |
| Direction after identifying the set on the gate path | 1,317 | 731 |
| Exact set by global upper order | 1,290 | 758 |
| Exact set by adaptive pairs | 1,178 | 870 |
| Minimum set certificate chosen separately in hindsight | 1,165 | 883 |

Direction beat global upper order 27 times. Against the hindsight price it
finished earlier 15 times, tied four and paid more 13 times. The pair
decoder spent eight fewer rows in total than direction. The two decisions
serve different purposes. Direction authorizes the proxy, while set
decoding identifies the true winners even if they disagree with the proxy.

* At `70-wiki1`, the full selection replaced ID 26 by 17. Direction passed
  on all 210 surviving sets at 27 purchases. All 41 mandatory rows were
  necessary and sufficient for the set. The pair decoder bought 41.
  The gate path identified the set at 44 and certified joint rank and
  direction at 45.
* At `70-bool`, IDs 55, 31, 49 and 11 are mandatory. The disjoint adverse
  pairs (29, 18) and (46, 22) force two more purchases. Adding 29 and 22
  suffices. The pair policy bought 55, 22, 49, 31, 11, 29 and 18. It
  committed to both members of the last pair, so it paid seven even though
  the first six suffice. Direction paid 16. The separate three-block suffix
  could certify joint rank and direction at zero on seven sets. Switching
  projections after seeing the answers would change the policy.

## Information and stopping

The [check](check.py) reads the 32 paired panels directly, builds the
integer Grams, chooses the shortest proper suffix reaching 90% query
energy and recomputes all 192 order and centered-angle comparisons. The
first query and four-query mean share candidates. Each projection and
query is scored separately. I relied on the earlier [Gram realization
check](../panel-measurements/review.md) and the [angle audit](../gate-proof/review.md).

I found no reference leakage into the pilot. The simulator can see the full
Gram. Its pilot receives the projection, hidden query energy and the
contracted length information. Each reply reveals one full numerator,
one residual squared length and residual dots against earlier purchases.
The audit reuses `Pilot` initialization, purchase and angle tests. Separate
purchase histories enforce distinct IDs and the exact prior list for
each route. The independent stopping code enumerates sets by the
strongest excluded lower key. Every row above that key in lower order is
required, and the remaining selected rows need upper keys above it.
This gave the same early decisions, witness sizes, oversized lists and
listed-set totals. The number of angle evaluations depends on enumeration
order and comes from the original replay.

I reran the gate from empty histories checking only at 0, 16, 24, 32, 40,
48, 56, 60, 62 and 63. For direction and joint assurance on each of the
504 eligible trials this agreed with rounding up the first success as in
[summary.py](../../gate/summary.py). That equality is empirical. A later
search could miss a valid witness. Testing at zero and every prefix from
16 through 32, then completing on a miss, saved 670 rows on 16 early
first-query key-line releases with lengths. A shared simulation can continue past release to
measure other decisions. Each cost uses its own first success or 64.

The cap is validated before probing. Of the 576 trials, 64 readout and
eight other cap trials failed validation. They pay 64 in every total,
and only eligible panels enter the earlier, equal and later comparisons.
Without lengths all 85 first-query key-line savings came from `70-bool`
and `70-same`. The 27 other good panels meet the [strict obstruction](../../omission/theorem.md).
With either a cap or exact lengths, buying all gradients to obtain the
metadata consumes every first-pass saving.

## Numerical controls and limits

Signed integer comparisons bounded each extremal score within two ticks
of its outward endpoint. Moving both endpoints inward by two ticks
and using strict comparisons gave the same mandatory IDs and residual
edges as expanding them by one tick and taking the unfavorable paid
endpoints. I checked disjoint adverse supports and sufficient purchased
sets at every unit price. For weights $1+(i\bmod 7)$ I branched on
paying for a winner or all its remaining neighbors. Both prices agreed
throughout. A separate search over outsider thresholds matched the three
hindsight box costs. None of those searches chooses an online purchase.
The [output](check.txt) includes both query views, invalid caps and
checkpoint counts.

These are retrospective decisions on dyadic summaries under independent
row completions. I tested no realization by a checkpoint, training outcome
or timing gain. Query, projection, norm acquisition, decision, storage and
update costs remain separate. [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
asks for individual fixed-cutoff decisions. Here the sixteenth position
depends on the panel. A useful follow-up is to price an independently
available length bound for the direction gate and the adaptive pair decoder.

## Replay

From the repository root use Python 3.11 with assertions. I used 3.11.15.

~~~sh
set -eo pipefail
x=artifacts/tc-followup
r="$x/reviews/gate-census"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
shasum -a 256 -c "$r/inputs.sha256"
for d in "$x/gate" "$x/set-price" "$r"
do
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
done
(cd "$x/gate" && python3.11 -B replay.py | cmp - attempts.json && python3.11 -B summary.py | cmp - counts.txt)
(cd "$x/set-price" && python3.11 -B check.py | cmp - witnesses.json && python3.11 -B check.py counts | cmp - counts.txt)
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
