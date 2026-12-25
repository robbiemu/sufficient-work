# Review of fixed probes and additional head products

A separate Codex context in the same author group checked the [sign audit](../../scripts/audit_tc_t2_pooled.py), [extrema](../../scripts/audit_tc_t2_extrema.py) and [span](../../scripts/audit_tc_t2_span.py) at SHA-256 prefixes `99b7aeef85f2`, `fa1933db9174` and `24277d34e314`. These results address the information needed for [T2](../../investigation/3c4605f7-1785-4f1b-a895-3c2d9100d227.md). They give no new timings, independent holdout, or result for a head restricted to BF16.

## Three checks

1. The reader must answer correctly on every completion. The observed decisions are available only to the offline counter. In the independent-logit model, increasing one unread candidate logit enough reverses the decision if its coefficient has strictly adverse sign. A single reversal changes the requested vector, so union the adverse classes over queries for each candidate, separately by cutoff. Exceeding the cap forces a complete scan only under a cap-or-scan policy. The fixed-bank totals require every candidate to pay for the whole bank. The [receipt check](t-floor-receipts.txt) matches the earlier screen hashes, positive-cut fallback and product ledgers, both final decision hashes and historical cutoffs. It reconstructs totals from per-candidate counts. Those counts do not recover every class sign or pair mask.
2. Given a nonempty bank and a nonempty complement, the exact score is a positive weighted average of the conditional score and all hidden class scores. Any strictly positive weight vector summing to one is feasible by scaling hidden masses relative to the fixed inspected mass. Thus the range is an open interval unless all values agree, when it is a singleton. A nonconstant minimum equal to the cutoff forces acceptance. A maximum equal to the cutoff forces rejection. The reduced candidate softmax must keep the full validation residual, including its off-label sum. The code does so. Both signs of the feature dot are covered. The [receipts](t-extrema-receipts.txt) have no unclassified pairs and preserve the pooled masks. Every enlarged forced set lies inside its pooled predecessor.
3. For independently unrestricted real weight rows, grant all validation logits and common pooled rows. The only further access is by exact complete products with chosen directions. If a feature with an ambiguous flag lies outside the span of validation and observed directions, choose a vector orthogonal to that span with inner product one against the feature. Shift each hidden row independently along this vector to realize either completion. All earlier products and hence all adaptive choices agree. Conversely a basis modulo validation reconstructs all ambiguous logits. This counts information with free exact side computations. A finite known head family need not obey the lower bound. In the [tiny replay](t-fixed-checks.txt), one probe separates four possibilities where two directions are required over the reals.

## Boundary and replay

Take three classes, uniform logits on both sides, equal labels, feature dot one and cutoff 5/8. The score is 2/3. The label alone has negative coefficient. Observing it and one more class still leaves the result ambiguous. Lowering the hidden logit to −2 gives a score below 5/8. The original test changed a hardcoded class that could be visible under top-probe ties. The corrected test changes the actual hidden class. The independent replay preserves validation logits, visible rows and maximum norm.

| Panel and cutoff | Adverse outside pool | Forced by pool | Pooled deferrals | Forced at enlarged bank | Additional products, pooled / enlarged |
| --- | ---: | ---: | ---: | ---: | ---: |
| Code, zero | 1,110 | 1,117 | 1,127 | 1,115 | 892 / 892 |
| Code, .90 | 75 | 96 | 100 | 92 | 96 / 92 |
| Prose, zero | 1,113 | 1,114 | 1,116 | 1,114 | 892 / 892 |
| Prose, .90 | 282 | 379 | 385 | 350 | 379 / 350 |

The [small modular checks](t-span-small.txt) cover every finite binary32 exponent, dependent prefixes and a nonzero determinant that vanishes modulo one prime. The independent [code](t-span-independent-code.txt) and [prose](t-span-independent-prose.txt) feature replays report nonzero determinants at both primes for every cited minor. Each contains the four validation rows and matches the dimension upper bound. The verifier uses exact dyadic decomposition by `frexp` and eliminates the named original minor in its original orientation. Small exact and decimal checks ran locally. The full feature replays were run separately and their outputs reviewed here.

From the repository root, with a locally built strict kernel in `LIB` and the pinned trace directory in `TRACES`, run

```sh
D=artifacts/tc-decision-sprint
export PYTHONPATH=scripts OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B "$D/t-floor-receipts.py"
python3 -B "$D/t-extrema-receipts.py"
python3 -B "$D/t-fixed-checks.py" "$LIB"
python3 -B "$D/t-span-small.py"
for side in code prose; do
  python3 -B "$D/t-span-receipts.py" "$D/t-span-$side.json" "$D/t-extrema-$side.json" --trace "$TRACES/head_public_$side.npz"
done
```

Omit `--trace` and its argument to check the witness structure without evaluating determinants.
