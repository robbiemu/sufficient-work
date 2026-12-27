# What the squared switch norm settles

**Supported for the supplied masks and recorded measurements.** This internal Codex review checked the [claim](../../information/switch.md) at the [pinned revisions](inputs.sha256). The [prior screen](../rank-menu/review.md) settles 793 positives and five negatives among 2,040 requests. For each remaining request the extra information is one squared difference norm. The original 330 entries retain their $1/1024$ boxes in both rows. The model allows every compatible positive semidefinite completion, without score or input identity constraints.

| Extra radius | Further forced positives | Either answer | Measured passes among refusals | Additional fallback rows | Total rows |
| --- | ---: | ---: | ---: | ---: | ---: |
| Exact | 594 | 648 | 343 | 34,426 | 45,542 |
| $1/1024$ | 593 | 649 | 344 | 34,476 | 45,592 |

## Approvals

The [independent check](check.py) recovers the distinct ordered masks, sums each numerical Gram in the specified order and verifies positive leading minors on distinct rows by fraction-free elimination. It checks all paid intervals and recomputes the switch norm directly on the changed rows. All approved numerical angles pass strictly.

For $\rho=4/5$ and $1/2<t<2$, the factor $2-\rho(t+1/t)$ is positive. A strict margin in the squared-norm identity therefore gives $2Z>\rho(tX+Y/t)\ge2\rho\sqrt{XY}$, excluding zero updates. The projection numerator needs a positive part **before** squaring. A zero true query combination forces that lower numerator to vanish. Separate tests of the submitted code cover zero denominators, a dot smaller than its uncertainty, equality at the cutoff and a strict improvement of $2^{-100}$ in the reading.

Using the rounded fits, the derivative has the sign of $\langle ap+bq,q/t^2-p\rangle$. Rebuilding the brackets and bounds gives all 2,278 cutoffs exactly. Each allowance inspects 1,701 trials. Using only $t=1$ approves 577 more pairs at either radius.

## Why the count is optimal

The [witness replay](../../information/switch_witness.py) matched. I independently checked every entry in the four perturbed panels, the query solves, residual squares and polygon closures with 96-bit root intervals. In 631 cases the common lengths can supply either midpoint correction for any switched realization of the hidden difference. In 18 cases the two switched groups separately close polygons against the prescribed collinear sums. Fix their summands once. Changing only the common residuals then moves the hidden midpoint to either target. Two hidden dimensions suffice.

Each pair shares the same true paid entries, switched vectors and true squared difference $V$. Recovering $Z=(X+Y-V)/2$ gives adverse cosine below 0.799922 and passing cosine at least 0.805196 throughout. Eighty adverse numerators are negative. The 648 exact examples work at both allowances.

On panel 8, masks 626080217819022417 and 590394502653686880 have cutoff ratios 0.9990371601 and 1.0005327987 relative to the reading. The second clears 1. The upper endpoint $1025/1024$ admits both answers, costing 50 extra returns after reusing 14 switched rows.

## Accounting and scope

The [comparison](../../plans/direction-information.md) charges 11,116 switched rows, then enough to reach 64 on each refusal. Direct comparison costs 130,560 rows, or 79,488 after the same prior tests. Each request is charged separately. The counts exclude common acquisition costs and executing a full update after a known failure. The [retrospective witnesses](../../plans/difference-price.md) establish optimality for the scalar observations. They need not match the reference's actual switched vectors or coexist across requests. Score discovery, runtime savings and the [T cutoff criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) remain open.

## Replay

Run from the repository root with Python 3.11.15 and the standard library. All transcripts matched, including the [independent output](check.txt).

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
r="$x/reviews/single-switch"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/reviews/robust-all/check.py" | cmp - "$x/reviews/robust-all/check.txt"
python3.11 -B "$x/information/linear.py" | cmp - "$x/information/linear.txt"
python3.11 -B "$x/information/switch.py" | cmp - "$x/information/switch.txt"
python3.11 -B "$x/information/switch_witness.py" | cmp - "$x/information/switch-witness.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
