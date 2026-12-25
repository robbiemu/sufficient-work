# Independent replay of centered direction transfer

**Reproduced under the stated assumptions.** The [initial screen](../../reports/direction-transfer.json) certifies 161 of 2,014 distinct changed pairs of selections. The [angle screen](../../reports/edit-angles.json) adds 14. It extends two continuous ranges while leaving all eight planned radius counts unchanged. Of the 175 certified changed pairs, five have a measured first-endpoint comparison and all five agree. The other **170 have no measured verification** here.

This Codex review covers implementation and stored evidence on checkout base `40977a9`. The [81 input hashes](inputs.sha256) identify the exact revisions. Both [initial](../../plans/direction-transfer.md) and [subsequent](../../plans/edit-angles.md) plans disclose earlier results. The screens concern a direction check after acquisition. [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) still requires cheap per-candidate cutoff certificates with exact fallback and counted savings.

## Independent decisions

The [checker](check.py) joins 26 [canonical panels](../../t/panels/) to the [four-query receipts](../../t/four/) by digest, index and subject. It checks positivity of the quadratic query norm by its two endpoint coefficients and mixed coefficient. In both modes it divides the four batch dots by the binary64 candidate length and interpolates the resulting dyadics exactly. The singleton control is excluded. All center orders match.

For each [ray](../../plans/query-paths.md), the checker updates ranks by simultaneous pair reversals. A smaller ID wins at equality, with a separate update immediately to the right. For example, at a single available place the affine scores $0,1-2t,2t-1$ for IDs 0, 1, 2 choose 1 before $1/2$, 0 at equality and 2 afterwards. There are four real isolated interior membership states, all on [subject 14](../../t/four/four-14.json). Direct rational sorting confirms two ties of 35 candidates on ray 2 and two of 31 on ray 3, using zero-based indices.

The checker reconstructs centered moments, tests feasibility of the two-vector Gram intervals and rounds square roots outward with 40 fractional bits. All centers are defined and all 26 interval classes are nonempty. It charges each signed edit directly against the shared sum and difference tests and recursively tests price intervals for the remaining pairs. A separate comparison with the [initial implementation](../../t/direction_transfer.py) and [extension](../../t/edit_angles.py) matched all 104 paths, all 2,040 distinct subject and selection pairs, every decision and each price count. All subject rows and aggregates reproduced.

| Closed radius | Unchanged | Separate | Shared | Either | With angle test |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 25 | 25 | 25 | 25 | 25 |
| 1/4096 | 25 | 25 | 25 | 25 | 25 |
| 1/1024 | 21 | 25 | 23 | 25 | 25 |
| 1/256 | 19 | 24 | 22 | 24 | 24 |
| 1/64 | 12 | 21 | 19 | 21 | 21 |
| 1/16 | 4 | 12 | 9 | 12 | 12 |
| 1/4 | 0 | 2 | 1 | 2 | 2 |
| 1 | 0 | 0 | 0 | 0 | 0 |

Each entry counts subjects passing every point on all four rays up to that radius. Separate alone and the union agree on this grid, yet 20 distinct pairs passed only shared and 30 only separate. All 14 additional passes changed both selections, with common edits and no opposite edits. For subject 10 the admissible prefix grew from about 0.028081 inclusive to 0.036659 exclusive. For subject 13 it grew from 0.177435 exclusive to 0.184980 inclusive. The [exact first failures](check.txt) use `true` for failure immediately after a passing point.

## What was measured

All 26 first endpoints match both independently scored singleton memberships. I recomputed the threshold decisions from both stored Gram matrices. All 26 measured cosines exceed 0.80, with minimum 0.8546476. Both reports approve six, with zero wrong and zero missing among those six. All 20 abstentions also exceed the threshold. The initial `changed` counts 25 of 26 endpoints. The extension's `changed` counts five of six verified approvals. Subject 14 repeats the center. Other rays also repeat the first endpoint at subject and ray indices (9, 1), (14, 1), (19, 3). Repeated memberships add no independent measurements.

The [model](../../t/theory/edit-angles.md) assumes the declared 1/1024 tolerances and shared edit vectors. These checks establish no error envelope for the gradient kernel and no population risk bound. Failure to certify may reflect interval width. With equal unit centers and one opposite edit of radius $r$, the worst cosine is $(1-r^2)/(1+r^2)$. At $r=1/3$ the shared screen accepts exact equality and the rounded angle routine alone abstains after 34 interval checks. At $17/50$ the cosine can fall below the target. The review checks implementation of the formulas. The general geometric proof is outside this replay.

## Accounting

Both methods require the full and head coefficient banks, candidate lengths and a paid center update comparison. The [reuse receipts](../../reports/four.json) record 4,942.692 seconds of primary dependency and 4,919.435 seconds of supplementary work including carried pieces, with 75.299 seconds of supplementary setup separately. They include the singleton and batch of four, both passes over retained factors totaling 115,158,810,624 bytes, and other controls. These are historical component sums. This review did not remeasure them.

Per script, the sweep performs 280,134 probes with two sorts per probe, yielding 2,183 runs of constant memberships including isolated points. The extension recomputes that sweep and the simple decisions. It considers 1,854 unresolved pairs including one center. Of these, 1,434 fail preliminary guards and 420 reach 3,683 price interval checks in total. The direct ranker can also reuse the same scores. An abstention requires full ranking and any requested new exact update comparison. A certificate can avoid the latter comparison. Training still needs its gradients. These reports establish no elapsed speedup.

## Reproduction

From the project root, use Python 3.11 with assertions enabled. The independent run imports only the standard library. The final command separately compares both implementations and exercises synthetic boundaries. The two JSON scripts and [fixture output](../../t/theory/check_edit_angles.txt) matched byte for byte with Python 3.11.15.

```sh
set -e -o pipefail
review=artifacts/tc-overnight/reviews/edit-data
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
cd artifacts/tc-overnight
export PYTHONPATH="$PWD/t:$PWD/shared:$PWD/checks:$PWD/reviews/edit-data"
python3.11 -B t/direction_transfer.py | cmp - reports/direction-transfer.json
python3.11 -B t/edit_angles.py | cmp - reports/edit-angles.json
python3.11 -B t/theory/check_edit_angles.py | cmp - t/theory/check_edit_angles.txt
python3.11 -B - <<'PY'
import check, direction_transfer, edit_angles
check.compare_sources(direction_transfer, edit_angles)
PY
```
