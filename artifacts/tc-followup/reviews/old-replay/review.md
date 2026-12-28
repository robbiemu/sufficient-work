# Review of the affine cutoff and nine frontier replays

OpenAI Codex checked the follow-up against the archived inputs at base revision
`8e0069e1566e73d77940a5c363b619a09b0ceaa7`. The affine README starts with
digest `30507e41`, its evidence manifest with `9885c75f`, the frontier README
with `e6b12032`, and its driver with `4a1f8f88`. The input manifest gives the
full digests. [Affine report](../../affine/README.md) ·
[Frontier report](../../frontier/README.md) · [Pinned inputs](inputs.sha256)

## Strict cutoff and simplex

Rebuilding the exact endpoint signs reproduces all 31,440 original requests
and the expanded 39,539-request replay. The original study used the rounded
normalized anchors. Its 1,560 timed grid digests still agree with direct
interpolation under that definition. The exact raw convention differs on
1,165 original requests across 99 paths, all at normalized roots. The
professional_psychology witness has normalized score zero and a strictly
positive exact raw score. On the union of both root sets and their open
cells, all 2,402 switching path and ID pairs move their crossing. The original
257-point grid agrees everywhere it was tested. [Earlier cutoff report](../../../tc-overnight/reports/cutoff.md)

Counting dyadic points by binary exponent gives 3,079 binary64 disagreements
over 968 open cells across 101 paths. Binary64 disagreements fall entirely
in open cells. The first disagreement on a dyadic grid occurs
at denominator $2^{45}$. All switches occur above $2^{-13}$, so binary32 there
lies on the already agreeing $2^{-36}$ lattice. Independently approximating
each differing cell midpoint by its best fraction with denominator at most
6,791,737 rules out every lower-denominator disagreement. The reported
clinical_knowledge fraction attains the threshold. These guarantees use exact
interpolation of fixed stored anchors. [Compact affine check](check_affine.py)

The sparse index uses the strict-side tie rule. For $1-2t,2t-1$ the falling
bit has changed at $1/2$ and the rising bit has yet to change, so falling
first preserves the prefix. Each decision needs at most six source probes
on these banks and at most seven with 64 switches. Packet identity across
the two conventions here is incidental. Rounded endpoints can collapse
distinct roots and reverse the certified ID order. The guard works with the
raw order and both paid banks. The replay finds zero raw fallbacks on the
original grid and 6,966 on the common refinement. This supports the T
criterion for repeated strict affine signs on a checked bank. [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)

On international_law, weights $(142,170,291,153)/756$ are strictly inside
the quarter simplex. Exact pair counts give 184 against 183 at 56 IDs, 208
against 258 at 60, and 223 against 504 at 64. All pair comparisons remain
strict in the open total variation ball of radius
$791147614067/148770001546777296$. The original depth-44 run retains its
unknown status. The witness settles the 56-ID failure, while the 545- and
34-leaf replays support the uniform 60- and 64-ID passes. [Earlier simplex report](../../../tc-overnight/reports/simplex.md)

The 3,744 new timed masks match the direct interpolation oracle. Direct is
strictly cheapest in all setup-plus-one comparisons. The numerical cache is
cheapest in both 257-request totals. The pooled setup and future request
model gives direct through eight requests, endpoint trits from nine through
42 normalized or 41 raw, and the numerical cache thereafter over the checked
range. Qualify the headline about repeated timing by the measured grid size.
The clocks cover resident integer banks and published setup checks. Feature
acquisition, general model behavior and guard runtime remain outside the timing
evidence. [Timing receipts](../../affine/times.json)

## Deterministic frontiers

The nine completion receipts match their driver, snapshot and timing-log
digests. Logged setup took 0.082 seconds and the case intervals total 49.576
seconds on the archived worker. The seven row searches were precisely the original census stops.
The fresh runs log 784,791 points, 208,710,996 pair charges including 186
tile charges, and reservations within one million slots per projection. On
every projection the fresh row pairs plus the original census work already
exceed the old 50 million pair allowance. The original cap outcomes still
apply to those attempts. [Earlier census](../../../tc-overnight/reports/shared.md)

Independent slope grouping reproduces the 4,645 tagged row hull vertices.
Repricing each archived midpoint mask and solving three small price-tree
queries per table checks both ends of the reported deterministic plateau.
The losses strictly improve at the new right endpoints. All seven old
exclusive bounds lie inside the new intervals. The six-decimal queries at
158 and 165 lie past the original proofs and are covered by the new checks.
The other five rounded queries already lie inside their original proof
intervals. [Earlier midpoint certificates](../../../tc-overnight/reports/midpoint.md)

The global checks reproduce both 222-point tagged exposed hulls from the 96
local menus and confirm both historical 90-stage charges and stop
reservations. A heap control with two equal-cost candidates keeps the lower
tag and peaks at eight live entries. The tail of each final heap merge also
reproduces the recorded peaks of 55,988 and 55,324 given the recorded
incoming and outgoing sizes. Those peaks include the old list, output and
remaining stream heads. Adding the reference curves gives 85,962 and
84,974. The largest-first and smallest-first runs changed order and
algorithm together. Their wall clocks compare the two complete methods on
these tables. [Compact frontier check](check_frontier.py)

The deterministic fusion extrema can be proved without reconstructing either
full global curve. On each common exposed cell let $H$ be the interpolated
hull loss and $U$ the loss of the last affordable hull vertex. Then
$H_f-U_s\le D_f-D_s\le U_f-H_s$ for the deterministic optima $D$. All 368
exposed cells give the reported exact minimum as a lower bound and the tail
attains it. Only the first fused exposed cell can attain or exceed the reported
maximum. A dictionary merge truncated at that cell's right endpoint checks
the claim, with 1,657,832 separate and 192 fused candidate-pair bounds. It
reproduces the exact attaining interval and verifies 7,059 separate changes
below common feasibility. The 52,565 reported cells are consistent with
29,974 plus 29,650 minus those 7,059, with zero coincident common breaks.
The coincidence count, full point counts, full curve digests and full
expansion totals rely on the recorded full runs. The old midpoint loss
difference also matches the replayed point proofs. [Earlier fusion bounds](../../../tc-overnight/reports/fusion.md)

Ordering remains a heuristic. The three trades $(6,5),(4,4),(2,4)$ use 14
pairs in sum order and 12 in slope order. They yield the same deterministic
first loss of 4 at budget 8. The expected hull gives $10/3$ there by mixing
two different realized budgets. The finite W4A8 menus and additive squared
projection errors define this result. For C, the evidence strengthens exact
choice on acquired tables. Acquisition and sketch construction costs remain
outside this frontier timing. A same-order merge comparison could isolate
the heap's storage and timing effects. [C criterion](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md)

## Replay

From the repository root, use Python 3.11 with assertions enabled. The two
compact checks use the standard library, archived inputs and targeted
certificates. The selected unit tests use synthetic cases and stored receipts.

```sh
set -e
set -o pipefail
export PYTHONDONTWRITEBYTECODE=1
shasum -a 256 -c artifacts/tc-followup/reviews/old-replay/inputs.sha256
python3.11 -B artifacts/tc-followup/reviews/old-replay/check_affine.py
python3.11 -B artifacts/tc-followup/reviews/old-replay/check_frontier.py
(
  cd artifacts/tc-followup/affine
  shasum -a 256 -c SHA256SUMS
  shasum -a 256 -c inputs.sha256
  python3.11 -B checks.py | diff -u simplex.json -
  python3.11 -B bench.py | diff -u timing-summary.json -
  python3.11 -B -c 'import audit; print(audit.controls())'
)
(
  cd artifacts/tc-followup/frontier
  python3.11 -B -m unittest -v test_run.Controls.test_recorded_run \
    test_run.Controls.test_rows test_run.Controls.test_order_can_cost_more \
    test_run.Controls.test_banks test_run.Controls.test_penalty
)
```
