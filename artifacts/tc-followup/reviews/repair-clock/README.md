# Internal review of the exact product repair clocks

The [paired comparison](../../plans/repair.md) supports an **8.2545% reduction**
in resident cost on the 154 comparison maps. Sparse repair saved 1.871908 s
across two passes. It was faster on 289 of 308 calls and 149 of 154 maps
when each map's two calls are added. Alternating the first method and reversing
the order gave savings of 0.912231 s with compact first and 0.959678 s with
repair first. Both passes used the same data. The 14 development maps in
layers 0 and 12 are separate. [Recomputed results](check.txt)

| Comparison seconds | Compact dense | Guarded repair |
| --- | ---: | ---: |
| Through packet checks | 12.908310 | 11.021921 |
| Direct arithmetic and digest checks | 9.255452 | 9.269933 |
| Common search and witnesses | 0.513584 | 0.513584 |
| **Total** | **22.677346** | **20.805438** |
| First pass including search | 11.360326 | 10.417680 |
| Reversed pass including search | 11.317020 | 10.387758 |

## What the replay checked

[check.py](check.py) reads the receipts independently of the
[summary](../../calibration/repair_summary.py). It checks source and build
digests, capture and bank pins, layer and projection identities, all 168
table hashes, search reservations and receipt links. Rebuilding each packet
from the integer tiles reproduced all 840 frames byte for byte. Every one of
the 540 fixed and 577 joint witnesses attained both recorded losses. The
[earlier packet audit](../packet/review.md) covers frontier completeness.

Both methods take the same resident BF16 values, with private caches and
88 comparison bank misses per method per pass. The
[driver](../../calibration/repair_run.py#L54-L145) checks all integer code
products against a binary64 contraction and samples original entries with
integer dots. Each call must match the saved blocks, code and product hashes,
units and packet report. The second call in each pair checks the complete
original target against the first. The stored `match` copies the prior hashes.
Evidence for these live equalities depends on the pinned driver's assertions.
The local replay has neither the raw operands nor per-call target arrays.
[Synthetic arithmetic review](../repair/README.md)

## Costs and boundaries

The [guard](../../calibration/repair.py) counts both activation digits for
each trailing weight and just the leading weight for each trailing activation.
This charges the trailing pair once. Reapplying the inequality to the saved
counts gives 147 sparse maps and six compact maps per pass. Map 139 used
92.85% of the correction allowance. Map 132 would have used 115.96%.
Both routes fell back on map 153, whose archived six digit products exceed
the two-by-two format. The timers include rejection and fallback. The summary's
split and target subtotals omit this map. Its six dense products add
3,347,054,592 multiply-accumulates per method over two passes.

Original products took 4.852451 s for compact and 2.959822 s for repair
inside the totals. All 147 sparse maps saved time on that phase across both
passes. On map 150 the 0.005148 s product saving accompanied an extra
0.021615 s forming losses. Repair took 0.017723 s longer overall.

The [common search](../../calibration/search.py#L31-L71) includes the
reservation, fixed and joint searches, witness checks and comparison. The
worker timed it once per table and the totals charge it once per method
and pass. The blind check took another 0.001950 s. Comparison layers record
one shared startup value of 1.756009 s. The layer timers include 0.783446 s
outside the two methods, including 0.117185 s of reads, saved and paired
checks, the fallback census and 0.544479 s of other overhead. Even assigning
all 0.783446 s to repair would leave 1.088463 s saved. Capture, builds,
startup, receipt writing and independent audits lie outside the comparison.
The saved clocks cannot establish the duration of unrecorded attempts.

For [C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md),
each fixed W4A8 mask sums one cell per tile and column block. The identical
cells preserve both isolated squared losses at every mask and hence the
optimal first loss at every feasible ceiling.
Both methods build five packets and use the saved full block search.
The comparison leaves open whether building and querying packets beats
retaining the exact frontier for the same requests. It supplies no fresh
checkpoint, training or inference timings.

## Reproduction

Run from the repository root with Python 3.11 and the standard library.
The local check used 3.11.15. The [input pins](inputs.sha256) include the
summary source and expected JSON, the repair receipts and the nested
[clipping manifest](../../calibration/clipping.sha256).

```sh
set -eu
x=artifacts/tc-followup
c="$x/calibration"
r="$x/reviews/repair-clock"
shasum -a 256 --check --status "$r/inputs.sha256"
shasum -a 256 --check --status "$c/clipping.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
tmp=$(mktemp -d)
python3.11 -B "$c/repair_summary.py" "$c" "$tmp/replay.json" > "$tmp/summary.txt"
cmp "$tmp/replay.json" "$c/repair_summary.json"
python3.11 -B "$r/check.py" > "$tmp/check.txt"
diff -u "$r/check.txt" "$tmp/check.txt"
```
