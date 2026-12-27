# Hard budgets on the archived W4A8 stack

**Supported for the two frozen deterministic curves.** This internal Codex
review of [lookup.py](../../frontier/lookup.py) at SHA-256
`1648d09bc0c53b2a84438dc200af08f34ba34e35cddded303cef3a25b23a3cd0`
matched all 29,974 separate and 29,650 fused points. The [independent
scan](check.py) reproduced the [penalty receipt](../../frontier/receipts/penalty.json)
over 52,565 common intervals, including the constant tail. Exactly 7,059
separate changes precede fused feasibility. No two breakpoints coincide
across policies. The minimum and maximum extra first squared errors are
about 20.9644593591 and 178.7663472983. Below common feasibility the
lookup omits the difference.

## Why the lookup works

Both losses add across the [96 independent banks](../../../tc-overnight/shared/fused/stack.json).
The [solver](../../frontier/run.py) extends each retained prefix by every
choice in the next bank. Sorting those sums or merging translated sorted
lists gives the same order by second loss, first loss and integer tag.
A discarded prefix has a retained replacement no worse in either loss
with all the same continuations. For equal losses, appending the same
disjoint tag bits preserves the lower tag. Induction gives the complete
staircase if the run finishes on complete menus.

Second costs increase strictly while first costs decrease strictly.
In ticks of $2^{-160}$, row $i$ gives the minimum on $b_i\le B<b_{i+1}$.
The last row has no upper limit. Before the first point no encoding fits.
Both policies use the separate
endpoints for `middle`. Their returned tags agree with the archived
[midpoint witnesses](../../../tc-overnight/reviews/stack-point/review.md).

For example, `102620.553494854774` and `102620.553494854775` round to the
same binary64 value. Exact decimal queries admit only separate at the first
budget and both at the second. The scan checked every breakpoint and
one third of a tick below it, then compared 48 full responses including
the 168 actions for each feasible policy. Use strings accepted by Python's
`Fraction` within integer conversion limits. On CPython 3.11.15 the default
4,300-digit limit rejects the denominator of `1e-4300` during output.
A negative fraction needs the option terminator, as in `lookup.py -- -1/2`.

## What the checks establish

The three canonical receipts agree with the driver, snapshot and [logged
digests](../../frontier/timing.jsonl). The curve hashes cover decompressed
ASCII lines with decimal second and first ticks and a lowercase hexadecimal
tag. The [input manifest](inputs.sha256) also pins the gzip files. Decoding
by repeated division in original bank order reproduced every cost. Each
of the 713 separate and 749 fused bank entries matched the archived per-arm
costs, with one activation pair per fused bank. All 442 exposed edges attain
the sum of the local supporting minima. No single bank can improve a
stored choice before its next breakpoint.

The [earlier check](../old-replay/review.md) proved the extrema separately.
Completeness of the intervening rows still depends on the [recorded
runs](../../frontier/README.md) and [bank coverage](../../../tc-overnight/reviews/fusion/review.md).
Take menus $\{(0,3),(2,0)\}$ and $\{(0,2),(1,0)\}$ in second, first
order. Dropping $(2,2)$ preserves the exposed hull and all remaining
witnesses. From $(1,3)$ neither bank alone improves first loss at budget
2. Switching both attains 2. The original checksum rejects the omission,
while a fresh checksum of the shortened table passes the byte check.

Fusion saves 4,137,984 activation bytes at the same recorded weight cost.
This compares unequal payloads on isolated projections. The
[3,242,633 compressed bytes](../../frontier/tables/) are additional offline
lookup data. Each CLI query loads both curves. A resident book reuses them
for two binary searches and action decoding per request. The [signed loss
sketch](../../../../records/631be862-18a4-407e-aa31-545b3c886c56.md) fixes
A8 and uses a different action set. The check skipped product acquisition,
global optimization, archive writing and timing. It gives no construction
speedup for [C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md)
or general [OP4 converse](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).
Could a compact certificate exclude all improving multi-bank exchanges?

## Replay from the repository root

Use CPython 3.11.15 with assertions and the standard library.

```sh
set -eo pipefail
F=artifacts/tc-followup/frontier
R=artifacts/tc-followup/reviews/lookup
shasum -a 256 -c "$R/inputs.sha256"
(cd "$R" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$F/lookup.py" --audit | diff -u "$F/tables/audit.txt" -
python3.11 -B "$R/check.py" | diff -u "$R/check.txt" -
```
