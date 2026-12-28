# Internal arithmetic and timing audit of the repair comparison

26 December 2026, before the paired measurement. The [plan](../../plans/repair.md)
and [source digests](inputs.sha256) define the scope. This check supports the
revised driver for a paired run. It establishes no worker timings or speedup.

## Reproducible failure and correction

The original driver at
`fa8a6ef3d62ac5eca8dc4d896fcc2eafb920b19fd547f7ce52e495a30c0db644`
failed on the first matching synthetic map. [centers.side](../../calibration/centers.py)
returns each pair of count reports as a tuple. A saved JSON receipt restores
them as a list, so ordinary dictionary equality fails. This affects either
method, including the archived fallback.

[check.py](check.py) reverses the one comparison edit in memory, checks the
original digest and reproduces the failure. The revised
[driver](../../calibration/repair_run.py) compares both checks as canonical JSON
and still compares the full block tables. It passed both method orders on three
synthetic maps sharing a bank. Mutating a single saved loss and changing a
packet hash each caused rejection in separate trials. The fixture builds its
gzip receipt with the archived measurement code. It runs the actual comparison
functions extracted from the source, supplying in-memory inputs, a no-op poll
for synthetic data and an int32 NumPy contraction. Worker setup, guards, I8MM
execution and actual model data are outside this replay.

## Arithmetic checks

* The independent reference decodes raw BF16 fields in units of `2^-133`,
  selects the nearest positive binary16 scale by integer distance with even
  ties, then rounds the code by integer division and remainder. It covers all
  normal words and both zeros in exponent-grouped rows for both peaks and both
  divisors. The 254 subnormal words each requested fallback. Cell midpoints
  in the fast path are exact binary32 products of a binary16 scale and a half
  integer with at most eight significant bits. Both bounded cell sides are
  checked, with the clipped outer sides open to infinity.
* The row exponent equals the minimum nonzero binary exponent from `frexp`
  minus eight, floored at −133, or −7 for a zero row, as in the archive.
  With at most two digits, truncation toward zero preserves the sign of the
  remainder. The script checks `k*(2^w-1)^2 < 2^53` for every supported length.
  Ordinary binary64 digit dot products and int64 correction sums therefore
  stay exact in every grouping. With both shifts at most 26, all partial
  expressions in the reconstruction have magnitude below
  `2^53*(2^26+1)^2 < 2^106`, inside signed 128 bits. The sparse loop adds
  high–low from activation hits and low–high plus low–low from weight hits.
  For 64 rows and length 16, six weight tails and four activation tails use
  exactly 1,024 correction products. One extra weight tail rejects the route.
* The lift guard compares signed magnitudes before shifting unsigned bits.
  The test rejects either sign at magnitude `2^118`. A zero obtained by
  cancellation survives shift 118 and conservatively falls back at 119.
  The cost guard bounds decoded magnitude using the entire int32 range and
  both positive scale maxima. Each error has magnitude below `2^119`. In a
  square, the low limb squared plus an old limb is at most
  `(2^64-1)^2+(2^64-1) < 2^128`. The doubled cross term is below `2^120`
  and the high square below `2^110`, leaving room for incoming carries. The
  512 squares total less than `2^247`. Opposite signs with both int32
  endpoints and extreme scales exercised all four limbs up to 247 bits.
* The oracle takes Python integer dots in units of `2^-266`, subtracts
  code dots times both scale ticks shifted by 218 and sums squares directly
  in `2^-532` units. All entries and all four recipes matched on three
  small matrices for compact, guarded and forced sparse routes. Product-only
  checks at lengths 896, 4864 and 8192 use one weight row. Both routes also
  recovered exact archived results after separate lift and cost rejections.

## Timing interpretation

The two routes use separate caches per layer and pass, the same split and
encoding, the same dense code kernel, packet checks, full code-dot check and
sampled raw-entry check. Projection parity decides the first order and pass
two reverses it. The compact route stacks only rows with residuals after the
leading rows. The sparse route pays for hit lists, transposes and corrections
inside the original-product timer. Split and product subtimers are nested.
The method total includes direct checks. Through-packet time ends earlier.
The saved checks, complete inter-method target comparison and receipt work
sit outside these method totals. The saved archive provides block losses
and digests, with independent original entries sampled during each call.

If fallback occurs, both through-packet and total time already include the
rejected attempt. The reported cache miss then describes the archived cache,
and the separate archived census stays outside the method total. The plan's
common search and witness verification must still be charged equally to each
method and pass when reporting total calibration cost. Whether the sparse
admissions save time after all charges remains open.

## Replay

Run from the repository root with Python 3.11 and NumPy available. The local
check used Apple clang 21.0.0 on arm64, Python 3.11.15 and NumPy 2.3.5.
Expected output is in [check.txt](check.txt).

```sh
set -eu
X=artifacts/tc-followup
R="$X/reviews/repair"
shasum -a 256 -c "$R/inputs.sha256"
(cd "$R" && shasum -a 256 -c SHA256SUMS)
tmp=$(mktemp -d)
clang++ -std=c++17 -O3 -ffp-contract=off -dynamiclib "$X/calibration/repair.cpp" -o "$tmp/repair.dylib"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONPATH="artifacts/tc-overnight/shared${PYTHONPATH:+:$PYTHONPATH}"
{
  python3.11 -B "$X/calibration/test_repair.py" "$tmp/repair.dylib"
  python3.11 -B "$R/check.py" "$tmp/repair.dylib"
} > "$tmp/replay.txt"
diff -u "$R/check.txt" "$tmp/replay.txt"
```
