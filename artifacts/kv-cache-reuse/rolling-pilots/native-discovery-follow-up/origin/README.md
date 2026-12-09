# A paid fixed score origin

At query entry take the largest exact dot over chronological row zero and the exact suffix, with earliest ties. An origin computed before examining the marks rescales all true weights by a fixed positive factor, leaving exact attention and its original weighted value RMS invariant. The sampled estimator and its deterministic heavy terms use the new weights without clipping at one. A heavy may exceed one. Light probabilities at level \(t\) are still \(w/t\) with \(w<t\). If directed point or interval arithmetic cannot represent a decision, use the existing dense completion and price its sunk reads. [Paid control](origin.py) · [Audited proof and reproduction commands](../review/origin/REVIEW.md)

On 22 later-window calls the best paid row is the true earliest maximizer for all 88 heads. The origin stage reads zero fine rows. Subsequent sampling buys the same exact keys and fine codes on every call, preserving the emitted hashes, original tape, and adaptive stops. Fixed-grid p95 key traffic stays at 7,069,184 B. [Held-out comparison](later-checked/comparison.json)

The external RULER ladder identifies two heads with nonzero logit gaps. At the 16K cold call the shift increases paid K by 1,536 B. At the 32K seal it saves 5,248 B. Both mixed-calibration 64K development calls preserve the same query bytes and sample. A separate stronger-stage ablation chooses a directed upper score origin for the changed-grid aggregate residual route. An arbitrary-precision proposal path allows larger finite integer proposal caps. It preserves all six word hashes versus the original scaled residual audit, including identical 64K K and V bills. [RULER-only ladder](ladder-checked/comparison.json) · [Mixed development](mixed-checked/comparison.json) · [Scaled coarse-origin control](coarse-scale-wide.json)

The three fixed-origin receipts use the same chronological writer as the original packed reader. Use the sibling cohort and independent review recipes to repeat them. Build the signed MPFR verifier with a relative output name for byte-identical library provenance.

~~~sh
rtk proxy cc -O2 -I/opt/homebrew/include -L/opt/homebrew/lib -dynamiclib \
    "$ORIGIN/weights_signed.c" -lmpfr -lgmp -o weights_signed.dylib
~~~

The widened coarse runner is provided because the independent arithmetic check instruments that exact source. Derive it again from the pinned prior runner. Without `--wide` the finite 4096 proposal cap guard remains in place, and all six rows use dense completion.

~~~sh
REG="$REPO/artifacts/kv-cache-reuse/rolling-pilots/regional-hull"
rtk proxy "$PY" -B "$ORIGIN/derive_coarse.py" \
    "$REG/scaled-native/scaled_audit.py" "$OUT/coarse_audit_wide.py" --wide
rtk proxy cmp "$OUT/coarse_audit_wide.py" "$ORIGIN/coarse_audit_wide.py"
rtk proxy env PYTHONPATH="$REG/scaled-native" "$PY" -B "$OUT/coarse_audit_wide.py" \
    "$REPO" "$RULER" "$CFG" "$REG/hull" "$REG/growth" "$OUT/coarse-scale-wide.json"
rtk proxy cmp "$OUT/coarse-scale-wide.json" "$ORIGIN/coarse-scale-wide.json"
~~~
