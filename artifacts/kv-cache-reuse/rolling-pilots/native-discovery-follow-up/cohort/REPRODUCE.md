# Reproduce the held-out layer-17 group-0 replay

The experiment reuses the RULER-only 64K calibration and the checked packed
conditional reader. It uses the 22 matched offsets on the later PG-19
window. The protocol and corpus identity are in
[freeze.md](freeze.md). Read counts are logical persistent transfers with
128-byte line retention within the query and 256-byte exact raw rows.
The CPU replay measures logical bytes. Device timing and scratch traffic are unmeasured.

Run from the native key buckets experiment worktree. The worktree must
contain the existing packed reader and prior holdout artifact sources.
The base revision is 2e303809e9fbe9b1aa55c6bdba654558aacabc8d. The harness
also checks the SHA-256 of the local untracked packed source and other
named inputs. Keep Python assertions enabled. Use the earlier verified
archive roots or staged data with the exact same hashes.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
REPO="$PWD"
PACKET="$REPO/artifacts/kv-cache-reuse/rolling-pilots/native-discovery-follow-up/cohort"
PY=/private/tmp/k-pr15-followup.A66C8B/native-env/bin/python
RULER=/private/tmp/pr16-stage.RRsxegqg/verified/raw/smollm3
FRESH=/private/tmp/k-li-retrieval.A1Z4ja/fresh-native/raw/smollm3/pg19-65536-later
CFG=/private/tmp/k-pr16-s7.CvgzRsFC/capture/models/smollm3/config.json
OUT=$(rtk proxy mktemp -d /private/tmp/k-packed-cohort-review.XXXXXXXX)
rtk proxy cc -O2 -I/opt/homebrew/include -L/opt/homebrew/lib -dynamiclib \
    "$REPO/artifacts/kv-cache-reuse/rolling-pilots/directed-sampled-output/review/weight.c" \
    -lmpfr -lgmp -o "$OUT/weights.dylib"
rtk proxy "$PY" -B "$PACKET/replay.py" "$REPO" "$RULER" "$FRESH" "$CFG" \
    "$OUT/weights.dylib" "$OUT" "$PACKET/freeze.md"
rtk proxy "$PY" -B "$PACKET/compare.py" "$REPO" "$OUT"
for artifact in isolated_paid_hull.py paid.json verification.json summary.json; do
    rtk proxy cmp "$PACKET/$artifact" "$OUT/$artifact"
done
~~~

The launcher derives the paid-only entry point from the pinned serving
source by supplying the later-window seed and moving comparator and dense
validation out of the issued path. The derived entry point preserves the
paid read control flow, certificate and fallback. The replay writes each
paid receipt before verifier-only dense operands are examined. The verifier
checks the actual FP32 hashes, exact native pivots, all materialized cap
inequalities, all visited exact hit and heavy decisions on the addressed
tape, and the deterministic dense realized RMS bound. The separate ordinary
cap uses the original words at already-purchased IDs and the paid cap state.
The ordinary cap is a verifier-only calculation. The paid gate checks the
issued sampled words under the existing ideal-row-mark confidence event,
with 5% false-issuance budget per fixed query/head and 20% by union bound
for a group of four. The seeded finite replay establishes the recorded
decisions and realized errors on this capture. The comparison script
opens frozen matched receipts after validating the two candidate ledgers.

The independent score-gap diagnostic may be repeated after the paid run.
It compares the exact maximum to the maximum over row zero and the visible
suffix. Its result is a verifier-only input to the research discussion.

~~~sh
rtk proxy "$PY" -B "$PACKET/witness.py" "$REPO" "$FRESH/layer_17.npz" \
    "$OUT/paid.json" "$OUT/witness.json"
rtk proxy cmp "$PACKET/witness.json" "$OUT/witness.json"
~~~
