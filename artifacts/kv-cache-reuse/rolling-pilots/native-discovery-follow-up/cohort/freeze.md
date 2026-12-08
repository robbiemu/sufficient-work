# Frozen packed conditional replay on the later PG-19 window

The primary panel is layer 17, KV group 0, all 22 offsets from the existing
PR #16 schedule and later-window holdout. The capture uses SmolLM3-3B BF16,
PG-19 test book 37702 source token indices [100000,165088), and 384 native
greedy continuation calls. It shares the model, book and tokenizer with
the development endpoints. The operands and trajectory are disjoint.
The native capture annotation records no official stop token. Do not
choose or remove offsets after inspecting reader results.

Use the already verified RULER-only policy of packed-backing/ladder-final-center.json.
This means the three RULER layer-17 archives for external calibration, the
64K RULER exact exponent alphabet, native 256-bit fine code and two fixed
phase anchors at decoder positions 65088 and 65471, nearest phase by absolute
position, the published 16-row conditional blocks, and the original grid,
5% actual FP32 weighted-RMS gate, packed exact fallback and query-local
address retention. The two other compared policies are matched signed
selective and physical split 2+1+1 with eight-row checkpoints. G0 is the
existing calibrator's specialization. No additional per-group fit is used.

Use only the paid reader and issued-word gate on the paid branch. The seed
is the existing held-out identity (smollm3, pg19-later-window-100000,
65536, 17, 0, position), replica zero. Lookup of prior sample/stopping
transcripts, comparator receipts and full dense verification occurs after
the paid reader returns. Report nearest-rank p95 for per-call key reads,
winning calls and total bytes. Report the four publications, chronological
raw append writes, separately charged candidate-only standalone exact-input
reread, K resident bytes, pivot traffic, conditional and fine traffic, and
fallbacks. For the emitted FP32 words, check the paid directed bound and
independently enclose realized Euclidean error divided by the original
weighted V RMS using exact integer dots and directed MPFR weights. Compare
paid pivots, shared marks and every executed hit/heavy set to a completed
tape in verification. Record the separate ordinary unopened-mass bound
from retained paid caps and exact operands with its realized dense value.
The primary question is the persistent logical-byte comparison. The CPU
replay produces no device timings or device scratch-traffic measurements.

Schedule [0, 1, 16, 48, 80, 112, 126, 127, 128, 144, 176, 208, 240, 254,
255, 256, 272, 304, 336, 368, 382, 383]. Seals occur on calls 0, 127, 255,
and 383 at sealed counts 65024, 65152, 65280 and 65408.
