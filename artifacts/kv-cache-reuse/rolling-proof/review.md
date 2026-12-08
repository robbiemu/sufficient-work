# Independent pre-Lean review of the growing-cache proof

**Verdict.** The written proof supports Theorem 1, Lemmas 2–7 and Corollary 8 under the published hypotheses. It is ready to formalize. The reviewed Markdown file has SHA-256 `80243baa38ee6e123f0f226bc2ddc1fafee552ba93e3b6663bd4d84bd768e3a9`. The code and earlier Lean lemmas were checked at commit `b9de6f2af66ad004d3fadcd0d19f551242ec981f`.

The append rule preserves the suffix boundary on either side of a seal. For a page with error rows `vᵢ − cᵢ − m`, the mean is `μ − m` and the centered rows are independent of the stored center. The interval version of `pageResidual_le_interval` therefore gives the coarse cap. The Gram bound uses row sums of absolute entries of the symmetric Gram matrix, so the entrywise upper bounds may themselves be asymmetric. The complete cap follows from the row triangle inequality. Cauchy–Schwarz on the original energies combines disjoint processed portions. For the ideal budget this step uses the true rowwise error cap for a complete tile. For a directed gate an upward row radius or downward energy may leave too little allowance on a complete choice. The resulting accumulator still bounds the actual error. `normal_pass` uses the Boolean conjunction over all sharing heads and keeps that accumulator for the final check.

For the emitted vector, the five contributions telescope exactly, including the product of denominator error and the norm of the actual output. The code encloses the rounding residual for that vector. It charges both the coarse dot and its center correction. The positive-scale condition is needed for the mixed quotient. A vanishing complete representation identifies a vanishing original signal using `η < 1`. The sparse-signal bound uses Cauchy–Schwarz restricted to rows with nonzero complete values, and applies to the zero vector. The complete stream replaces the vector and its bound together for each selected head. Rebasing a retry on exact integer dot-product maxima multiplies all exact weights of the head by the same positive factor. The scaled error criterion is invariant. An exact rational calculation gave the draft’s threshold midpoint `1/20 − 1/1441151880758558720`.

The ordinary-query byte identity follows by subtracting the two code ledgers with identical exact keys and suffix payloads. It charges one aligned certificate stream of 784 bytes per sealed tile before final alignment. Terminal attempts, appends, seal traffic and retries have separate bills. The comparison establishes a deterministic per-call instance of K on the stated operands. The exact-key scan is linear. Li’s proposed sublinear index also needs a probabilistic recall guarantee and a confidence interval allowing for missed samples. [Li, Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9)

**Executed checks.** The two-head scalar example gives coarse caps `1/16` and `15/128`. The shared `0.098` allowance accepts the first and the second head requires full decoding. `artifacts/kv-cache-reuse/rolling-generalization/audit/audit_retries.py` generated a byte-for-byte copy of the committed `retry-audit.json` with Python 3.12.10, NumPy 2.5.5 and zlib 1.2.12. It exercises the all-zero return, successful exact-score recovery and terminal `excess pressure`.

An additional 192-row check used two heads with all entries zero except `v[0,0] = 7`, `k[0,0] = −128` and `q[0,0] = 8`. After a 41,472-byte complete retry, the first head returned zero and the second returned `0.03645833333333332`. Independent 80-digit arithmetic gave errors of approximately `1.61e−21` and `2.29e−17` on the original weighted-RMS scale. Both certificates passed. The source fixture is `check_signal.py` beside this note.

This review covers the written proof, its correspondence with the named reader and its settlement scope. Floating-point and codec contracts remain explicit premises of the mathematical theorem. Empirical timing, full-panel reproduction and the separate PR review fall outside this review.

## Reproduce the review fixtures

Use the pinned Python 3.12.10, NumPy 2.5.5 and zlib 1.2.12 environment. Set REPO to the checkout and OUT to writable scratch. The audit runner creates its dependency directory under OUT.

~~~sh
rtk proxy "$PYTHON" -B "$REPO/artifacts/kv-cache-reuse/rolling-proof/check_signal.py" "$REPO" "$OUT"
rtk proxy "$PYTHON" -B "$REPO/artifacts/kv-cache-reuse/rolling-generalization/audit/audit_retries.py" "$REPO" "$OUT" "$OUT/retry-audit.json"
rtk proxy cmp "$OUT/retry-audit.json" "$REPO/artifacts/kv-cache-reuse/rolling-generalization/audit/retry-audit.json"
~~~

[Reviewed manuscript](../../../drafts/certified-value-refinement-for-growing-kv-caches.md) · [Two-head recovery fixture](check_signal.py)
