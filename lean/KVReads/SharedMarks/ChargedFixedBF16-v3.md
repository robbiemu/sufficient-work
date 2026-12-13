# Charged retrieval on a bounded BF16 envelope

The [v3 manuscript](../../../drafts/shared-mark-retrieval-fixed-bf16-v3.pdf) gives the completed correspondence and verification commands for Theorem 1. Its [TeX](../../../drafts/shared-mark-retrieval-fixed-bf16-v3.tex) and the [review record](../../../records/d7d1ea4d-3c2f-4a6d-b440-c48268e07f49.md) identify the checked edition.

The main declaration is [`ChargedPacketReader.charged_bounded_envelope_retrieval`](ChargedFixedBF16.lean). It concerns a fixed exogenous call on finite BF16 operands with a valid paid header, positive key dimension and head count, and a uniform bound on the paid envelope ratio. The confidence guarantee covers every head's actual FP32 words. The expected bill includes dense completion. These hypotheses can make the proved reader use a dense exit at every measured length.

Use the [original declaration table](ChargedFixedBF16.md) to trace the writer, recovered masks, emitted arrays, costs and fixtures. It is preserved at the exact hash in the [formalization record](../../../records/ae4cecfa-8a4b-4474-90c1-fe883387c270.md). Its opening link is to the historical v2, which still described completion as future work. Use v3 above for the proof statement.

From `lean/` run the following.

```sh
lake --wfail build KVReads.VerifyChargedBF16 KVReads.AxiomAudit
lake env lean -DwarningAsError=true KVReads/VerifyChargedBF16.lean
lake env lean -DwarningAsError=true KVReads/VerifyChargedBF16Axioms.lean
```

The [manuscript inventory](../../Manuscripts.md) checks the [110-file manifest](../../CHARGED-BF16-SHA256SUMS) against the published source, including the [index preserved at 43ba6a4](../../README-43ba6a4.md). For the newer deterministic reader and other claims see the [proof-status table](../../../artifacts/kv-cache-reuse/paid-comparisons/README.md#proof-status).
