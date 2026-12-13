# Certified attention from integer halfspace sums · Lean companion to v2

[Paper (PDF)](certified-attention-from-integer-halfspace-sums-v2.pdf) · [Proof guide](../lean/KVReads/Halfspace.md) · [Build, audit and replay](../lean/KVReads/Halfspace.md#reproduce-the-checks) · [Independent review](../records/c897d6f7-5758-4b34-837c-68e7ec259327.md)

**Lean now checks the integer reader described in v2.** Section 5.3 of the paper predates this formalization. The charged shared-mark proof mentioned there covers a different reader. The [original TeX](certified-attention-from-integer-halfspace-sums-v2.tex) and PDF retain their [published hashes](../lean/HALFSPACE-SHA256SUMS).

The [main theorems](../lean/KVReads/Halfspace/Theorem.lean) construct the index from a nonempty history of original rows. For 128-coordinate inputs with finite BF16 values, `native_attention` covers BF16 keys and queries and `lattice_attention` allows growing integer precision in units of $2^{-133}$. Every construction tape and every future batch satisfy the bound in Section 4. Each returned FP32 vector has error at most **1.439% of the original attention-weighted value RMS**, with canonical zero words at zero RMS.

The [cost proof](../lean/KVReads/Halfspace.md#what-the-cost-model-counts) charges the same calls in an indexed bit-cost model. Worst-case query work is sublinear at fixed head count and polylogarithmic input widths. The expected maintenance bound assumes a fixed input history. The [native controls](../artifacts/kv-cache-reuse/paid-comparisons/rounding/review.md) can use raw leaves and a different physical layout. Their measured byte counts come from those replays. The theorem gives no serving-time guarantee.
