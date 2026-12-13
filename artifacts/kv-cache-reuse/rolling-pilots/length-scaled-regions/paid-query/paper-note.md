# Building the draft

The [TeX source](../../../../../drafts/certified-attention-from-integer-halfspace-sums.tex) typesets the [proof](proof.md), adds the backing-line controls and expands the downward coefficient and nearest-word argument. The revised manuscript also includes the complete growing-key/query-precision corollary, the exact-key dictionary comparison and the duplicate-free control. A further correction cites the direct fixed-dimensional attention predecessors and proves that sufficiently fine additive accuracy implies the RMS and FP32 target; the [source audit](review/revision/prior.md) and a [fresh independent proof review](review/revision/additive-rms.md) checked these additions. The [PDF](../../../../../drafts/certified-attention-from-integer-halfspace-sums.pdf) includes the six-row example as a diagram. The [manuscript audit](review/paper/README.md) describes the checks against the reviewed proof and receipts.

From the checkout root, choose a writable directory for `OUT`. This command uses Python 3 with ReportLab 4.4.9 and pdfLaTeX. The original deposit used TeX Live 2026; the revised PDF used pdfTeX 1.40.26 (TeX Live 2025/dev/Debian), with the installed LaTeX format and font maps generated locally. It creates the diagram in a temporary directory and compiles twice with shell escape disabled.

~~~sh
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query
python3 -B "$P/paper.py" "$OUT"
~~~

Directly compiling the TeX without the generated illustration produces the text-only version. PDF creation timestamps may differ across builds. The contribution identifier printed in the manuscript now links to [the result record](../../../../../records/408e11ab-7f49-4e41-9231-f887385228c1.md). The earlier manuscript audit records its original reviewed hashes; the fresh [precision review](review/revision/precision.md) and [dictionary review](review/revision/dictionary.md) identify the revised evidence. The [prior-work correction record](../../../../../records/674d5df0-1e65-4405-a005-066a791e0a4f.md) qualifies the contribution claim without changing the index theorem or control operands. The deposited files have the following SHA-256 digests.

| File | SHA-256 |
| --- | --- |
| TeX | `72b6b426aef9195c6fc57bbcc066c52328c963a9cff6d3a34694d3ff4bea1eb6` |
| PDF | `2e934e55e162ff47936ed13e097b94940a10fcb3cede7372a21a827f55a42270` |
