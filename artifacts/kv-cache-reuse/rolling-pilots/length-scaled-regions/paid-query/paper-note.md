# Building the draft

The [TeX source](../../../../../drafts/certified-attention-from-integer-halfspace-sums.tex) typesets the [proof](proof.md), adds the backing-line controls and expands the downward coefficient and nearest-word argument. The [PDF](../../../../../drafts/certified-attention-from-integer-halfspace-sums.pdf) includes the six-row example as a diagram. The [manuscript audit](review/paper/README.md) describes the checks against the reviewed proof and receipts.

From the checkout root, choose a writable directory for `OUT`. This command uses Python 3 with ReportLab 4.4.9 and pdfLaTeX from TeX Live 2026. It creates the diagram in a temporary directory and compiles twice with shell escape disabled.

~~~sh
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query
python3 -B "$P/paper.py" "$OUT"
~~~

Directly compiling the TeX without the generated illustration produces the text-only version. PDF creation timestamps may differ across builds. The contribution identifier printed in the manuscript labels this draft. The deposited files have the following SHA-256 digests.

| File | SHA-256 |
| --- | --- |
| TeX | `ade2aaa258559b9b547d77f65181309d91ffedea5935e3b869ff81b5302e13ab` |
| PDF | `4c827905120bc44e5894b7d2748858997cb3edaa5be9d8c4a3f3d934e6f3f26f` |
