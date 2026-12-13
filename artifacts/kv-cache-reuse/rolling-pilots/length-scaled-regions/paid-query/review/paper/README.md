# Independent manuscript review

**Verdict — supports.** The [manuscript](../../paper-note.md) meets [K](../../../../../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md#what-would-settle-it) as a constructive upper bound under the stated access model. On a checked publication of a nonempty append-only cache of finite 128-coordinate BF16 keys and values, with finite BF16 queries of the same width, the Euclidean error of each emitted FP32 vector against real dense attention is at most 3.6% of that head’s original attention-weighted value RMS. This holds simultaneously for a fixed number of heads, including zero RMS.

## Proof and appendix

All 156 mathematical expressions in the shared sections of the [TeX source](../../../../../../../drafts/certified-attention-from-integer-halfspace-sums.tex) and [corrected proof](../../proof.md) matched after whitespace normalization. The prose preserves the [correction about writer randomness](../criterion/README.md#a-correction-and-its-regression). The closed-cell restriction assigns every mixed row to a vertex pair with no strict sample separator. The pair tests bound the union of these rows by half the node. The fanout bound gives \( \log_2\theta<(463000-499999)/500000<0 \). Even counting repeated accesses, the directory, local search, leaves, 530 maximum probes and up to \(96p\) bin probes fit the stated sublinear bound. Only construction uses an expectation.

I traced [the head](../../bucket.py) through [the numerical routines](../../../dyadic/terminal.py). The ceiling, odd Taylor degree and downward squares give a deficit below \(2^{-p-1}\) before the last floor. Centering and nearest-word optimality give a factor below 0.03521 including subnormals. [My checker](check.py) tested 3,917 coefficient cases, including every 64K endpoint at \(p=40\), and 3,068 signed rounding cases including halfway ties at every normal exponent boundary.

## Printed controls

I reran [the five synthetic cases](../../check_tree.py) and [the two native controls](../../native_tree.py) on CPU with CPython 3.12.10, NumPy 2.5.5 and MPFR 4.2.2. Both scripts matched the complete saved JSON. The 4,096-row builds paid 354,944 B with staging and 202,448,640 B without, versus 2,097,152 B dense. The 128-row control with all coordinates varying paid 65,920 B versus 65,536 B. The native controls paid for every row plus 192,640 B and 193,024 B of index access.

I separately binned exact native dots by integer division, used the checked coefficients, rounded by quotient and remainder, and reproduced both four-head FP32 hashes. For a second error check I enclosed every shifted weight \(e^{-a}\) between \((1-a/2^{56})^{2^{56}}\) and \((1+a/2^{56})^{-2^{56}}\) with 140 fractional bits and outward squaring. In units of \(2^{-51}\) each lower integer weight needed at most two extra units for an upper bound. I bounded each component of the weighted residual using that slack and used lower weights for total mass and energy. The squared error ratios at offsets 127 and 255 were at most \(1574411522140\cdot10^{-18}\) and \(1480982446632\cdot10^{-18}\). Both fit the printed bounds 0.001255 and 0.001217 after taking square roots.

To reproduce the controls and independent check, use the [native setup](../../reproduce.md#native-replay) from the repository root.

~~~sh
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query
"$Y" -B "$P/check_tree.py"
"$Y" -B "$P/native_tree.py" "$RAW" "$MPFR"
"$Y" -B "$P/review/paper/check.py" "$RAW"
~~~

The high-dimensional enumeration and writer fallback rest on the proof. I checked the manuscript source and receipts without rebuilding the PDF or measuring latency. The result gives no shared-mark recovery, [missed-hit certificate](https://arxiv.org/html/2610.24991v1#A1.SS9) or ordinary unopened-mass guarantee.

| Reviewed file | SHA-256 |
| --- | --- |
| TeX | `ade2aaa258559b9b547d77f65181309d91ffedea5935e3b869ff81b5302e13ab` |
| proof.md | `ee6e6fbf8010fa8510e5ae33eb4bf0cf2eddf46edada0f32b6122ebc322ff188` |
| bucket.py | `b267c07e55e30530041ac9946f8481302f81ce23b51837bd8dcc72309903a1d5` |
| ../dyadic/terminal.py | `18bbdf81ab6c3643892d81c7345eaf534eb40adb9972b3b01d525183e5ac594d` |
| [tree.json](../../evidence/tree.json) | `583056c36d3f9c7c486cf3a2ff53e789e45dafc75c4d9820b584df1ad484a1c8` |
| [native-tree.json](../../evidence/native-tree.json) | `c43eced3331d52dafa146c6c9c4aa3542f303bc8348c7dab49f2e944c203b929` |
| [Independent checker](check.py) | `e7c0d1bb054ef1991e5e38f60c2233ce1c76f76e72242798ee228c5d317d84ab` |
