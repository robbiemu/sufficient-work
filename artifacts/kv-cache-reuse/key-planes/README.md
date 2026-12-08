# Paid low-bit key refinement for layer-zero value classes

The staged reader buys the same chronological class IDs, norm endpoints and exact tail as the complete-control reader. It also buys one coarse pre-RoPE key for each class in group 1. That key preserves both BF16 lanes of the 24 largest pre-RoPE pair magnitudes, ranked at construction. The low four mantissa bits in the other 80 coordinates occupy 40 B per class. A selected 128-B line supplies the exact suffixes for up to three classes. Group 0 buys complete exact keys through the same path as the control. The control chooses the cheaper complete format among the published packed exact bank and all four complete uniform bit-plane variants. The uniform two-bit format was cheapest in both groups throughout the frozen fourth panel.

## Comparisons

The development hybrid joins the measured group-0 exact and group-1 staged receipts using one paid shared header and ID stream. It wins 64/66, with paired p95 −0.03676 percentage points on PG-19 and −0.01385 on RULER. The fourth-panel policy and operands were frozen before the fourth-panel outcomes were inspected. The paired p95 below divides the callwise difference by original dense joint BF16 bytes.

| Fourth panel | Warm wins | Paired p95 | Mean warm difference | One transcode and eight queries per source |
| --- | ---: | ---: | ---: | ---: |
| PG-19 | 32/32 | −0.04239 pp | −59,104 B | −1,625,984 B |
| RULER | 30/32 | +0.00537 pp | −44,096 B | −1,220,608 B |
| Pooled | 62/64 | −0.03984 pp | −51,600 B | −2,846,592 B |

The median fourth-panel call saved 60,800 B in K and bought 12,032 B more V. The median prepaid group-1 key scan was 535,168 B and the median paid residual read was 94,208 B. The field ranges are 534,656–791,936 B and 54,272–164,864 B. Its stage left the low-bit records of 1,410–4,536 classes unread in group 1, including 469–1,767 classes with multiple positions. The maximum certificate was 4.7998% of weighted value RMS. The maximum dense-audited error was 3.1080%. All 64 compared calls completed without retry.

| RULER loss at offset 36 | Coarse K | Selected low K | Complete K | Unopened side lines | Extra V | Net warm difference |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Seed 25 | 535,040 B | 125,952 B | 674,816 B | 479 of 1,463 | 15,616 B | +1,792 B |
| Seed 26 | 534,656 B | 126,976 B | 674,304 B | 470 of 1,462 | 17,152 B | +4,480 B |

The two calls saved 13,824 and 12,672 B on keys before value selection. Their unresolved scalar mass widths increased the selected V bills beyond those savings. A native position-zero calculation shows why precision in large lanes matters. RoPE is the identity at position zero. A BF16 lane with k=129 and q=128 has a key interval [128,131] when two low mantissa bits are omitted. The resulting endpoint weight ratio is exp(384/√128), about 5.5×10¹⁴. Protecting that pair removes the quantization contribution to the score uncertainty. At later positions the reader chooses endpoints according to each native coefficient sign and preserves enclosure through the rounded products and rounded sum. The group uses the common exact V in every occurrence of a class, so its regional contribution is enclosed by the scalar mass interval and the exact value or its paid norm.

The one-time transcode pays its prefix-source read and writes the complete selected format, including both V choices and norm fields. Stage publication adds 455,808 B over the eight sources. The first cold calls together cost 116,224 B more and win on three sources. One transcode plus all eight warm invocations per source saves on every source. Construction uses exact pre-RoPE dictionary words from the native joint store. Regeneration with absolute positions supplies exact post-RoPE words. A separate native post-RoPE K audit read would add the same 512 B per sealed row to both arms. The model prices the 128-B storage boundary on fixed sealed prefixes.

The forced development retry drops the initially computed result after its first V purchase. It charges 126,336 B for the unread low-bit pages and 103,936 B for the exact-mask V read. The checked output has the exact-control digest.

Using the same key purchases with the centered value certificate reduced both RULER losses and won all fourth-panel comparisons. The composed reader then won all 64 calls on the frozen fifth panel. [Centered certificate, combined results and reproduction](../centered-regions/README.md) · [Independent codec and replay audit](review/README.md)

## Reproduction

The source checkout, pinned captures and physical stores are recorded in the freeze and in both ledgers. Use Python 3.12.10, NumPy 2.5.5 and zlib 1.2.12. Set PYTHONPATH to resolve the pinned NumPy if needed. The wrapper replays the two partitions and the forced retry into a new directory and compares their deterministic ledgers and summaries.

```sh
rtk proxy bash "$PACKET/reproduce.sh" "$REPO" "$PYTHON" "$DEV_CAPTURES" "$DEV_STORES" \
  "$FOURTH_CAPTURES" "$FOURTH_STORES" "$FOURTH_STORE_RECEIPT" "$OUT"
```

The development replay uses `--layout 2:0 2:16 3:24 4:24 4:32 --control-layout 1:0 3:0 4:0 --budgets .0025 .005 .01`. The two outcomes are audited by `hybrid_development.py` and `summarize_fourth.py`. Exported mass arrays are keyed by method, offset and endpoint. The export is optional and leaves the call receipts unchanged.
