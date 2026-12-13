# Independent review of the equally packed split control

**Verdict — reproduced on the generated histories. The native packed-versus-packed ranking remains unmeasured.** I reproduced every saved field on the 15 generated calls. Applying the same codec policy to the matched split's own first pass reduced its fused 16K fixture total from 44,330,880 B to 44,058,496 B. Its uniform-key fixture instead cost 70,016 B more to serve and publish. These results support the partial comparator repair in result `408e11ab-7f49-4e41-9231-f887385228c1`. The original native 16K margins still compare the packed candidate with the original split layout. [Control and scope](../../split-packing.md) · [Deposited evidence](../../evidence/split-packing-fixture.json)

## Wire, access and decisions

The archived producer writes 512 bytes of BF16 extrema followed by 4,096 bytes of original-coordinate two-bit strings per 128-row page. I traced these bytes from the split writer into the companion builder. Both builders use fresh level-9 zlib for metadata and the shared 512-lane rANS policy for eligible first strings. Each selects raw strings on a partial lane group or when coding fails to shorten the body. On a separate four-page seal and one-page append, I parsed the 128-byte directory and both 16-byte headers, decoded the rANS payload with an independent scalar decoder, checked the raw append and padding, and recovered all 23,040 source bytes. I then removed the original base from the writer. The packed reader reconstructed all 704 visible keys on a forced dense completion, including the native suffix, and retained 2,688 bytes of already acquired fourth-plane lines. [Archived split writer and reader](../../../../split-prefix/paid.py) · [Split companion](../../split_packed.py) · [Independent checks](split_check.py)

For each stock call, both split layouts received the same reached thresholds and completed marks. The original and staged split paths agreed on hit and heavy masks, first-entry stages, addressed key and value rows, higher-plane lines, and fallback increments. The replay regenerated each reached FP32 trial from covered rows, reran its gate with the shared norm, compared the words and gate decisions, and reproduced the final four-head output. The 15 calls reached 76 head trials. The exhaustion fixture exercised 20 failed trials and then bought 36,864 B in additional keys and values on both split layouts. A separate 192-row example exercised 15 trials with different stopping stages across heads, `[2, 3, 3, 3]`. Both candidate layouts consumed the complete, same forward source in that example. [Four-arm replay](../../split_pack_walk.py) · [Mixed-stop input](../short/witness.py)

## Query and publication bytes

I independently rounded each packet, reconstructed the amount of published data visible at each seal, and charged its directory once per call. For each new publication I charged the original sealed pages, one source-directory line, a prior companion directory when present, the new segment and the replacement directory. Final resident overhead equalled all segments plus one directory. Both the fused and unfused history totals agreed with these charges.

| Generated history | Calls | Split query bytes saved | Additional split writer bytes | Fused split original, B | Fused split packed, B |
| --- | ---: | ---: | ---: | ---: | ---: |
| Concentrated | 5 | 32,896 | 86,016 | 4,129,024 | 4,182,144 |
| Uniform | 5 | 18,816 | 88,832 | 3,459,328 | 3,529,344 |
| 16K | 4 | 1,154,816 | 882,432 | 44,330,880 | 44,058,496 |
| Exhaustion | 1 | 256 | 9,088 | 152,320 | 161,152 |

At the generated 16K cold seal the split reader substitutes 283,264 B of directory and packets for 571,392 B of original pages. Reductions at the four calls were 288,128, 288,512, 288,896 and 289,280 B. Publication reduces the whole-history saving to 272,384 B. A separate generated walk crossed 16,383, 16,384 and 16,832 visible rows with the paid forward source. The candidate dispatched to its regional reader at 16,384 and retained one short companion segment. The split reader bought all five accumulated segments after every intervening seal had been published.

## Native evidence and assumptions

The native driver authenticates each of the six Metal layer archives and its matching deposited manifest. The nested CUDA path also pins the deposited manifest and validates the archive, arrays and window prefixes. All six substitute Metal archives failed authentication in my check, as did a different nested manifest and a substitute CUDA archive under the authentic manifest. On the primary path, the driver compares completed marks, candidate output, forward wire, both candidate-layout prices and the original split price against archived inputs or receipts. Its full-run checks also compare both fused and unfused totals and resident sizes for the previously reported candidate and split layouts. These checks require the seven original archives, which were absent from this checkout. [Input authentication](../../../dyadic/inputs.py) · [Nested loader and writer accounting](../../../dyadic/lifecycle.py)

From the archived per-call receipts I independently selected the 365th ordered price on each 384-call 16K panel. The original split p95 exceeded the packed candidate's by 62,848 B on PG-19, 72,832 B on RULER and 74,880 B on the nested panel. A constant split query reduction of the corresponding size would tie that panel. An actual native answer requires the packet sizes for the native original-coordinate streams and the order statistic after adjusting each call. The 288,128–289,280 B generated range supplies no native estimate. The accounting allows fresh query-local staging, charges candidate random-source lines, grants split the common tape and reached thresholds, and measures backing bytes. Latency and local decode bandwidth remain outside the measurement. [Original native receipts](../../evidence/layout.json) · [Reproduction requirements](../../split-packing.md#what-would-change-the-native-comparison)

## Frozen inputs and reproduction

I used assertion-enabled CPython 3.12.16 on Linux x86-64, NumPy 2.3.5 and zlib 1.3.2 at build time and runtime. The five review inputs were frozen over base commit `270138c483359d419b4f6c293ce26c0d62b91a5b`. The independent checker has SHA-256 `4ced0a7b5963b80857a37f1cd7a908ab056f61353d849cb62d603c52e971ef0a`.

| File relative to `paid-query/` | SHA-256 |
| --- | --- |
| `split_packed.py` | `7ca88da2ef15af82eef27539339fed955a4680113a41964bf229366e520ec3f9` |
| `split_pack_walk.py` | `8ff1c79299ba32dbafb21d507064c95e29cebcedb7061e46d9cedfebe8635d63` |
| `check_split_packed.py` | `45e694f1c4d728d8cb03e524e101402465b793e13bc7511c557862639307f3b9` |
| `split-packing.md` | `ad3679d469d6e5ad58eb6383eb8723fdeb8be8d99a840ba144a4ecb65fb3a5cf` |
| `evidence/split-packing-fixture.json` | `af4f798cb804ae12ada230bd339721c4347245b884733676b0ba09e190269bea` |

Run from the checkout root.

```sh
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B "$P/check_split_packed.py"
python3 -B "$P/review/revision/split_check.py"
```
