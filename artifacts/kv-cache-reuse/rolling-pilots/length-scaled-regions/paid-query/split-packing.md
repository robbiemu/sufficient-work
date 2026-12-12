# An equally packed matched-split control

The published primary 16K p95 margins of 62,848 B on PG-19, 72,832 B on RULER and 74,880 B on the nested history compare the packed candidate with the original split layout. The split reader also buys its entire two-bit first pass. Its first strings use the original key coordinates and its own BF16 page extrema. The candidate uses a calibrated projection and a different bit allocation. These streams can compress by different amounts on the same keys. [Original measurements](short.md) · [Archived split reader](../dyadic/split_control.py)

The new control applies the same packet format and codec policy separately to the original split bytes. It is executable on the public fixtures. **The packed-versus-packed result on the archived native histories remains open.** The separate captures require their original Metal NPZ files, and the nested capture requires its original CUDA NPZ. The repository holds authenticated manifests, query receipts and candidate packet digests. Those objects do not contain the split first strings. [Native input instructions](../dyadic/reproduce.md#native-operands-and-exact-score-checks)

## The four arms

| Design | Original layout | Packed layout |
| --- | --- | --- |
| Candidate | Public short reader below 16,384 visible rows, deferred regional reader thereafter | Short candidate companion below 16,384, then the same regional reader |
| Matched split | Original page extrema and two-bit strings at every length | Split companion throughout the history, including 32K and 64K where split continues to scan its entire first pass |

All four arms use the same BF16 keys, queries and values, reached thresholds and completed marks on each call. The candidate pays the actual 128 B lines of its forward random source. Both split arms inherit the matched-grid control's free tape and reached thresholds. The split comparison therefore measures serving the same statistical decisions under these grants. The full primary native driver checks both original-layout prices against the archived per-call data and both previously published fused and unfused history totals. Two further short seed schedules can run separately. [Four-arm replay](split_pack_walk.py)

## Wire and accounting

A split base page contains 512 B of BF16 minimum/maximum words and 4,096 B of two-bit row strings. There are 128 rows, each with 128 original-coordinate symbols. On publication, the builder stages the new complete source pages once. It compresses the concatenated extrema with a fresh level-9 zlib stream. For a whole number of 512-row groups it tries the candidate's 512-lane rANS implementation on the actual split strings with fixed width two. The payload transmits its four 16-bit frequencies, 512 states and renormalization words. If the body is at least as large as the raw strings, or the segment ends partway through a lane group, it uses the raw strings. [Split codec](split_packed.py) · [Shared rANS implementation](packed.py)

Each segment has a 16 B little-endian header giving its page count, metadata size, string payload size and coding mode. It ends at the next 128 B boundary. A separately padded 128 B directory gives total pages, segment count and stream size. The reader walks one contiguous stream using those in-band fields, reconstructs every original base byte into fresh query-local staging, and passes the staged base to the existing split reader. Its backing view exposes the original rank page directory, checkpoint directory, third and fourth planes, and rank records. The sparse reader and dense completion both use that same view. The native suffix and the selected value rows keep their original charges.

If the original split base is \(B=4{,}608m/128\) bytes at a seal of \(m\) rows, and the directory plus all aligned packets is \(P\) bytes, its query price changes by \(P-B\). Both the sparse attempt and the completed path buy that extent exactly once per call. The remaining fallback charge still includes every newly acquired rank, third-plane, directory and value line, while preserving the already acquired fourth-plane lines. The replay compares the original and packed logical decision masks, exact/value row IDs, higher-plane/rank line identities and fallback increments. It reconstructs all reached FP32 estimates and recomputes their gate decisions from the charged rows, the common norm and the granted grid/marks. Dense exits reconstruct all original key words from this backing before running the same certified completion.

Both original writers remain fully resident and paid. At each split publication the independent builder buys one existing rank-offset-directory line to check the source seal, the prior companion directory if present, and precisely the new original base pages. It writes the aligned immutable segment and the directory. The sum of these reads and writes is added once in both fused and unfused accounting. Resident overhead is the final directory plus all packets. Between nested windows it processes every intervening 128-row seal. This retains every split companion segment even above 16K. The query model allows local staging for the duration of one call. Tables, decoded buffers and arithmetic incur work and local memory traffic. The reported metric counts backing transfers, with no measured latency or hardware scratch-bandwidth result.

## Generated BF16 factorial

`check_split_packed.py` fixes seed 20261212 and uses an identity projection with two first-stage bits per coordinate for the generated candidate. The first two histories use different key distributions, five queries and three seals. The 16K fixture places two bounding rows in each page and samples the other key coordinates close to zero. It queries the exact native seal sizes 15,872, 16,000, 16,128 and 16,256. The fourth history reuses the two-coordinate grid-exhaustion construction. All four arms start from the same inputs in each history. [Executable fixture](check_split_packed.py) · [Per-call bytes, inputs, packet hashes and lifecycle](evidence/split-packing-fixture.json) · [Exhaustion construction](review/short/README.md#two-boundaries)

| Synthetic history | Calls | Dense exits | Candidate original, B | Candidate packed, B | Split original, B | Split packed, B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Concentrated keys | 5 | 0 | 4,616,192 | 4,604,544 | 4,129,024 | 4,182,144 |
| Uniform keys | 5 | 0 | 4,616,192 | 4,621,440 | 3,459,328 | 3,529,344 |
| Generated 16K | 4 | 0 | 47,758,208 | 47,540,352 | 44,330,880 | 44,058,496 |
| Grid exhaustion | 1 | 1 | 315,776 | 324,864 | 152,320 | 161,152 |

These are fused **whole-history** bytes including both writers, all query sources charged to each arm and one shared norm line per call. With five uniform-key calls, packing reduces split query traffic by 18,816 B in total. Publishing its companion costs 88,832 B, so the whole history costs 70,016 B more. In the generated 16K history, the cold base occupies 571,392 B and its actual packed read is 283,264 B. Each one-page append chooses raw strings. Over the four calls the split query saves 1,154,816 B, and its companion costs 882,432 B to publish. The net observed saving is 272,384 B. At the dense exit the two layouts buy the same additional 36,864 B to complete the sparse split attempt. These fixture results measure their specified synthetic inputs.

## What would change the native comparison

If split saves a constant \(d\) bytes per query on a native window, its marginal p95 falls by exactly \(d\). Thus the three primary 16K p95s tie the packed candidate at uniform split reductions of 62,848 B, 72,832 B and 74,880 B respectively. With varying seal sizes, each row instead uses the actual \(B-P\) from its own seal before the 365th ordered price is selected. Each complete lifecycle also pays the new builder once per seal. The generated 16K history shows why measuring the actual streams matters. Its 288,128–289,280 B reductions cannot be transferred to the native keys.

Run from the repository root with assertion-enabled Python and NumPy. The deposited fixture used CPython 3.12.16, NumPy 2.3.5 and zlib 1.3.2. The checker prints both zlib version labels and verifies the payloads and receipts. The native comparison additionally checks the deposit's original packet/source prices. Follow the [pinned native environment](reproduce.md#native-replay) for the archived compressor and numerical environment.

```sh
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B "$P/check_split_packed.py"
```

With the original captures installed, the following command writes six complete separate histories, their aggregate, and the carried nested trajectory. `RAW` contains the six case folders with `layer_17.npz` and the matching `manifest.json`. `NEST` contains `nested.npz` and `nested.json`. The loader pins the canonical nested manifest as well as its archive and array hashes. Each primary history records a per-call four-arm ledger, window p95s, complete fallback costs, writers, resident sizes and both lifecycle models. Redraws are recorded outside the primary totals. For a shorter live check, append `--case pg19-16384 --offsets 0 127 255 383`. An offset subset omits lifecycle totals.

```sh
python3 -B "$P/split_pack_walk.py" "$RAW" "$OUT" --nested "$NEST" --redraws
```
