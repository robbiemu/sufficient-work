# Growing exact layer-0 reuse

This replay grows the published exact layer-0 cache beyond its 2,048-class writer limit on native Qwen2.5-1.5B-Instruct histories. It uses six published greedy development archives, a fresh continuation of the PG-19 26239 development source, and new captures for the held-out PG-19 book 26493 and RULER seed 41. The holdout uses a different book and generator seed from the development runs. The RULER generator reuses its essay haystack. The plan selects the same complete exact codecs and line-accounting rule for all inputs. [Frozen plan](plan.md) · [Complete replay](evidence.json.gz)

## Exact storage and certificate

At 192 raw rows the writer seals 128 in order, keeping 64–191 rows in a circular native BF16 K/V tail between seals. Each sealed row uses a two-byte class ID. A class contains a four-byte token ID for the writer and the exact 1,024-byte projection pair for both KV groups. The pair consists of pre-RoPE K and unchanged V. The writer indexes a SHA-256 tag and compares the token and every BF16 word on a tag match. The fixed 16,384-slot table reserves 262,144 bytes and accepts at most 8,192 classes. The lower-capacity control reserves 65,536 bytes for 4,096 slots and admits 2,048 classes.

The raw spill marker 65,535 consumes the next archived post-RoPE K/V pair in a chronological spill stream. The writer adds a spill for a row that would otherwise need a new class beyond the cap. Existing classes can still hit at full capacity, and spills bypass the prototype cache. The writer charges the additional 512-byte key read from the tail and 1,024-byte pair write for each spill. Every later query pays 1,024 bytes per visible spill. There is no resize or table migration. [Writer and reader](growth_store.py)

The cache invariant holds after each append and seal. Before sealing, a row stores native K after rotation and native V. At a spill the writer copies that pair unchanged. For a class ID, full comparison ensures the stored pre-RoPE key and value equal the observed words. Applying the same position factors and BF16 product and sum rounding to that key regenerates the post-RoPE words. No sealed operation changes an earlier class, assignment or spill. The reader checks each new sealed page against the native cache twice, once from a whole-bank model and once using chronological LRU. It checks the raw tail at every observed forward and runs complete serialized scans at decode endpoints and after decode seals. Equality of ordered attention operands implies equality against the same chronological dense attention arithmetic, with zero output error. An additional FP64 attention comparison uses real archived Q at matching endpoints.

For `n` visible rows, `m` sealed rows, `s` spills, `D` prototypes and `M` misses in a cold-start 256-entry chronological LRU, the external scan bills are `128 + 2m + 1024(n - m + s + D)` for the cold whole-bank load and `128 + 2m + 1024(n - m + s + M)` for the bounded reader.

The 128-row seal keeps the ID stream line-aligned. A physical reader can keep the whole bank, or 256 KiB of prototype payload plus 16-bit LRU metadata. Both use a 2 MiB evaluator tile reservation. A bounded implementation additionally touches the cached 1,024-byte prototype for each compressed position. Each classified position reconstructs RoPE with 64 FP32 phase multiplications, 64 sines, 64 cosines, 512 BF16 products and 256 BF16 adds. The analytical schedule generates the factors in the tile and avoids external cache or scratch spills. The CPU audit allocates host arrays for full equality checks.

## Comparators and traffic

All rows in a decode invocation include both KV groups and the current append. The writer model charges 128-byte table probes and updates, table initialization, raw and pending ring writes, seal reads, prototype and token-book reads and writes, IDs, raw spill reads and writes, and published headers. The prefill writer column includes cold table construction. Append writer traffic includes all later rows, including three possible decode-time seals. Query traffic comprises external reads and starts with an empty prototype cache per invocation. Dense prefill attention, which was common to the captured trajectories, and attention arithmetic are outside the ledger. The receipt includes the actual hashes, aligned storage and fast-replay reservations for each arm.

The exact comparators physically round-trip lossless pages and retain the same raw tail. They include joint and split formats, each on pre-RoPE and post-RoPE K, and pick either literal pages or the smallest aligned option among literal, previous-row XOR, and same-token XOR. Literal modes can use raw BF16 or four byte orders and bit-plane orders compressed by zlib, with the transform serialized in the directory. The suite adds first-seal lossless packed post-RoPE K and deflated lossless packed post-RoPE K with literal V. Construction bills include seal input reads, raw appends and aligned data and directory writes. Scratch counters report modeled explicit candidate scans and predictor traffic. Encoder implementation internals and serving time are outside the replay. [Complete exact codecs](complete_exact.py)

The best fixed comparator is selected over all observed decode calls, and the warm oracle chooses the smallest exact read bill at each call. The optimistic lifetime floor grants the comparator free prefill storage and free exact encoding and metadata writes. It adds only the oracle query reads and the native raw append writes during decode. Comparisons against this floor still charge the dictionary's full prefill writer and all later writer traffic.

## Holdout and limits

Each held-out native history has 16,638 rows, 126 prefill seals and three decode seals. The larger table exceeds 2,048 classes by the snapshots at 6,976 rows on PG-19 and 10,304 on RULER. It matches the native BF16 operands across every checked page and raw tail. Each reader additionally matches 42,104,832 BF16 words per holdout in complete scans at the first and last decode invocations and the three decode seals.

| Modeled bytes for the 16,384-slot table | PG-19 26493 | RULER seed 41 |
| --- | ---: | ---: |
| Cold initialization | 262,144 | 262,144 |
| All prefill writer traffic, including initialization | 65,099,264 | 64,965,632 |
| Decode append and seal traffic, 385 forwards | 1,585,024 | 1,581,952 |
| Whole-bank reader, decode scans | 1,442,068,352 | 1,135,157,120 |
| Bounded reader, decode scans | 2,851,808,128 | 2,422,812,544 |
| Best complete exact comparator, lifetime | 3,375,294,336 | 3,331,559,552 |
| Bounded reader including writer, relative to best complete exact | 86.47% | 74.72% |
| Bounded reader including writer, relative to optimistic exact floor | 87.90% | 75.97% |
| Paired p95 bounded-minus-best warm exact bytes | −1,205,760 | −2,199,424 |
| Full backing reservation, including writer table and both rings | 4,224,128 | 3,422,336 |
| Bounded reader fast workspace | 2,367,872 | 2,366,336 |
| Whole-bank reader fast workspace | 5,692,416 | 4,893,696 |

There are 3,511 and 2,731 prototypes at the last seal. The 2,048-class control spills 2,132 and 945 rows. Those rows cost 2,183,168 and 967,680 bytes per final query and make the saved representation larger. Bypassing their prototypes reduces LRU misses on these histories. The capped arm's bounded lifetime costs are 83.49% and 73.12% of the best complete exact comparator, with about 17% and 8% more cold-table lifetime traffic than the respective larger-table reader. Extra dictionary classes reduce whole-bank traffic on these inputs while some rare classes evict reusable prototypes in the bounded reader.

On PG-19 26493 token 319 reuses class 15 at absolute positions 15 and 16,253. Head 0 coordinate 0 shares pre-RoPE key word `0x3fc8` and value word `0xbe0c`. The corresponding rotated words are `0x3cc0` and `0xbff5`. For token 323 at positions 12 and 16,296, the value at head 0 coordinate 21 changes from `0x374b` to `0x374a`. The writer seals these variants as classes 12 and 3499.

The 257-class cycle misses all 768 requests with the 256-entry LRU and uses 919,168 B vs. 917,504 B for a dense 896-row scan. Equality is unchanged. A separate two-class fixture retains two variants that differ by the sign of zero, spills the next new class, then reuses the earlier classes. Its first six IDs are `[0, 1, 65535, 0, 65535, 1]`. The small fixture points to the case exercised thousands of times by the capped native runs.

## Matched layer dispatch

Across nine histories the replay covers 1,539 single-token calls. Each table and reader combination matches 288,856,064 BF16 words at complete scan checkpoints, plus per-seal pages and per-forward raw tails. The larger bounded reader beats the best fixed complete exact lifetime in all nine. Its charged lifetime reaches 102.43% of the even cheaper optimistic floor on the archived 16K PG-19 history with 64 calls. The capped arm beats that floor in all nine, including 96.60% on the same 16K PG-19 history.

The six matched development traces join repeated-seal exact layer 0, published static selective coding at layer 13, and complete coded layer 27. The 30 matched calls per workload use the same native queries and count both KV groups. Layer 0 uses the dictionary only where its charged lifetime beats the optimistic complete exact floor. The larger-table gate uses the full exact layer-0 comparator on the 16K PG-19 case. The capped-table gate uses the dictionary in all six histories. The dispatch costs amortize the layer-0 writer over all 64 observed calls of each history and use warm costs at the other two layers. [Larger table dispatch](dispatch.json) · [Capped table dispatch](dispatch-capped.json)

| Matched three-layer p95, fraction of dense | PG-19 | RULER |
| --- | ---: | ---: |
| Complete coded scan at all three layers | 56.65% | 56.61% |
| Larger table gate and static layer 13, warm | 53.12% | 48.52% |
| Larger table gate and static layer 13, including layer-0 writer | 54.82% | 50.55% |
| Capped table gate and static layer 13, warm | 50.43% | 48.21% |
| Capped table gate and static layer 13, including layer-0 writer | 52.51% | 50.28% |

Both dispatch receipts also carry the shared-feature arm and matched paired p95. The joined result applies to captured development operands at layers 0, 13 and 27. The layer-13 and layer-27 construction costs and live decoder trajectories are outside this three-layer replay.

## Reproduce

Use the published baseline as the working directory. The local checkpoint combines the pinned configuration, tokenizer and model weights from the regular capture. Obtain the source tokens matching the pinned middle-panel manifest and archived native layer-0 tensors matching the published greedy manifest. The two native stages require Metal. The physical replay accepts the resulting NPZ files and runs on CPU. The published assets determine all asserted hashes.

```sh
repo=$PWD
packet=$repo/artifacts/kv-cache-reuse
growth=$packet/growing-layer0
work=/absolute/scratch
check=/absolute/checkpoint
tokens=/absolute/middle-tokens
archives=/absolute/greedy-bf16
python_bin=/absolute/python
pin=$repo/artifacts/rekv-engineering/panel/pins/middle-manifest.json

rtk proxy mkdir -p "$work/projected"
rtk proxy env PYTHONPATH="scripts${PYTHONPATH:+:$PYTHONPATH}" "$python_bin" -B \
  "$packet/generalization/capture.py" "$check" "$tokens" "$pin" "$work/fresh" \
  --prompt pg19-test-26239-16384 --prefill 16384 --chunk 384 --generated 385
rtk proxy env PYTHONPATH="scripts${PYTHONPATH:+:$PYTHONPATH}" "$python_bin" -B \
  "$packet/generalization/capture.py" "$check" "$tokens" "$pin" "$work/holdout" \
  --prompt pg19-test-26493-16384 --prompt ruler-niah_multikey_1-seed-41-16384 \
  --prefill 16253 --chunk 384 --generated 385
rtk proxy env PYTHONPATH="scripts${PYTHONPATH:+:$PYTHONPATH}" "$python_bin" -B \
  "$packet/layer0/generate.py" "$packet/greedy-manifest.json" "$archives" "$check" "$work/projected"

imports="scripts:$packet/layer0:$packet/generalization:artifacts/kv-key-discovery:artifacts/kv-bridge:artifacts/kv-lazy-tree:artifacts/kv-summary-sprint"
rtk proxy env PYTHONPATH="$imports${PYTHONPATH:+:$PYTHONPATH}" VECLIB_MAXIMUM_THREADS=1 \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$python_bin" -B "$growth/replay.py" \
  "$archives" "$work/projected" "$work/fresh" "$work/replayed.json.gz" --holdout "$work/holdout"
rtk proxy "$python_bin" -B "$growth/dispatch.py" "$work/replayed.json.gz" "$work/dispatch.json"
rtk proxy "$python_bin" -B "$growth/dispatch.py" "$work/replayed.json.gz" "$work/dispatch-capped.json" --table capped
rtk proxy cmp "$growth/evidence.json.gz" "$work/replayed.json.gz"
rtk proxy cmp "$growth/dispatch.json" "$work/dispatch.json"
rtk proxy cmp "$growth/dispatch-capped.json" "$work/dispatch-capped.json"
```

To replay independent CPU subsets, give `replay.py` one or more `--only` names using the `archive:`, `fresh:` or `holdout:` prefix. Combine same-revision subsets with `combine_evidence.py`. The receipt compares NumPy, Python and zlib versions explicitly. Use the pinned namespace's `numpy==2.5.5`, `mlx==0.32.5` and Python 3.12.10 to compare receipts byte for byte. Captures ran on Apple M3 Max. [Independent review and regression](independent-review/README.md)

## Scope within K

The exact certificate applies to the stated layout, absolute positions and BF16 arithmetic, including native same-token variants. It bounds output error when raw K/V copies have been replaced by the serialized representation and accounts for the representation and reader. Every chronological assignment remains visible and the reader reconstructs every logical key. The result supplies a control for the paid selective readers. It leaves whole-region omission, ordinary missed-mass certification and Li's sublinear candidate-generation question open.
