# Independent review of growing layer-0 reuse

Reviewed baseline commit ca646452ef26f22fd6d5a2d1b9fb48aa347ff288 and corrected evidence SHA-256 1e6708c27347474469e53a966999a63d347d1a796439397e1d10cca57db1a515. The audited model uses 128-byte external lines, both KV groups, a cold-start 256-entry prototype LRU, and all modeled writer traffic. [Evidence](../evidence.json.gz)

## Operands and traffic

An independent byte-keyed dictionary, list-based LRU, ring, and split-rounding RoPE reconstruction matched the native BF16 words and every writer and scan field tested across nine histories. The audit checked the complete ordered operands at checkpoints, each sealed page, and the raw tail at every observed forward. Each table and reader matched 288,856,064 BF16 words at complete checkpoints. Archived chronological FP64 outputs matched byte for byte at the checked points with native Q.

Both held-out prompts crossed seals at 16,320, 16,448, and 16,576 visible rows. The raw tail fell from 191 to 64 rows at each seal. PG-19 token 319 shares a prototype at positions 15 and 16,253 and reconstructs different rotated keys at those positions. At cap, later rows can still reuse an admitted prototype. The 257-class cyclic case misses all 768 class accesses and costs 1,664 external bytes more than the corresponding dense scan.

| Check | PG-19 book 26493 | RULER seed 41 |
| --- | ---: | ---: |
| Final prototypes, larger table | 3,511 | 2,731 |
| Final raw spill rows, capped table | 2,132 | 945 |
| Best tested complete exact lifetime, bytes | 3,375,294,336 | 3,331,559,552 |
| Optimistic complete exact floor, bytes | 3,320,399,616 | 3,276,759,808 |
| Larger bounded reader with writer, fraction of best exact | 86.47% | 74.72% |
| Capped bounded reader with writer, fraction of best exact | 83.49% | 73.12% |

The independent codec audit unpacks all ten comparators on each held-out prefix. It covers joint and split literal or mixed layouts, plus both packed key formats. The lifetime floor uses the cheapest tested scan per query and adds the native raw decode append, giving the comparator free prefill storage and encoding. The bound is zero error for identical chronological attention arithmetic. The external traffic is modeled.

## Holdout and dispatch scope

PG-19 book 26493 has zero shared 512-token prefill windows with the archived PG-19 development prefills. RULER seed 41 uses a distinct generated prompt with overlapping haystack text. Of its 15,742 prefill windows of 512 tokens, 13,796 occur in the RULER development prefills, including 12,746 in the 16K seed-40 prefill. The RULER check is a held-out seed test.

Both dispatch receipts join 60 matched development calls from the same pinned archive manifest. The larger-table gate uses the complete exact layer-0 format on archived 16K PG-19, whose dictionary lifetime is 102.43% of the floor. The capped gate uses the dictionary in all six traces, including that history at 96.60% of the floor. This gate uses recorded lifetimes and the dispatch amortizes the layer-0 writer. The source receipts supply the layer-13 and layer-27 error claims. The joined totals charge construction only at layer 0. [Larger dispatch](../dispatch.json) · [Capped dispatch](../dispatch-capped.json)

The reader visits every chronological ID and reconstructs every logical key. Exact replacement of stored BF16 pairs certifies the output for this representation. K's bound for omitting logical pages and the sublinear missed-mass step remain open. [K settlement criterion](../../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md)

## Reproduction

Run at the pinned baseline checkout with the captures described in the parent artifact. Use Python 3.12.10, NumPy 2.5.5 and zlib 1.2.12 for the byte-identical receipt. The commands below use CPU once the pinned captures are available. [Input preparation](../README.md#reproduce)

```sh
growth=/path/to/growing-layer0
review="$growth/independent-review"
captures=/path/to/captures
archives=/path/to/greedy-bf16
middle_tokens=/path/to/middle-tokens
python_bin=/path/to/python
scratch=/path/to/scratch
packet=artifacts/kv-cache-reuse
imports="scripts:$packet/layer0:$packet/generalization:artifacts/kv-key-discovery:artifacts/kv-bridge:artifacts/kv-lazy-tree:artifacts/kv-summary-sprint"

(cd "$growth" && rtk proxy shasum -a 256 -c SHA256SUMS)
(cd "$review" && rtk proxy shasum -a 256 -c SHA256SUMS)
export PYTHONPATH="$imports"
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

for check in independent_reader independent_codecs independent_dispatch; do
  rtk proxy "$python_bin" -B "$review/$check.py" \
    "$growth" "$captures" "$archives" "$middle_tokens"
done
rtk proxy env PYTHONPATH="$growth:$PYTHONPATH" "$python_bin" -B \
  "$review/review_example_fix.py" "$growth/replay.py"
rtk proxy "$python_bin" -B "$growth/replay.py" "$archives" \
  "$captures/archived-projections" "$captures/fresh" "$scratch/replayed-review.json.gz" \
  --holdout "$captures/holdout" \
  --only archive:pg19-test-26239-16384 \
  --only holdout:pg19-test-26493-16384 \
  --only holdout:ruler-niah_multikey_1-seed-41-16384
rtk proxy "$python_bin" -B "$review/verify_replay.py" \
  "$growth/evidence.json.gz" "$scratch/replayed-review.json.gz"
```

The example extractor regression covers same-token rows that both spill, admitted rows with identical rotated keys, and a genuine reuse with a changed rotated key word. Both readers recover the exact words in each case. The corrected extractor records a changed coordinate only for the genuine reuse.

