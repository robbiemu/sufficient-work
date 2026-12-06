# Batched re-scoring on the fourth holdout

The reader runs the live batch selector in layer 0, KV group 0. It stores up to sixteen candidates in 128 bytes and reserves the final eight positions of the initial plan. After the shared exact prefix, the actual mixed pressure chooses one order for the remaining short list. The certificate can stop after any already fetched page. The other three layer/group profiles use fixed plans. The layout, eight-page reservation, and decision rule were frozen before the fourth replay. [Freeze](../batch-freeze.json) · [Reader](../batched.py)

The stronger fixed controls optimize a full terminal permutation using the initially forecast BF16 rounding distribution. For each candidate subset, estimate the probability of passing under independent per-head cut priors. A subset dynamic program chooses a permutation maximizing the sum of prefix pass probabilities. These probabilities choose proposals. The directed guard decides every real return in both arms. The control portfolio also includes the original 147 fixed forecasts and the virtual version of the same batch procedure. [Fixed forecasts](../risk_fixed.py) · [Subset recurrence](../risk.c)

## Results

The fourth panel contains 256 groups from four new PG-19 books and four RULER seeds, with zero dense completions. Every group passed the 5% all-head cap. The batched reader beat packed dense on every group. P95 was 90.89% of packed dense with equal staged commands, 64-query prefill amortization and append.

| Fixed comparison | Pooled adaptive saving |
| --- | ---: |
| Same aperture, resident commands on both sides | 87,552 B |
| Same aperture, equal command staging | 91,648 B |
| Same aperture, all fixed commands free | −21,504 B |
| Fixed can also choose a different initial exact suffix, equal staging | −1,188,864 B |
| Same aperture with 16 KiB state spills | −694,784 B |

Under equal staging the active layer/group saves bytes on both workloads. After adding the three inactive profiles, PG-19 saves 92,672 B and RULER costs 1,024 B more than the conditional fixed portfolio. The file-backed replay charges every named BF16 page and its coefficient lines. The exact-stage state, initial planner and scratch assumptions are in the [resident guard guide](../README.md). On Spark, the exhaustive implementation reproduced the synthetic choices and cost 85 µs to 1.9 ms per timed selection. [Byte ledger](summary.json) · [Device screen](../../../spark/live-selection/batch/README.md)

At one PG-19 query the live order uses 180 exact pages, including 173 shared prefix pages. The matched virtual order uses 183. The best pooled fixed forecast for that workload uses 182. The live output's independently enclosed normalized error is 0.0022672. In a RULER example the live order also beats its virtual counterpart, while the strongest fixed forecast matches its 146 raw pages. [PG-19 witness](causal-pg19.jsonl) · [RULER witness](causal-ruler.jsonl)

## Reproduce the panel

The first eligible PG-19 test books in lexicographic listing order are 10146, 10321, 10356 and 10762. The pinned RULER generator uses seeds 24–27 and the same public essay corpus as the earlier panels. Complete prompts and token hashes are disjoint across panels. Each capture stores 64 query positions at layers 0 and 27. The replay uses offsets 0, 9, 18, 27, 36, 45, 54 and 63 for both groups. An independent capture reproduced all 26 files and all 48 Q, K and V operand digests. Its full active-profile comparison reproduced the primary ledger byte for byte. [Capture check](capture-check.json) [Source rule and hashes](sources/receipt.json) · [Token pin](pins/prepared.json) · [Capture pin](pins/manifest.json)

Run from the checkout root. Set `$sources` to a directory with the pinned PG-19 books under `pg19/`, the recorded `test_files.txt`, and `receipt.json`. Set `$assets` to the pinned RULER, essay and NLTK directories specified in the [context ladder](../../../../kv_decoder_context_ladder_manifest.json). Use the pinned Qwen checkpoint and tokenizer from the capture manifest. The [prepare requirements](requirements-prepare.txt) match Python 3.9.6. Capture uses Python 3.12.10, MLX 0.32.5 and NumPy 2.5.5. The Python executables can use separate environments.

```sh
src=artifacts/rekv-solve/directional/resident
panel="$src/fourth"
prepare_sha=20eaa96c418ce5f7c24e5c63d49bce40e5d75b28d68f8403a01723caed299bd8
sha=179d3a343e9f87df880fc42d6b4def6e76204daee4578a58174f7d0a3f6c8694
rtk proxy "$prepare_python" -B "$panel/sources.py" --repo "$PWD" --sources "$sources" \
  --tokenizer "$checkpoint"
rtk proxy "$prepare_python" -B "$panel/panel.py" prepare --repo "$PWD" --sources "$sources" \
  --assets "$assets" --checkpoint "$checkpoint" --output "$out/tokens"
rtk proxy "$capture_python" -B "$panel/panel.py" capture --repo "$PWD" --checkpoint "$checkpoint" \
  --tokens "$out/tokens" --prepared-sha "$prepare_sha" --output "$out/fourth"
rtk proxy "$prepare_python" -B "$panel/panel.py" verify --output "$out/fourth"
rtk proxy python3 -B "$src/prices.py" "$out/fourth" --manifest "$sha" > "$out/prices.jsonl"
rtk proxy cc -O3 -dynamiclib -ffp-contract=off "$src/risk.c" -o "$out/risk.dylib"
rtk proxy env REKV_RISK_LIB="$out/risk.dylib" python3 -B "$src/replay_dispatch.py" \
  "$out/fourth" --manifest "$sha" --prices "$out/prices.jsonl" --profile 0/0 \
  --freeze batch-freeze.json --batch-orders --exact-files --reuse-moments
rtk proxy python3 -B "$src/report_access.py" "$panel"/checked-?-?.jsonl.gz "$panel"/checked-??-?.jsonl.gz \
  --freeze batch-freeze.json --dense "$panel/exact-dense.jsonl.gz" \
  --alternate "$panel"/checked-?-?-[0-9]*.jsonl.gz "$panel"/checked-??-?-[0-9]*.jsonl.gz
```

Use `--alt 83,16,0` and `--alt 83,64,0` for the extra 0/0 runs. For the remaining profiles use the commands in the [first file-backed replay](../README.md) with this capture and the new dense receipt. Independently checked references use `--audit --batch-orders --exact-files --profile 0/0 --freeze batch-freeze.json`. GNU or Clang Linux builds the fixed-control helper with `cc -O3 -shared -fPIC -ffp-contract=off risk.c -lm`.
