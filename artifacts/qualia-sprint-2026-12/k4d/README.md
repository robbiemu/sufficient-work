# K4d replay and measurement evidence

The [synthetic pilot record](../../../records/c98fe94b-80e8-484b-b3b9-e330a943f007.md) and [public comparison record](../../../records/8234ad26-e9ad-4237-ba34-ba885a3300d7.md) identify the exact contributions. The receipts keep source and operand digests, numerical results, and measured samples in round order. The L4 baseline CSV is a transcription of rounded per-query summaries. The synthetic CUDA and public A100 JSON files retain the individual samples of the later treatments. The Metal JSON retains its pooled summaries.

| Evidence | Contents |
| --- | --- |
| [L4 baseline](l4-dense-baseline.csv) | Warm dense CUDA-event quantiles and normalized errors for 96 synthetic heads |
| [Synthetic CUDA](synthetic-cuda.json) | Original hybrid pilot, frozen search, paired guards, and A100 device controls |
| [Public A100](public-a100.json) | Frozen input provenance, resident and complete timings, six-head audits, named byte ledgers, and append identities |
| [Metal](metal-summary.json) | Fixed and tuned INT8 proposal timings, matched Metal controls, and modeled byte totals |
| [Original replay source](replay-source.zip) | Capture, reference, comparison, and candidate sources staged for the cited experiments |

Input and software identifiers describe only the public source assets, synthetic fixtures, GPU type, and versions relevant to replay. Public workload operands can be regenerated from the pinned source and checkpoint. The receipt carries hashes of the original timing and audit files and binds the reduced audit to its measured sample digests. A fresh operand reconstruction is needed for an independent audit of the public output vectors. No device-memory counter receipt was available during these runs.

## Verify the receipts

From the repository root, run the standard-library check. The script recomputes medians and nearest-rank p95 from saved samples, checks the locked L4 selection, verifies all saved public per-head bounds associated with return and proposal digests, checks paired append agreement, and checks the two 16K anchors and four ladder input pins.

```sh
evidence=artifacts/qualia-sprint-2026-12/k4d
python3 "$evidence/verify_receipts.py"
```

Expect 514 checked timing series and ladder dense p95 values 0.766, 0.789, 0.792, 0.816 ms in the printed order. The corresponding fused p95 values are 1.518, 1.585, 1.489, 2.166 ms. Interpolating the 30th and 31st ordered values produces the different display values used in some earlier local summaries.

NumPy is required to regenerate the two synthetic PCG64 fixtures, check their BF16 hashes, and independently enclose the original exact-key, raw-value attention result. The second command below compares the saved BF16 return words for all 547 synthetic timed calls from the L4 search and paired-guard treatments. It evaluates the directed reference once for each fixed group and checks all six directed upper bounds for every distinct saved return.

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 scripts/kv_cert_reference.py
python3 "$evidence/verify_receipts.py" --directed-synthetic
python3 scripts/replay_kv_proved_scalar100.py self-check
ledger_out=$(mktemp -d)
python3 scripts/replay_kv_proved_scalar100.py publish \
  artifacts/kv_decoder_proved_scalar100_groups_16k.jsonl.gz "$ledger_out/k4d-checked-ledger.json"
```

The final command checks the materialized public 7,168-group ledger. The separate 44% cache-line projection is documented in its [original record](../../../records/7697b28c-157f-4341-beeb-c184a265bbe7.md).

## Replay the synthetic source

Unpack the sealed source into scratch and regenerate the fixtures with the agent's generator. Importing the module only to invoke `fixtures()` leaves its application reporting hook unused. The measured GPU runs used Python 3.12.15, NumPy 2.5.5, and PyTorch 2.11.0+cu128. The scratch CPU replay used Python 3.12.10, NumPy 2.5.5, and PyTorch 2.15.0.

```sh
k4d_root=$(mktemp -d)
unzip -q "$evidence/replay-source.zip" -d "$k4d_root"
PYTHONPATH="$k4d_root/k4d-agent:$PWD/scripts" python3 -c \
  'import k4d_smoke; k4d_smoke.fixtures(); k4d_smoke.cpu_fixed_int8_smoke()'
candidate="$k4d_root/gpu-sprint/k4d/candidate"
python3 "$candidate/run_autoresearch.py" --root "$k4d_root" --public-root "$PWD" \
  --device cpu --output "$k4d_root/search-cpu.json"
```

The CPU replay uses a math SDPA control. It executes the frozen search and error checks and can select a different arm. The local replay selected packed FP32, while the recorded L4 calibration selected packed Flash BF16. The measured L4 search, guard comparison, and original dense baseline used these commands from the public checkout pinned at `a11ed6000781f682c49ba25e4d9e5c063c42db6f`, with the source unpacked into that checkout and the same single-thread environment.

```sh
candidate=gpu-sprint/k4d/candidate
timeout 300s python3 k4d-agent/k4d_smoke.py gpu-baseline --warmup 30 --repeats 100
timeout --signal=TERM --kill-after=15s 1200s python3 -u -X faulthandler \
  "$candidate/run_autoresearch.py" --device cuda --output l4-search.json
timeout --signal=TERM --kill-after=10s 600s python3 -u -X faulthandler \
  "$candidate/run_fast_certificate.py" --device cuda --gpu L4 --output l4-paired.json
```

## Reconstruct the public comparison

The original A100 capture used the pinned Qwen2.5-1.5B-Instruct checkpoint `989aa7980e4cf806f80c7fef2b1adb7bc71aa306`, Transformers 4.57.6, PyTorch 2.11.0+cu128, CUDA 12.8 and Triton 3.6.0. The public [16K input manifest](../../kv_decoder_trace_manifest_16k.json) and [ladder input manifest](../../kv_decoder_context_ladder_manifest.json) give the source pins. The source archive's `prepare_public_inputs.py` prepares the public 16K token inputs and checkpoint. Its prompt environment used NumPy 2.5.5, Transformers 5.24.1, tokenizers 0.23.3, NLTK 3.9.1, wonderwords 2.2.0, PyYAML 6.0.4, and tenacity 9.1.2. Use a separate Transformers 4.57.6 environment for the captures. The original public launch used `run_public_capture.py --mode cuda`, followed by the same command with `--mode audit` on CPU. The earlier winning tiled proposal used `replay_tiled_public.py --mode cuda` against those sealed operands and its CPU `--mode audit` after timing.

For a fresh reconstruction of the four later cells, use the same public pin as the CUDA runs and unpack the replay source there. The public inputs belong under `gpu-sprint/k4d/public-inputs`. The context ladder preparation regenerates each recorded token hash twice from those public assets. Apply the included selective loader patch into a fresh directory. Preserve the patched module as the one imported by the ladder replay.

```sh
k4d=gpu-sprint/k4d
public="$k4d/public-inputs"
ladder="$k4d/length-crossover"
scratch=$(mktemp -d)
patch -o "$scratch/reconstruct.py" "$ladder/reconstruct.py" < "$ladder/selective.patch"
python3 -B -u "$ladder/reconstruct.py" prepare --checkpoint "$public/checkpoint" \
  --sources "$public/sources" --output "$scratch/tokens"
export PYTHONPATH="$scratch:$PWD/$k4d/candidate"
python3 -B -u "$scratch/reconstruct.py" capture --checkpoint "$public/checkpoint" \
  --anchors "$public" --tokens "$scratch/tokens" --output "$scratch/operands"
python3 -B -u "$ladder/replay.py" --mode preflight --traces "$scratch/tokens" \
  --linux-operands "$scratch/operands" --output "$scratch/preflight.json"
python3 -B -u "$ladder/replay.py" --mode cuda --traces "$scratch/tokens" \
  --linux-operands "$scratch/operands" --preflight "$scratch/preflight.json" --output "$scratch/timing.json"
python3 -B -u "$ladder/replay.py" --mode audit --traces "$scratch/tokens" \
  --linux-operands "$scratch/operands" --timing "$scratch/timing.json" --output "$scratch/audit.json"
```

The recorded capture worker used accelerator-local scratch for the pinned Transformers runtime as well. The original launcher had a 420-second cap for capture through GPU timing and a separate 180-second CPU audit cap. The capture gate requires one matching GPU, the two previous 16K Linux anchors, and two exactly repeated new captures per cell. The earlier direct-return retry on the 16K anchors applied the included `cuda-device-index.patch` to a separate source copy. The ladder runner sets the indexed device itself. The recorded performance values belong to the original runs with audited inputs and fixed timing scopes.

## Earlier 16K public comparisons

The first packed Flash INT8 control materialized a BF16 value matrix and was slower than dense Flash on resident proposal time. The 16-magnitude fast guard refused every layer-0 call because keys reached 264, and routed those calls through the original interval guard. Layer 27 accepted without that fallback. All 384 timed returns and the saved prefill outputs passed the directed audit. The next fused Triton proposal decoded INT8 values inside the tile and merged its partial softmax reductions. The layer-0 coded calls again needed the original host guard in that narrow-domain treatment. Independent audits of proposals and returns covered all six heads, with a maximum normalized upper error of 0.007349. [Initial capture and tiled receipts](public-a100.json)

| Input and layer | Dense resident proposal p50/p95 | Tiled INT8 resident proposal p50/p95 | Dense complete p50/p95 | Tiled certified complete p50/p95 |
| --- | ---: | ---: | ---: | ---: |
| PG-19, 0 | 55.1/57.1 µs | 36.6/40.7 µs | 0.654/0.766 ms | 39.34/43.29 ms |
| PG-19, 27 | 54.0/57.1 µs | 34.6/39.7 µs | 0.593/0.703 ms | 10.85/12.68 ms |
| RULER, 0 | 69.4/71.4 µs | 34.1/37.6 µs | 0.654/0.735 ms | 37.83/41.80 ms |
| RULER, 27 | 69.4/71.4 µs | 34.6/36.6 µs | 0.630/0.900 ms | 11.03/19.17 ms |

The wider FP64 center bounded BF16 query and key magnitudes by 512 through 32,768 rows and used a checked score radius of $2^{-20}$. This accepted every timed layer-0 call. Its materialized device center reduced p95 from 15.932 to 3.827 ms on PG-19 and from 12.564 to 3.778 ms on RULER against the same tiled proposal and wider host center. The matching dense p95 was 0.864 and 0.817 ms. The device path reread exact keys and materialized FP64 values and scores. Forming FP64 moments inside each tile then replaced those large intermediate buffers, reducing separately paired p95 from 4.013 to 2.616 ms on PG-19 and from 3.823 to 2.624 ms on RULER. Both tile-local timings include certificate, transport and append. [Widened and tile-local samples](public-a100.json)

A separate layer-0 transport comparison combined 6,192 bytes of moments and 1,536 bytes of returned proposal into one 7,728-byte blocking transfer. It preserved the actual outputs, arithmetic bounds and append state. All 64 paired calls were faster, with p95 going from 2.123 to 1.500 ms and from 1.946 to 1.516 ms. On held-out layer 27, the packed p95 dropped from 2.536 to 1.787 ms and from 2.513 to 1.857 ms. Evaluating the outward squared-residual predicate on device then reduced the accepted return to six FP64 values, 48 bytes, and paired layer-0 p95 from 1.742 to 1.568 ms on PG-19 and from 1.867 to 1.569 ms on RULER. Dense p95 in a separate same-allocation launch was 0.767 and 0.752 ms. A live one-head refusal copied the 48-byte result, took the 7,728-byte retry, and reproduced the original midpoint repair and append behavior. The BF16 midpoint-gap control preserved the prefix. [Transport, predicate and fallback receipts](public-a100.json)

The paired-head certificate shared key, code and scale loads between adjacent query heads. Source execution on CPU matched the reference FP64 partials bitwise, and the A100 audit confirmed the same BF16 returns and committed rows. Logical common operand requests halved from 38,152,008 to 19,076,004 bytes on PG-19 and from 37,837,728 to 18,918,864 on RULER. The compiled local kernel used 220 registers per thread versus 72 sealed, with zero reported spills in both. Whole-step p95 improved from 1.906 to 1.797 ms on PG-19 and increased from 1.590 to 1.647 ms on RULER. The paired arm ran faster on 20 and 10 of 32 pairs. Same-run dense p95 was 0.856 and 0.768 ms. [Paired-head receipt](public-a100.json)

A first launch used an unspecified CUDA device index and stopped before timing. The indexed retry completed and passed the independent output and append audit. At the original 16K anchors the paired fused p95 was 3.710 ms on PG-19 and 4.054 ms on RULER, against sealed 3.520 and 4.824 ms and dense 1.590 and 1.810 ms. [Direct-return timings and controls](public-a100.json)

## CPU check on the original Metal ladder

The sealed source also passed the CPU mirror on the four original Metal layer archives. This replay checked all 72 arm/head combinations and the exact append from the archived BF16 inputs. The largest fused upper error was 0.005799. Use the independent Metal archives supplied by the public ladder capture procedure as `K4D_METAL_LADDER`. This exercises the CPU arithmetic and controls on the original Metal words.

```sh
PYTHONPATH="$k4d_root/gpu-sprint/k4d/candidate:$PWD/scripts" python3 -B -u \
  "$k4d_root/gpu-sprint/k4d/length-crossover/replay.py" --mode preflight \
  --root "$k4d_root" --public-root "$PWD" --traces "$K4D_METAL_LADDER" \
  --output "$k4d_root/metal-words-cpu.json"
```
