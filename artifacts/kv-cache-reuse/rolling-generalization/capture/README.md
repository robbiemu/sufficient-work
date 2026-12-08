# Native long-context operands

The panel uses the original BF16 weights. Every measured query consumes the previous raw-logit argmax, from one full causal prefill through 384 single-token forwards. Every layer retains the actual post-projection attention operands, including post-RoPE queries and keys wherever the model enables rotation. SmolLM3 skips RoPE on layers 3, 7 and every fourth zero-based layer thereafter. Qwen3 applies its learned query and key RMS normalizations before RoPE. All three models use full causal attention with a head dimension of 128.

| Model | Revision | Layers | Q/KV heads | Configured maximum positions |
| --- | --- | ---: | ---: | ---: |
| Qwen2.5-1.5B-Instruct | 989aa7980e4cf806f80c7fef2b1adb7bc71aa306 | 28 | 12/2 | 32,768 |
| Qwen3-0.6B | c1899de289a04d12100db370d81485cdf75e47ca | 28 | 16/8 | 40,960 |
| SmolLM3-3B | a07cc9a04f16550a088caea529712d1d335b0ac1 | 36 | 16/4 | 65,536 |

Keep each checkpoint’s original theta and rotary mask at every context. The nominal 64K Qwen trajectories extrapolate past the checkpoint configurations. SmolLM3 provides in-range 64K evidence. The Qwen3 model card advertises 32,768 tokens. [Qwen2.5 configuration](https://huggingface.co/Qwen/Qwen2.5-1.5B-Instruct/blob/989aa7980e4cf806f80c7fef2b1adb7bc71aa306/config.json) · [Qwen3 configuration](https://huggingface.co/Qwen/Qwen3-0.6B/blob/c1899de289a04d12100db370d81485cdf75e47ca/config.json) · [Qwen3 model card](https://huggingface.co/Qwen/Qwen3-0.6B/blob/c1899de289a04d12100db370d81485cdf75e47ca/README.md) · [SmolLM3 configuration](https://huggingface.co/HuggingFaceTB/SmolLM3-3B/blob/a07cc9a04f16550a088caea529712d1d335b0ac1/config.json)

## Frozen sources and steps

Each model receives independently tokenized prefixes from the same English texts. At nominal 16,384, 32,768 and 65,536 the PG-19 books are 45313, 55871 and 37702. The RULER niah_multikey_1 seeds are 191, 192 and 193. Generate a common upstream RULER source of nominal floor(9N/8) tokens with the Qwen2.5 tokenizer. Each panel prefill takes the first N−448 source IDs without BOS, padding or chat formatting. This freezes an essay-and-needles continuation workload. The trailing retrieval question lies past the captured prefix. PG-19 source objects, RULER source-file hashes, essay inputs, full token counts and each per-model prefix hash appear in inputs/manifest.json. [PG-19](https://github.com/google-deepmind/pg19) · [RULER generator](https://github.com/NVIDIA/RULER/tree/c3f5e3b4f87f97e048793bb510a3a6b19a46bf3a) · [Essay corpus](https://github.com/gkamradt/LLMTest_NeedleInAHaystack/tree/78774ab3e2ce64051713ca784d521ac4df5ac64e)

For every case the first query position is N−448 and the last is N−65, using zero-based absolute positions. At query position p the reader sees rows 0 through p, inclusive. The final visible row count is N−64. With a 64-row protected tail, the 128-row sealed prefix grows at offsets 127, 255 and 383. The first query builds the initial sealed prefix. The complete decode has 380 other warm calls.

Generation uses the full logits without sampling, penalties or suppression. For each checkpoint the manifest records all occurrences of its official generation stop IDs. A returned stop token still enters the fixed-length stress trajectory. The pre-EOS count excludes its position and every later forward. Qwen uses stop IDs 151645 and 151643. SmolLM3 uses 128012.

## Reproduction

Set REPO to sufficient-work at 000a9124, ROOT to a scratch directory and ASSETS to the extracted public-source directories. Use Python 3.12.10, MLX and mlx-metal 0.32.5, NumPy 2.5.5 and Tokenizers 0.23.3 on Apple M3 Max Metal. The source preparation used Transformers 5.24.1, PyTorch 2.15.0, NLTK 3.9.1, Wonderwords 2.2.0, PyYAML 6.0.4 and Tenacity 9.1.2. The capture machine ran macOS 27.2.1.

1. For each model, download config.json, tokenizer.json, tokenizer_config.json, generation_config.json, every safetensors weight shard and any safetensors index from its pinned Hugging Face revision into ROOT/models/{qwen2,qwen3,smollm3}. Save the pinned Hugging Face model tree endpoint with expand=true as upstream-files.json in the same folder. The endpoint path is /api/models/{model}/tree/{revision}?expand=true. Run pin_models.py to compare Git blob or LFS identities and calculate SHA-256 for every file.
2. Download the official PG-19 bucket list with prefix=test/ and fields=items(name,size,generation,md5Hash) to ROOT/pg19_index.json. Fetch the three books from the generation-specific URLs in the frozen manifest into ROOT/inputs. Extract the pinned RULER and essay repositories to ASSETS/RULER-c3f5e3b4f87f97e048793bb510a3a6b19a46bf3a and ASSETS/needle-in-a-haystack-78774ab3e2ce64051713ca784d521ac4df5ac64e. Put NLTK’s punkt_tab English tables under ASSETS/nltk_data/tokenizers/punkt_tab/english. The repository’s original source preparation helper compares every generator and punkt file plus the concatenated essay hash before use.
3. Prepare the exact input IDs. The resulting manifest SHA-256 is 74c457777c26492e5906a158be5b51b9ed68047c57404a681e1823efbe17c45e. The public reconstruction starts from the named upstream sources. A local research copy of the 18 prefill arrays has SHA-256 6c887232856a3b877340e55c01684c551b97f541e2af35e6dc5129ed5bf24ab9.
4. Run the native captures and verify the manifests. A present per-history manifest indicates that all of its layer files have been written. Each archive contains little-endian uint16 BF16 q[384,H,128], k[N−64,G,128], v[N−64,G,128] and little-endian int64 query_positions[384]. The final verifier checks the entire hash chain and re-reads all arrays and positions.

```sh
python pin_models.py "$ROOT"
python prepare_inputs.py "$ROOT" "$REPO" "$ASSETS"
for dataset in pg19 ruler
do
  for model in qwen2 qwen3 smollm3
  do
    python capture_native.py "$ROOT" "$model/$dataset-16384" "$model/$dataset-32768" "$model/$dataset-65536"
  done
done
python verify_captures.py "$ROOT"
```

Researchers sharing the local capture scratch can replay from its prefill IDs with `python unpack_prefills.py inputs/manifest.json frozen-prefills.npz "$ROOT"`. This verifies the local archive, every reconstructed token array, and every reconstructed NPY file digest.

### Stage a verified recapture

Run this step on a fresh capture before reproducing the committed ledgers, independent numerical audits, or projection freeze. Set PACKET to the current checkout's `artifacts/kv-cache-reuse/rolling-generalization` directory, ROOT to the capture root from the previous step, and STAGED to a separate scratch path that does not exist yet. Use the pinned Python and NumPy environment.

```sh
rtk proxy "$PYTHON" -B "$PACKET/capture/stage_recapture.py" "$ROOT" "$STAGED"
```

The stager compares each regenerated manifest with the published manifest. The two run-local fields excluded from identity are `elapsed_seconds` and `mlx_peak_active_bytes`. It checks the pinned input manifest and prefill, generated and full token IDs, model and source identities, complete layer inventory, query positions, archive digests, and exact Q/K/V hashes. The model pin files provide the checkpoint identities. After verification, the staged cases carry the published manifest bytes used by the frozen readers. The full regenerated manifests, including the new timing and memory observations, are kept under `$STAGED/regenerated-manifests`. [Published case manifests](../capture-manifests/raw/) · [Staging code](stage_recapture.py)

The default stages all 18 histories. For a smaller replay, repeat `--case` with each required case ID, such as `smollm3-pg19-32768`. Each selected history requires all its layer archives. On a filesystem that supports copy-on-write clones the stage can share disk blocks with the original files. Otherwise it needs space for independent copies. [CPU replay](../reproduction.md#cpu-only-replay) · [Independent audit](../audit/README.md#reproduction) · [Projection replay](../../rolling-pilots/projection/README.md#replay)

The staging regression uses a synthetic capture. Timing and memory changes pass. A one-word operand change fails both with its original manifest and with newly computed local digests.

```sh
rtk proxy "$PYTHON" -B "$PACKET/capture/test_stage_recapture.py"
```

### Native forward checks

The full Qwen2.5 implementation witness replays the 16K PG-19 trajectory using the earlier repository code. It compares every generated ID and every complete operand array at 28 layers. The short forwards compare the three native implementations with the official Hugging Face Transformers architectures using CPU eager BF16 attention on the same fixed sentence.

```sh
python verify_qwen_trajectory.py "$ROOT" "$REPO" pg19-16384
python check_forward.py "$ROOT" "$REPO" anchor
python check_forward.py "$ROOT" "$REPO" hf
python check_forward.py "$ROOT" "$REPO" mlx
python check_forward.py "$ROOT" "$REPO" compare
python check_long_positions.py "$ROOT" --workload pg19
python check_long_positions.py "$ROOT" --workload ruler
python describe_generation.py "$ROOT"
```

The long-position check passes selected production token IDs with their original absolute positions through each official first attention layer. It compares the resulting Q/K/V operands at the first decode call and both sides of each growing seal. The token diagnostic reports each history’s first stop position, number of distinct generated IDs and longest exactly periodic generation suffix with period at most 128.
