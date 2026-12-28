# Capturing Qwen2.5 one layer at a time

The [larger-model protocol](larger.md) keeps the [worker safeguards](plan.md#resource-limits) and the [original prompt rule](capture.py). Run [stream_capture.py](stream_capture.py) through [run.sh](run.sh) and [one_cpu16.sh](one_cpu16.sh) under the [new limit](memory.md) and [fixed-input admission rule](fixed-inputs.md) in the private staging directory. Stage the files listed in `SCRIPTS` alongside it. Both tokenizers must match the same digest. The 0.5B files remain under `$INPUT/checkpoint`, the [pinned 7B files](qwen7.json) under `inputs/qwen7`, and the MMLU validation file under `inputs`.

## Replay

The commands below give the Python arguments to the wrapper. Use a new log name and a bounded timeout within the remaining allowance on each invocation. These are the accepted-run commands for fresh slots in a private staging directory. The 8 GiB capture remains a failed overlap control. The [archived revisions](inputs.py) reconstruct its program bytes. For an independent run, copy only the diagnostic evidence listed below before admission.

```sh
taskset -c 6 python -B scripts/stream_capture.py qwen prior 94 --check-prior
taskset -c 6 python -B scripts/stream_capture.py qwen7 prior 8
taskset -c 6 python -B scripts/stream_capture.py qwen7 prior 9
taskset -c 6 python -B scripts/stream_capture.py qwen7 refresh 8
taskset -c 6 python -B scripts/stream_capture.py qwen7 refresh 9
taskset -c 6 python -B scripts/admission.py
```

For the historical comparison [admission.py](admission.py) also needs the files `qwen-prior-92.json`, `qwen-prior-93.json`, `qwen7-prior-3.json`, `diagnostic-{6,7}.json` and `differences{23,43,63,73}.json` in `receipts/`. The original ordinary 0.5B captures are produced separately. These comparisons require exact matches to specific CPU arithmetic and library versions. A different backend may fail even at the same model revision.

To exercise recovery, add `--stop-after 1` to the first command and then repeat the original command with `--resume`. The stop count is absolute. After an interruption, retain the same attempt and add `--resume`. Only a complete job writes the final receipt. Existing final receipts cannot be replaced. A guard veto or a timeout can leave a partial job. Account for it before deciding whether the remaining time permits a restart.

The 7B job looks for a successful 96-digest 0.5B prior replay in `receipts` under the same script digests, library versions and model and masking source digests. This checks the layer ordering, hooked inputs, BF16 rounding and prompt selection on 0.5B. No full in-memory 7B comparison is implied. The four [local file tests](test_stream.py) run with `python3 -B -m unittest -v test_stream` from this directory and require only the standard library.

## What the forward computes

Each start verifies the pinned files by SHA-256, then checks [safetensors offsets](https://github.com/safetensors/safetensors#format), BF16 shapes and the shard map. A layer can cross a shard boundary. The loader reads only requested embedding rows and copies the parameters of one decoder block through an 8 MiB buffer into contiguous FP32 tensors. For 7B the block parameters occupy 932,231,168 bytes. The 64 × 64 × 3,584 FP32 hidden tensor occupies 58,720,256 bytes. These component sizes exclude runtime and temporary storage. Use the receipt for observed peak resident memory.

The forward uses Transformers 5.14.1's [Qwen2DecoderLayer and rotary embedding](https://github.com/huggingface/transformers/blob/v5.14.1/src/transformers/models/qwen2/modeling_qwen2.py#L245-L377) and [causal mask](https://github.com/huggingface/transformers/blob/v5.14.1/src/transformers/masking_utils.py#L797-L867). Both checkpoints use full attention, fixed RoPE and the same positions 0–63. With no cache, no supplied padding mask and a fixed batch shape, all 16 batches can reuse the same mask and rotations. The script checks every entry of the causal mask. Right padding uses token 151643. Later padded positions cannot affect the last answer cue. Each layer processes all batches of four in order. Only projection inputs at the cue are rounded to BF16 for storage. Each batch checks equality at the three attention inputs and at the two expansion inputs. The final normalization and vocabulary head occur after all requested inputs and are omitted.

## Handoff and accounting

In `inputs/.MODEL-COHORT-ATTEMPT.stream/`, two private slots alternate. Each stores the FP32 hidden tensor and accumulated banks. After writing the inactive slot, the program rereads all arrays, checks shapes and SHA-256 digests, then atomically advances a checksummed pointer. The next layer uses the reread state. A restart checks the pointer, job identity, input pins and contents before continuing. A failed check stops the job. The slots, interrupted temporary files and final NPZ stay private.

The final archive `inputs/MODEL-COHORT-ATTEMPT.npz` contains just the banks. For 7B expect 112 banks and 106,430,464 payload bytes per population. The corresponding `receipts/MODEL-COHORT-ATTEMPT.json` includes hashes and aggregate metadata. `ns` sums the process setup, verification, prompts, model setup and reads, forward, checkpoint I/O, recovery when used, and final write and readback. `segments` records committed prefixes and the finishing invocation. The previous segment can end just before a pointer update. The full wrapper logs cover startup, receipt publication, all uncommitted work, and attempts that finished no layer. Count every wrapper invocation once for actual elapsed time. Keep that total separate from the component sum.
