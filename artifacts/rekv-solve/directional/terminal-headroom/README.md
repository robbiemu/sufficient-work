# Terminal selection headroom with joined fixed orders

The 128 reused expanded development groups all passed the original six-head directed guard. A fixed order can concatenate successive virtual waves into one wave because their choices depend only on initial data and the IDs already scheduled. It can then stop after the first passing prefix. This eliminates intermediate checkpoint transfers and intermediate checkpoint rounding. The replay grants the same within-wave checks to adaptive selection and grants fixed planning traffic for free.

| Development control | Modeled aggregate bytes |
| --- | ---: |
| Conditional best of 79 existing joined fixed orders | 1,130,849,952 |
| Add matched integer tail selection with 66 initial-only projections | 1,130,604,192 |
| Add 18 fixed BF16 rounding forecasts | 1,130,440,352 |
| Adaptive, 64 B candidate records and separate checkpoint | 1,130,495,648 |
| Adaptive, 16 B candidate records and separate checkpoint | 1,130,385,056 |
| Adaptive, 16 B candidate records and assumed resident mixed state | 1,129,956,512 |

The conditional fixed control chooses its order separately by workload, layer, and KV group in hindsight. The adaptive integer cover saved 40 raw whole-page reads against that control. Realistic checkpoint, candidate and command transfers consumed most of the headroom. The 16 B record stores six approximate gains and a page ID. A hypothetical resident fork keeps the mixed state and solver workspace live and replaces the 8 KiB checkpoint transfer with a 256 B forecast exchange. This sensitivity saves 0.0428% over fixed. [Bills and forecast conditions](summary.json)

An offline local search found up to 47 saved pages when its decisions and staging were free and its checkpoint remained charged. The search uses approximate screens over the tested initial pilots and candidate pools, then checks candidates surviving the screens with the original guard. Treat its result as empirical local headroom. The gate and order family were examined on the same development prompts. [Search and adaptive replay](headroom.py) · [Oracle](oracle.c)

## Reproduction

From the repo root, rebuild the pinned expanded development panel using the [capture recipes](../../README.md). The reader and the operand manifest are pinned by the replay. The optional C library runs the local oracle.

```sh
src=artifacts/rekv-solve/directional/terminal-headroom
rtk proxy cc -shared -O3 -ffp-contract=off -o "$out/oracle.dylib" "$src/oracle.c"
rtk proxy env VECLIB_MAXIMUM_THREADS=1 python3 -B "$src/headroom.py" "$expanded" \
  --oracle "$out/oracle.dylib" > "$out/development.jsonl"
rtk proxy python3 -B "$src/bills.py" "$out/development.jsonl"
rtk proxy python3 -B "$src/bills.py" "$src/development.jsonl.gz"
```
