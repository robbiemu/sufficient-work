# Late ReKV shortlist benchmark

The selector receives a resident compact mixed-state image and a bounded shortlist. One CUDA block chooses at most two page transitions and emits a padded action tape. The fixed arm stages the same bytes and emits a predetermined list. The benchmark times this decision alone. It leaves exact operand reads and output acceptance to the reader. The centered Q case uses the whole-page gain rule with the same input and output staging interface.

## Decision

For split K8/V4, let `z,n,a,b,e,d` be the compact mass, numerator, remaining numerator and mass bounds, arithmetic allowance, and weight allowance for each head. Let `V,U` be the value scale and row cap. The solver evaluates the compact pressure from these quantities.

```text
q = n/z
y = BF16(RN32(q))
c = ||q-y||/V
t = ||y|| + .05 V
r = (a + t b + (e + 2^-28 d)(U+t))/V - (.05-c) z
```

A key action removes `A + t B` and uses the initial snapped proxy's signed mass prediction `delta`. A closed page's K-only action also removes `C-C_snap`. A V-only action removes `C` for a closed page or the replacement coefficient for an already exact-key page. The replacement comes from the exact-key prefix when present, and from the snapped forecast otherwise. A closed page's joint action removes `A+tB+C`. Finishing an already exact-value page removes `A+tB`. Add `(.05-c) delta` to the normalized numerator gain of each exact K action.

For each legal set `S` of zero, one, or two transitions on distinct pages, take the largest projected excess across the six heads.

```text
(r - sum(gain[S])) / (z + sum(delta[S]))
```

This is the projected normalized pressure minus .05 when the BF16 rounding residual, output norm, and arithmetic allowance are held at the current values. Reject a set with nonpositive projected mass or nonfinite excess. Prefer a set whose six predicted pressures meet the target, then the lowest operand price, then the lowest peak excess. If no set predicts passage, minimize peak excess and then operand price. The final tie uses tape order. The empty set is eligible. If every projection is invalid, the CUDA implementation emits the fixed list.

The centered case stages the shared anchor and the six initial masses in the existing image padding. It uses `distance = ||y-anchor||` and gets current directional pressure `p` by replacing `t b` with `distance b` in the compact risk. The numerical allowance still uses `||y||+.05 V`. The Q ranking uses the following deficit and gain.

```text
deficit_h = (p_h - .05) z_h / z0_h
gain_h(page) = (A_h + B_h distance_h) / (V z0_h)
```

The centered search only admits a joint K/V read for a closed page. Its one/two-page set search uses the same lexicographic order. It represents one bounded shortlist decision from the Q arithmetic. The full Q LP, reserve and broad rerank are outside the benchmark.

All of these are ordinary floating-point forecasts. In particular, the FP64 build sums the squared norms in warps and approximates the directed issue calculation, including omission of its tiny absolute allowances. The FP32 build takes a reciprocal of each represented mass, uses FP32 reductions and divides, and compares excess multiplied by the common positive `V`. Positive scaling preserves the mathematical order and threshold. The FP32 implementation can change an ordering near a tie or threshold and loses precision or range on extreme inputs. Every emitted batch still needs the directed issuance check.

## Inputs and physical staging

Each CUDA arm addresses the same payload. Each starts by copying the input words to volatile shared staging. Warm device graphs reuse one resident query on one stream. Reported event times divide the graph interval by its kernel count.

| Operand | Bytes per decision |
|---|---:|
| Compact image, including padding | 4,096 |
| Candidate records | 128 per page |
| Value scale and cap | 16 |
| Device replacement C | 48 per candidate with a recorded exact-key measurement |
| Output action tape | 12 per candidate, with unused rows padded |

The image contains six interleaved FP32 mass and 128-coordinate numerator rows, then four six-head FP64 vectors. The split record has six 64-bit trios of compact `A,B,C`, six FP32 snapped C and six signed FP32 mass predictions, page and state, replacement-observation index, and fixed-copy triples. Centered records use the high 32 bits of both binary64 A and B for each of the six heads. The centered case retains the benchmark's 128-byte records, even though its two-coefficient tape fits in less space.

An ordinary fixed reader can omit the full compact and coefficient staging when it does not need it for another purpose. The byte bill counts the addressed payload in this equal-staging experiment.

## Reproduce

Run from this directory. Python alone checks the synthetic fixtures and exports their expected output. CUDA 13 with native GB10 SM 12.1 builds the two independent timing binaries.

```bash
rtk proxy python3 -B live_terminal.py cpu.json
rtk proxy python3 -B export_controls.py controls.bin
rtk proxy /usr/local/cuda-13.0/bin/nvcc -std=c++17 -O3 --fmad=false -arch=sm_121 live_terminal.cu time_native.cu -o time_native
rtk proxy ./time_native controls.bin 20 128 > gpu-native.jsonl
rtk proxy /usr/local/cuda-13.0/bin/nvcc -std=c++17 -O3 --fmad=false -arch=sm_121 live_terminal_fast.cu time_native.cu -o time_native_fast
rtk proxy ./time_native_fast controls.bin 20 128 > gpu-fast.jsonl
```

The independent CPU reference reconstructs the actual packed bytes and evaluates the projected quotient directly for each legal set. The fixtures exercise price before headroom, different limiting heads, signed or invalid mass forecasts, exact BF16 and midpoint rounding, identical tapes with different observed C, stable ties, twelve pages, and different centered anchor distances. The native runner verifies bitwise action-tape equality with the fixture export for each arm before and after event timing.

To time the same selector on the permitted public captures, build the shared library and use the original split replay's project source tree with SciPy, Torch CUDA and Triton available to Python.

```bash
rtk proxy /usr/local/cuda-13.0/bin/nvcc -std=c++17 -O3 --fmad=false -arch=sm_121 -shared -Xcompiler=-fPIC live_terminal.cu -o live_terminal.so
rtk proxy python -B public_capture.py PROJECT INPUTS public-gpu.json --library ./live_terminal.so
```

The public adapter pins each of the four previously used inputs by SHA-256. It computes its initial-only split plan and reserves the final one or two exact actions. The rest of the plan provides the shared prefix. GPU kernels from the earlier split replay reconstruct the live compact mass and numerator from the actual BF16 K/V, with the audit auxiliary bounds staged from the independent directed CPU path. The compact payload and exact-key measurements are checked against that path. The CUDA kernel then writes the action proposal, and a separate directed CPU reader tests the outcomes of both proposals. That test and exact K/V processing are untimed. No checked output is issued here.

The local CPU replay found three rows with a terminal proposal. The live selector swapped K-only and joint reads on the same two pages for PG19 layer 27 and kept the same reads as fixed in two RULER rows. Both proposals passed the directed next-batch check at identical operand traffic in the three rows. PG19 layer 0 passed the initial check. The three late pools stage 5,136 input bytes and 96 output bytes per arm. None includes a staged replacement-C record, which the synthetic pair exercises separately.


## GB10 synthetic timing

All 14 controls matched the independent CPU action tape before and after timing in both builds. Each interval contains 128 same-input decision kernels. The reported median uses 20 paired fixed and live measurements.

| Synthetic pool | FP64 increment (µs) | FP32 increment (µs) |
|---|---:|---:|
| One split page | 15.665–15.783 | 1.882–1.937 |
| Two split pages | 15.989–16.550 | 2.234–2.301 |
| Two centered Q pages | 16.316–16.337 | 2.268–2.288 |
| Twelve split pages | 48.016 | 4.329 |

The absolute FP32 live medians ranged from 3.532 to 4.067 µs for the one/two-page fixtures. The twelve-page live median was 6.162 µs. These are same-input warmed graph measurements of the isolated decision on this device.


## Measured Spark results

On NVIDIA GB10, the native CUDA FP32 probe matched the independently produced action list on all 14 synthetic fixtures, before and after timing. Its paired device-event p95 premium over staged fixed selection was 1.89–2.31 µs with one or two candidates and 4.33 µs with twelve. The two directional fixtures were 2.28 and 2.30 µs. The FP64 probe used 15.68–16.56 µs for one or two and 48.04 µs for twelve. [FP32 receipt](gpu-fast.jsonl.gz) · [FP64 receipt](gpu-native.jsonl.gz)

Three of the four pinned public captures needed a late decision. The real GPU-replayed compact prefix fed both selector variants. The FP32 selector reproduced the FP64 action lists and all three directed post-batch checks passed. Each of the two arms read the same number of bytes in the next exact batch in each case. The FP32 paired device-event premium at p95 was 3.19–3.29 µs. These timings measure selection with the prefix already available and retain the directed CPU verifier for issuance. [FP32 public replay](public-fast.json) · [FP64 public replay](public-gpu.json)

## Follow-up selectors

The resident warp benchmark and the fused exact-delta checkpoint measure two access paths for late re-scoring. The warp benchmark also verifies a next-page choice that passes after the same already-paid prefix where the strongest matched initial-only forecast needs more work. [Warp shortlist](microqueue/README.md) · [Fused checkpoint](fused/README.md)

The [batch screen](batch/README.md) times the exhaustive shortlist policy with matched fixed-copy inputs and verifies all emitted orders against independent synthetic fixtures.
