---
schema: 1
id: fff5f23e-5e89-4ecb-8af8-b551ecac3ab9
kind: result
title: "Six parity bits and a smaller directory bring direct lattice coordinates to 80.14 bytes per row"
question: 729285c2-9c37-4383-9298-8cc3f481be4c
at: '2026-12-01T02:17:23Z'
by:
- id: robbiemu
  roles: [proposed testing the lattice representation and its serving costs]
- id: OpenAI Codex
  roles: [derived the fixed-width bound, implemented three wire ablations, replayed all streams]
ai_use: used
tools:
- kind: model
  provider: OpenAI
  name: GPT-6
  client: Codex
  version: null
  roles: [design, implementation, computational audit]
  contribution: Measured six parity constraints, spare header bits and physical directories independently with calibrated and uniform certificates.
  check: Compared every decoded stream with its pinned digest and every calibrated decision identity with both key layouts.
- kind: software
  name: C++ and GMP
  version: Apple Clang 21.0.0 and GMP 6.3.0
  contribution: Encoded and checked chronological lattice records and ran the six-head reductions.
- kind: software
  name: Python and NumPy
  version: Python 3.13.3 and NumPy 2.4.6
  contribution: Replayed the pinned streams and measured file reads and CPU time.
outcome: computation
artifacts:
- path: scripts/kv_lattice_residue_reader.hpp
  sha256: 4e5cc801561bb90e7f360d85eaca23302c96c297811a9e21ac5582c13e7fda54
- path: scripts/kv_lattice_residue_compact.cpp
  sha256: 70ea1f4a2aa12bc1b35e3e72e7f2d13a793e788bfc22598988fc5fd7d5bb4daf
- path: scripts/kv_lattice_residue_compact.py
  sha256: ffb39e9381371f34d6f2bc173b770f1953d8228e736b5181fd9860104d782cbc
- path: scripts/replay_kv_lattice_residue_compact.py
  sha256: 6ecf48bc1d3c5970d09751a27616867e3f9a71ff22a17e6ef65028e23067b723
- path: scripts/benchmark_kv_lattice_residue_compact.py
  sha256: 593c0dbe8916f43015602a26c149a623f945c483a0174994552df5775dbd0a70
- path: scripts/compare_kv_lattice_residue_calibrated.py
  sha256: df5d15b7af8965c25728e17a885a9fdf868f0788be1f11843b81fcea27925902
- path: artifacts/kv_decoder_lattice_residue_compact_16k.json
  sha256: 6bfd2f12a08c5dfe0e0a09cf9ca663f6cf891bab40258eec931b950887f399d8
- path: artifacts/kv_decoder_lattice_residue_compact_benchmark_16k.json
  sha256: b91813a87fda09cf543864f165ffd29f0d3c4c56cb317d023ece0fcdde11951a
- path: artifacts/kv_decoder_lattice_residue_compact_groups_16k.csv.gz
  sha256: e42865e3c32ae16869477ad62c8feca14205af50e9e59a45c9b573347a67c720
- path: artifacts/kv_decoder_lattice_residue_compact_streams_16k.csv.gz
  sha256: c7e34624ab96a8de65b9b51574bdf7f8604340b33d441dd32de145ecab40ab9c
- path: artifacts/kv_decoder_lattice_residue_compact_symbols_16k.json.gz
  sha256: 541d693c50c095f820c6f70ece76953b4384ee7dbc36def7e0aa53ad7ef7e5a3
- path: artifacts/kv_decoder_lattice_residue_calibrated_16k.json
  sha256: 3f526b5c1387cfe20417f055d1d6624cf870f6335ead56dc573febadc3d17c83
---

**Six parity bits, four previously unused header bits and a packed row-length directory bring the direct coordinate format to 80.143 tight bytes per row.** It uses 80.624 bytes with 128-byte record alignment. The adaptive cap-88 encoder represented all 29,179,808 archived rows directly. Its four-stream median six-head reduction took 7.86 ms, compared with 5.91 ms for the original direct layout, 176.7 ms for the canonical enumerative rank and 1.70 ms for dense BF16. [Full census](../artifacts/kv_decoder_lattice_residue_compact_16k.json) · [Matched timings](../artifacts/kv_decoder_lattice_residue_compact_benchmark_16k.json)

## Six constrained coordinates

In each of the five Leech blocks the integer coordinates $t_i$ satisfy $\sum_i t_i \equiv o \pmod 2$, where $o$ is the stored Leech coset. In the E8 block the corresponding sum is even. For the last coordinate of each block, write its unsigned zigzag symbol as $z$. Transmit $z'=(z\mathbin{\&}1)+2\lfloor z/4\rfloor$, which is the zigzag of $\lfloor t/2\rfloor$. The removed bit is bit 1 of $z$. The reader reconstructs it from the required final parity and bit 0 of $z$, which is the sign. The last symbol's Rice remainder has $k-1$ bits, including zero for $k=1$. The six coset bits and the five Golay information words are unchanged. [Wire encoder](../scripts/kv_lattice_residue_compact.cpp) · [Checked coordinate decoder](../scripts/kv_lattice_residue_reader.hpp)

A second switch places the first four Rice bits into the earlier row header's four unused positions. The two high radius-selector bits retain their meaning. A third switch replaces 128 length bytes with a minimum length, a bit width and 128 packed differences. A reserved all-ones difference denotes a canonical escape when a record needs it. The directory includes the six Rice parameters and seven 16-row checkpoints. Its sealed size is $18+16b$ bytes. The open record reserves a 146-byte directory and uses fixed $k=2$. The chosen adaptive parameters minimize Rice bits under the original rule at the instant row 128 seals the record. Earlier queries use the then-open tail. [Append implementation and prefix prices](../scripts/kv_lattice_residue_compact.py)

For fixed $k=2$ the original sharp width bound is 698 Rice bits before rounding. Each stripped final symbol saves exactly one bit. Placing four more bits in the header gives $11+\lceil(698-6-4)/8\rceil=97$ bytes. The shell-3,000 extremizer for the original 99-byte bound also attains 97 bytes here. For any registered $k\in\{1,2,3,4\}$, the product-norm cutoff gives $\sum_i z_i\le\sqrt{32\cdot3018\,(120/2+8)}/2<1282$. Each original symbol takes at most $5+z_i/2$ Rice bits. The stripped symbol with $k=1$ can tie the original length in the largest case, and for larger $k$ it saves a bit. Every variant therefore fits in at most 171 direct bytes. A fixed-$k=2$ wire with a cap of 97 covers the whole admitted rank domain. [Attainable product-ball extremizer](7238e896-75df-4983-98c1-081cc41f18b8.md) · [Adversarial cap checks](../artifacts/kv_decoder_lattice_residue_compact_benchmark_16k.json)

## Wire rate and certificate budgets

Each switch was measured alone at the same cap. The 227,136 sealed records needed two, three, four or five descriptor bits in 13,289, 175,788, 37,271 and 788 cases respectively. The 7,168 archived uniform-radius queries keep their original represented values, decisions and certificates. The changes below replace their physical V stream and retain their key charges. [Prefix-by-prefix ledger](../artifacts/kv_decoder_lattice_residue_compact_groups_16k.csv.gz)

| Adaptive cap-88 format | Tight B/row | Aligned B/row | 44% successes, tight | 44% successes, aligned |
| --- | ---: | ---: | ---: | ---: |
| Original direct | 81.986 | 82.450 | 6,963 | 6,832 |
| Parity only | 81.236 | 81.760 | 7,013 | 6,973 |
| Four header bits only | 81.486 | 82.028 | 7,005 | 6,917 |
| Packed directory only | 81.395 | 81.946 | 7,006 | 6,949 |
| Parity and four header bits | 80.736 | 81.220 | 7,016 | 7,001 |
| All three | **80.143** | **80.624** | **7,023** | **7,015** |

At 44% the complete tight format gained nine identities and lost eight against fixed 79-byte ranks. At 46% it covered 7,165 groups under either direct layout. Lowering the cap to 82 gave 80.135 tight B/row and 0.214% escaped rows. At cap 79 the rate reached 79.093 and 61.85% escaped, returning the six-head CPU time to 79.1 ms on the timed panel. One cap-84 row required the canonical index. No cap-88 row did. A cold cap-88 reader covering only direct payloads added a median 966,656 bytes to process peak RSS through its first reduction on the four streams. An encountered canonical escape can initialize the 43.19 MB rank tables. [Memory and cap sweep](../artifacts/kv_decoder_lattice_residue_compact_benchmark_16k.json) · [Stream-by-stream escapes](../artifacts/kv_decoder_lattice_residue_compact_streams_16k.csv.gz)

The full calibrated four-level replay retains its 16-byte level descriptor, charged as 128 aligned bytes, and the same directed certificates. With mixed keys the original rank covered 7,101 tight and 7,097 aligned groups at 44%. The original cap-88 direct wire covered 7,072 and 7,043. The parity/header/directory format covered **7,093 and 7,079**. With ordinary keys it covered 7,077 and 7,072. The compact format covered all 7,168 at 46% for both keys and alignments. Charging every full V reread left 2,918 successes at 44%. These counts reprice the actual registered choices. On the earlier targeted set of 47 mixed-key groups, the uniform-radius compact format covered 9 tight and 6 aligned at 44%, compared with 20 and 14 for canonical ranks. [Four-level decision join](../artifacts/kv_decoder_lattice_residue_calibrated_16k.json) · [Registered selective decisions](../artifacts/kv_decoder_guarded_e8_groups_16k.jsonl.gz)

## Entropy and observed access

The corpus census counts every individual zigzag symbol, each of the five Golay information words, the complete six-coset pattern and the scale code. The sum of the 128 empirical coordinate marginal entropies was 545.242 bits per row, or 539.295 after parity stripping. Conditioning the original coordinate marginals on the stream gave 531.731. Golay words contributed 59.951, coset patterns 6.000 and scales 8.339 marginal bits per row. These are descriptive marginal calculations. The implemented Rice bitstream used 557.282 bits at fixed $k=2$, dropping to 551.282 with parity. Adaptive coding used 555.100 and 549.100 respectively, before other stored fields and rounding. [Complete symbol counts](../artifacts/kv_decoder_lattice_residue_compact_symbols_16k.json.gz)

The four-stream CPU medians were 458 ms for BF16 append, 7.62 ms for decode to binary64 and 7.86 ms for the fused six-head value stage. The median paired reduction speedup over canonical unranking was 22.4. A random positioned read returned 108.4 bytes in four calls for one row, or 10,156 bytes in two calls for a sealed 128-row record. The corresponding median CPU times were 12 and 66 µs. A separate 128-byte-line intersection model yielded 458.5 and 10,284 bytes. Warm file calls, single-threaded CPU arithmetic and frozen attention weights define these measurements. [File and kernel protocol](../scripts/benchmark_kv_lattice_residue_compact.py)

HyperQuant already uses E8 final-coordinate parity removal and Rice coding for direct lattice indices. It also describes GPU decoding from indexed streams. This experiment measures a five-Leech/one-E8 product, a two-bit directed radius witness, chronological 128-row records and the selective KV frontier for fixed chosen points. [HyperQuant, E8 and Rice construction](https://arxiv.org/html/2606.23406v1#S4.SS6) · [HyperQuant, indexed GPU decoder](https://arxiv.org/html/2606.23406v1#S5.SS3)

## Reproduction

Use the verified payload directory from the native canonical corpus replay. Supply the local GMP include and library directories when required. The audit checks 1,651 independent rank-domain/zero/witness rows under 48 option combinations, 259 finite BF16 rows and 11 causal prefix lengths. Disabling all three switches reproduced the original direct files bit for bit.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
c++ -std=c++17 -O3 -ffp-contract=off -shared -fPIC scripts/kv_lattice_residue_compact.cpp \
  scripts/kv_lattice_residue.cpp scripts/kv_lattice_native.cpp scripts/kv_selective_lattice_points.cpp \
  -lgmpxx -lgmp -o "$OUT/compact.so"
python scripts/replay_kv_lattice_residue_compact.py "$OUT/compact.so" "$OUT/payloads" \
  "$OUT/streams.csv.gz" "$OUT/groups.csv.gz" "$OUT/symbols.json.gz" "$OUT/compact.json"
python scripts/benchmark_kv_lattice_residue_compact.py "$ORIGINAL" "$FOLLOW_UP" \
  "$OUT/compact.so" "$OUT/timing.json" --repeats 5
python scripts/compare_kv_lattice_residue_calibrated.py "$OUT/calibrated-direct.json"
~~~
