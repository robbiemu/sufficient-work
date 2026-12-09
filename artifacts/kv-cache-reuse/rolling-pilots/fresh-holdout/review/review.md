# Independent review of the later SmolLM3 PG-19 window

The 44 layer-17 calls show a paired logical-read reduction for both rank layouts. The 72 group-0 endpoints across all layers show mixed transfer. The guarded 3+1 reader emitted four FP32 vectors at every layer-17 call, and the strongest emitted-word evidence is for those two selected groups. All findings here use the existing native capture and CPU replays.

## Pinned operands and queries

I verified the original UTF-8 bytes of PG-19 test book 37702, its MD5 and SHA-256, the pinned SmolLM3-3B tokenizer at revision `a07cc9a04f16550a088caea529712d1d335b0ac1`, and all seven checkpoint-file hashes. Independent retokenization reproduced the original first 65,088 token IDs and the disjoint later slice [100,000, 165,088). Its prefill word SHA-256 is `2d680b6a1fe983d2df327f4a9d694d4624b175cf68ceac46f223f3805f545848`. I verified the freeze memo, frozen input manifest, capture source, full token array, 36 archive hashes and 108 original tensor hashes. All layer and tensor hashes differ from development. The new trajectory uses the same book and model.

The 384 consumed continuation tokens occupy decoder positions 65,088 through 65,471 under the unchanged 65,536 limit. The archive holds 36 layers, 16 query heads, four KV heads and dimension 128. The 128-row pool grew from 65,024 to 65,408 at offsets 127, 255 and 383. Generation stop ID 128012 occurs zero times. The schedule matches PR #16's 22 offsets. The input manifest binds the layout and schedule memo by SHA-256. This checksum chain pins the memo. Separate hashes identify the later replay sources.

## Paid query reads and certificate

| Layout | Key bytes over 44 calls | P95 key bytes | Total query bytes over 44 calls |
| --- | ---: | ---: | ---: |
| Full raw BF16 K scan | 735,321,088 | 16,760,576 | |
| Matched signed selective | 205,120,896 | 4,995,712 | 212,305,536 |
| Guarded 3+1 rank | 178,989,824 | 4,609,024 | 186,174,464 |
| 2+1+1 rank, eight-row checkpoints | 162,164,736 | 4,375,424 | 169,349,376 |
| PR #16 spectral rolling | 521,734,400 | 11,896,960 | 717,470,720 |

P95 uses nearest rank on the combined 44 calls. Signed and both rank layouts share sparse original BF16 value gathers and the 128-byte norm record. The rolling comparison uses the same operands, query schedule and RMS tolerance with its own packed values, certificates and stopping rule. Its total here includes key, value and certificate reads. The fallback count was zero. Each rank layout won against both signed and rolling on K bytes and total query bytes at all 44 calls. The minimum K margins against signed were 368,768 bytes for 3+1 and 610,304 for 2+1+1.

At all 44 3+1 calls the posthoc checks explicitly compare nominal stopping levels, first-entry/heavy/union transcript, fine and rank line ID hashes, and K and V byte totals. I cross-checked the stored component counts. The posthoc code checks the purchased exact keys against their original words. For all four independently rerun 3+1 endpoints I added a direct comparison of the exact paid rank-row mask and instrumented the actual base, fine and rank byte slices. I separately reproduced the signed adaptive read counts and transcripts at those endpoints. Across all 44 calls, a physical 2+1+1 replay with the nominal estimator matched the split ledger, including its third-plane charges, exact rank-row and fine/rank/checkpoint address hashes, shared V bytes and stopping transcript.

The recorded 176 outward error bounds are at most 0.04981832153185239 of the original weighted RMS under the confidence event. The largest realized error in the double-precision audit was 0.010238923578361703. We independently reissued the four endpoint groups and reproduced the FP32 word hashes, then recovered exact BF16 dot differences, used directed MPFR weight enclosures and enclosed the dense original numerator residual and energy with exact integer sums. The largest independently bounded realized errors at each endpoint are below.

| Layer 17 group | Offset | Four final levels | Exact realized error upper bound, worst head | Sum of tested head levels |
| --- | ---: | --- | ---: | ---: |
| 0 | 0 | 28, 30, 32, 32 | 0.007636770 | 126 |
| 0 | 383 | 32, 38, 30, 41 | 0.007769705 | 145 |
| 3 | 0 | 34, 44, 38, 30 | 0.010238926 | 150 |
| 3 | 383 | 37, 42, 30, 42 | 0.007815777 | 155 |

The independent checker verifies hit and heavy hashes, heavy mass and anchor side, and actual mass, energy and centered-vector inequalities at all 576 endpoint head-level tests. It checks 1,728 log bounds, 2,304 directed Poisson endpoints and 576 Bennett inversions with a second MPFR helper, and verifies the final rational squared acceptance inequality against both mass endpoints. The 5% probability statement assumes independent ideal uniform row marks, a compatible minimum oracle and one fixed head/query, with a union bound of 20% for four heads. The addressed finite field is a fixed replay tape. Its marks lack a distributional coverage result. The ordinary-mass settlement criterion, exact fallback integration, whole-model rollout accuracy and device timing remain open for these replays. The 2+1+1 results use the nominal estimator and its paid addresses. The guarded FP32 claim applies to 3+1.

## Mixed transfer and an example

The survey comprises 39 layer/group pairs and 198 calls. At the 72 group-0 endpoints, each rank layout wins 31 comparisons against signed and wins both endpoints in 15 of the 36 layers. The split layout reads 396,219,904 K bytes versus 397,277,312 for signed, a 0.2661637% aggregate saving. The 3+1 layout reads 406,932,224 bytes, 2.43027% extra. Raw three-bit wins 10 endpoints and costs 49.7539% extra overall.

At layer 17, group 0, offset 0, splitting shifts 1,040,384 bytes out of the compulsory base scan. It buys 591,616 third-plane bytes and 11,136 checkpoint bytes. With the same fine and rank lines, that gives 437,632 fewer bytes than 3+1 and a 986,752-byte margin against signed. The same split ledger trails signed by 1,705,728 bytes at the layer-0 final endpoint. At layer 34 it saves 107,008 bytes at offset 0 and costs 78,336 extra at offset 383. A useful next test is whether a causal layout choice can predict which phase benefits while charging the information used to make that choice.

## Lifecycle and working state

I rebuilt the signed streams and both progressive layouts on the four pool phases per group. The table gives per-group peak logical backing and combined lifecycle charges. For each sampled group the fused writer produces the packed K prefix directly, writes 16,662,784 bytes of full original V and 16,640 bytes of initial raw K tail, and charges 98,048 bytes each for the subsequent K and V appends. It also pays one 128-byte norm write per phase, or 512 bytes per group, plus the changed directory lines. Rolling uses the archived standalone seal model, which also charges the raw operands reread at seals and the certificates and directories rebuilt. I reconstructed the rolling query reads and backing from its paid page streams, omitted refinements and directory sizes.

| Layout | Peak backing G0 | Peak backing G3 | Combined lifecycle bytes |
| --- | ---: | ---: | ---: |
| Signed selective | 27,617,664 | 27,653,248 | 55,446,784 |
| 3+1 rank | 30,062,336 | 30,161,792 | 60,407,424 |
| 2+1+1 rank | 30,078,720 | 30,178,176 | 60,440,704 |
| Spectral rolling | 18,410,880 | 18,348,288 | 104,221,312 |

The rolling ledger includes 724 appended pairs between the checked offsets. Adding the fused lifecycle to the matched reads leaves 21,170,432 bytes of saving against signed for 3+1 and 37,962,240 for the split. Charging both sides' old directory line reads and adding a candidate-only reread of all 65,408 sealed K rows per group leaves the split ahead by 4,473,600 bytes and puts 3+1 behind by 12,317,696 bytes. This sensitivity keeps signed fused and charges the candidates a total of 33,488,896 additional raw K bytes.

The guarded 3+1 receipt counts at most 9,165,312 bytes in its named score, certificate and event arrays, 50,461 materialized mark nodes and a 21,376-item peak frontier. The split nominal replay models up to 26,761,631 bytes of named working payload. The split nominal replay gives a 53,523,262-byte maximum in a one-write/one-read scratch round-trip model. The two scratch reports cover different sets of allocations. Device scratch traffic, CPU temporaries and measured peak allocator use remain open. Distinct-line query counts assume reuse within one call.

## Reproduction

Run from the isolated checkout at base revision `2e303809e9fbe9b1aa55c6bdba654558aacabc8d` with the installed packet source. The raw manifest SHA-256 is `f0aaca2ff00e7a88f0edbfe08004c5facd17b11fedaf6440708ffbc7b2f8a660` and layer-17 is `85b49f917cc222d4c423c2902afc8ee678901e2fc5d293828c76098a78ce3c6d`. The receipt and original source pins below use SHA-256. The installed audit sets capture paths explicitly. The portable FP32 entry point also checks that assertions are enabled.

| File | Digest |
| --- | --- |
| `fresh_holdout.md` | `c2ac3676f7bc55dabe29e93b8955b04774341fbad248d788c38cffb1c65b8929` |
| `fresh-native/inputs/manifest.json` | `3f23acecaa6068b75a38c32e40ab1d0d96eb093eccb927e617e7eee7308f6a6b` |
| `fresh_transfer.py` | `54e09e5701eb01ee82218b20b404638fc0484577dd7b1d7ece3f1f82f26f83b9` |
| `fresh_fp32.py` | `cbe9e8732c7a0477c20b0fe77dbe240edb9b9b176ad90a738c890df38205ce38` |
| `fresh-rolling/L17-G0.json` | `b658fe701f696ce6ff1a7f1ee86517242b129b109f505dd096a1dafc029b225a` |
| `fresh-rolling/L17-G3.json` | `31778156eaa41ed04bf8b94bef74aff85255ada03b13f26c90f57ea4440fc23b` |
| `fresh-fp32-g0.json` | `a7ba25737ed9fb4871e6e92b2c27fc98773797d35b188d2c65cea5435689b0ef` |
| `fresh-fp32-g3.json` | `3bbf27cc7055b7a2c0658bba8a84fe81fdf1d958b7422427e063d952fecf86de` |
| Guarded `gate.py` | `a55ebdd8dc567d1a340be9722375a44e032b9dfa649977683e255bd4e11c4e4b` |
| Guarded `replay.py` | `e19eb22e98d36443f24e72e77e08751867768f64eaa13a9fec0e88a8bd4416c7` |
| Physical split `paid.py` | `422cbda908898f8e391704ef2737d54ae156680fa646a0b5aad48a208342627e` |
| `audited_receipts.json` | `79916138127b34beb9d8c6fbc2e918cda56a3e3e9bc5b54b78ce843bfb70345a` |
| `actual-g0.json` | `6dc149105d0d0b7b9e04741c448b9f944e2d86346208d6cc59ca94c8b2050001` |
| `actual-g3.json` | `4d80e113c9bfaae1861b141b22925f7446a0016512b20e4724cf201b059aac16` |
| `life-g0.json` | `16fcd620ce3d934649154b348f1de7c553ed99c9d8489cef99223ebf580e4c8d` |
| `life-g3.json` | `3e075872370756e8d886a63cf7441273f0af3a9eb77745619939ea286e56279d` |
| `signed-endpoints.json` | `f327c19618258832676bf2307385860672faaa6b223bf6f48d002ffc15999b4d` |

```sh
audit="$PACKET/review"
export K_FRESH_CAPTURE="$FRESH"
export PYTHONPATH="$PROG:$PWD/artifacts/kv-cache-reuse/rolling-generalization"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
rtk proxy "$PYTHON" -B "$audit/verify_trace.py" "$PACKET" "$PREVIOUS" "$PWD"
rtk proxy "$PYTHON" -B "$audit/audit_receipts.py" "$PACKET" > "$OUT/audited_receipts-again.json"
rtk proxy cmp "$audit/audited_receipts.json" "$OUT/audited_receipts-again.json"
for group in 0 3; do
    rtk proxy "$PYTHON" -B "$audit/audit_endpoints.py" "$PACKET" "$ISSUER" "$MPFR" "$PROG/row_reader.py" "$OUT/actual-g${group}-again.json" "$group"
    rtk proxy cmp "$audit/actual-g${group}.json" "$OUT/actual-g${group}-again.json"
    rtk proxy "$PYTHON" -B "$audit/verify_life_split.py" "$PACKET" "$SPLIT" "$PROG/row_reader.py" "$OUT/life-g${group}-again.json" "$group"
    rtk proxy cmp "$audit/life-g${group}.json" "$OUT/life-g${group}-again.json"
done
rtk proxy "$PYTHON" -B "$audit/verify_signed_endpoints.py" "$PACKET" "$OUT/signed-endpoints-again.json"
rtk proxy cmp "$audit/signed-endpoints.json" "$OUT/signed-endpoints-again.json"
```

Set `PACKET`, `FRESH`, `PREVIOUS`, `PYTHON`, `PROG`, `SPLIT`, `ISSUER` and `OUT` as in the [holdout reproduction](../README.md#reproduce). Set `MPFR` to the directory containing the compiled libraries and copied `independent.py` from the [development audit](../../directed-sampled-output/review/review.md#reproduction). Keep the repository root as the working directory and use assertion-enabled Python. The capture validator hashes all 36 archives and all seven checkpoint files. All audit commands use the existing verified capture and run on the CPU.
