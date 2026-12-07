# Independent review of paired mass bounds and weighted-RMS refinement

The joint reader certifies a deterministic 2.5% ordinary missed-mass bound for all six heads on each of the 256 pinned near-32K calls. Its value-aware continuation certifies error at most 5% of the full weighted value RMS on all 256. In the losslessly DEFLATE-compressed prefix format the continuation costs 74.22% of dense BF16 K+V at p95 on PG-19 and 73.67% on RULER. Against a complete scan of that same exact key format and BF16 values, the figures are 88.28% and 87.11%. These are distinct 128-byte key transactions and distinct value rows in a cold-read model. Every sealed prefix is fetched, which makes the algorithm linear in context length even before counting the exact lines.

## Ordinary mass

The independently rebuilt caches decoded all BF16 words exactly and enclosed every corresponding real-valued coordinate across 10,128 page instances in 40 compiled layouts. No trace page took the raw escape path. A separate synthetic raw page exercised that path. The directory, every prefix and escape trailer, the raw pages where applicable and the entire unfinished exact window are charged. Each newly opened pair of rows costs one 128-byte suffix line. For the complete original format the p95 is 80.40% and 80.43% of raw BF16 keys on PG-19 and RULER. Compression savings must therefore be distinguished from skipped lines.

The outward dot-product interval derived from each key box contains the true BF16 score. For each head the fixed shift is an upper bound on all true scores. The sum of shifted per-row upper weights in an unopened line therefore bounds that line's true weight. The exact tail and opened lines supply a lower weight sum $D$, and summing disjoint unopened line caps gives an upper weight sum $U$. The function $u/(d+u)$ increases with $u$ and decreases with $d$. Dividing $U$ by a downward-rounded $D+U$ and rounding the quotient upward gives a simultaneous bound when each head passes its own check. Opening everything gives zero missed mass, including when a loose shift causes weight lower bounds to vanish.

The batching test only skips states which could not have passed using the current evidence. At a future cut, the sum of accumulated exact-weight lower endpoints plus remaining line upper endpoints is bounded above by today's corresponding sum, because opening a line replaces its upper endpoint by a lower one. The current code's `d_hi` bounds the sum of *known lower endpoints* as required by this argument. If the reciprocal of the cap times the remaining upper-endpoint sum exceeds that total, no certificate can pass there. The cumulative lower guard allows more than the sequential summation error up to the configured limit. Only the recomputed outward fraction issues acceptance.

I reconstructed all 1,792 recorded masks, including the independent unions, their exact paid bytes and all per-head bounds. A countercheck using full exact-key score enclosures put the actual omitted fractions below their recorded bounds throughout. The independent checker reconstructed both earliest possible and guaranteed per-head first-entry levels and heavy membership at the pinned terminal levels. Every censored event on a row whose key was unpaid was determined by its prefix. The paid sample masks matched line-for-line on all 256 calls. A separate test evaluated the preceding prefix for all 1,024 ordinary cuts at 2.5% and 5%, seeded both with and without the sampled reader. Even an optimistically rounded ratio at that preceding cut exceeded threshold by at least $1.00319\times10^{-8}$ for one head. For the fixed seed and ordering, monotonicity of the underlying nonnegative sums proves every earlier state also failed.

| P95 key reads at 2.5% mass | PG-19 / raw BF16 | RULER / raw BF16 | PG-19 / full same-format key | RULER / full same-format key |
| --- | ---: | ---: | ---: | ---: |
| Original packed format, ordinary only | 73.62% | 73.81% | 91.62% | 91.80% |
| Original packed format, shared first-entry and ordinary | 73.68% | 73.89% | 91.70% | 91.89% |
| Original packed format, union of independently decided reads | 73.82% | 74.02% | 92.06% | 92.04% |
| Compressed prefixes, shared first-entry and ordinary | 63.82% | 63.35% | 91.02% | 89.98% |

The first PG-19 call at layer 0, group 0 and position 32704 illustrates the union. The paid sample seed opened 5,199 lines. Standalone ordinary certification opened 11,859. The two sets overlapped on 5,069, giving an independent union of 11,989. Reusing which lines the sampler had already opened gave a joint stop at 11,906 lines. It omitted 8,828 rows. For head 0, $D=54.3110270491$ and $U=1.3917308822$ gave an outward cap of 2.49850%, compared with an observed omitted probability of 1.23354%. In the 193-row equal-score fixture, omitting two 2-row lines meets the 2.5% cap, while omitting a third would lose $6/193$. At a 0.1% cap the same fixture retrieved every line.

## Weighted-RMS guarantee

Let $r$ be the actual omitted probability, $c$ the conditional retained mean, $s^2$ the conditional retained mean squared norm, $M$ the full weighted RMS, and $V$ an upper bound on every visible value norm. Then $M\ge\sqrt{1-r}\,s$ and $\lVert c-y\rVert\le r(V+\lVert c\rVert)$. The emitted center has an additional absolute radius from its coordinate enclosure. Adding this radius before dividing by the positive lower bound on $M$ covers numerical error. The implementation encloses signed numerators with nonnegative positive/negative products and selects denominator endpoints according to the numerator's sign. A norm maximum stored cumulatively at each 128-row tile plus the already-read exact tail supplies $V$. The ledger charges one 128-byte read of this field, with eight bytes of index space per sealed tile and an outward per-row norm update on append.

The original 2.5% stop passed the RMS test directly on 27/128 PG-19 calls and 31/128 RULER calls. I independently verified both original RMS arm ledgers on every group, including the complete packed-key and dense value fallback when required. Tightening the joint mass cap to 1% when RMS pressure failed, and then to 0.5% when necessary, gave the following outcomes.

| Workload | Stop at 2.5% / 1% / 0.5% | Exact fallbacks | Maximum certified RMS error | Maximum observed RMS error |
| --- | ---: | ---: | ---: | ---: |
| PG-19 | 27 / 99 / 2 | 0 | 4.9881% | 0.6518% |
| RULER | 31 / 97 / 0 | 0 | 4.8735% | 0.4732% |

I located all 200 extra ordinary cuts by binary search directly on their recomputed certificates, independent of the production batching method. I reconstructed all 256 final masks and verified their mass caps, per-call decisions, retained counts, sampled values outside that retention, and unique-line charges. The nearest independent analytic pressure to a decision boundary was $5.98\times10^{-5}$ away. The largest final excess of the published outward pressure above that analytic expression was $3.30\times10^{-7}$. Seven PG-19 and four RULER calls had one or two sampled values outside the deterministic retained set, all charged explicitly.

| Refined p95 measure | PG-19 | RULER |
| --- | ---: | ---: |
| Original keys / full BF16 keys | 76.02% | 76.15% |
| Original keys / full original packed keys | 94.71% | 94.72% |
| Original joint K+V / dense BF16 K+V | 79.31% | 79.57% |
| Compressed keys / full BF16 keys | 66.56% | 66.12% |
| Compressed keys / full compressed-format keys | 94.35% | 93.48% |
| Compressed joint K+V / dense BF16 K+V | 74.22% | 73.67% |
| Compressed joint K+V / full compressed keys plus dense values | 88.28% | 87.11% |

For the compressed join I used the complete stored key size from each of the 40 layouts, added the exact tail, and subtracted one 128-byte line for every two omitted rows. Adding the union of retained and sampled values and one 128-byte norm read reproduced all 18 reported rank-122 fractions across both workloads, without using the author's prefix-delta arithmetic. The exact K+V comparison in this table charges its full keys and dense values. The earlier uncompressed refinement receipt adds 128 bytes to that baseline. Omitting the unneeded norm read there gives 88.613788% / 88.246597%. The arithmetic for cross-format transfer relies on the verified premise that the compressed layout preserves upper endpoints, line mapping and raw-page status on these inputs. Its codec audit is separate.

## Boundaries and reproducibility

An all-zero value set and two identical keys and queries filled with $2^{50}$ both exposed failures in the original RMS kernel. The old revision gave infinite pressure even at zero missed mass in the first case and asserted on a vanished denominator lower bound in the second. I independently reran both on the corrected revision. The zero output has zero pressure. With two all-ones value rows, the large common offset case returned coordinates within $2.23\times10^{-16}$ of one and pressure $1.155\times10^{-14}$. A third fixture makes the only nonzero value extremely unlikely. The zero-output bound follows from weighted Cauchy–Schwarz, $\lVert y\rVert/M\le\sqrt{\Pr(v\ne0)}$, and passes. The full-panel corrected receipts replayed exactly. The short-context front end of the paired panel replay expects a positive sealed pool and exact tail. Serving short contexts with an empty pool requires the direct dense scan. This NumPy implementation also imposes a maximum reduction size. The separate sampled estimator still carries the assumptions of its first-entry stop proof. The retained deterministic result holds on each accepted call irrespective of the quality of the random schedule.

Full, byte-identical replays used Python 3.12 and NumPy 2.5.5. The panel manifest hash is `dc42f933d03bc98b079a2dc893b69e333a1761838c9452f58ad5e3487493339b`. The original packed reader hash is `7b5b93f07546ac11f6b8232d248ab58744f78e1a93d121effcc813c4fbbe1041`. Its interval dependency is `982a33387972c98d1aff4d1bd6744f6d94d6d38594d53945f053b5e2997e3f5c`. The dictionary is `a3688f32b4249536484e379793799c8dde4eb5e4f3bf87a957433f3a683eb1c0`. The frozen paid first-entry receipt is `bc4d3fc3baf81b05e7c0894f8c81993b8b92063d4e336753a4fe887a798cd20a`, and the first-entry stop JSON is `fe7eb17b0c907d113513cedd94ad8fc47fa9350204fac50bacb1b5cef9ac4aad` uncompressed or `b93657d26bc11db8da90d561bc260ad394a97885c1f411215b046a16e8a52cbe` gzipped. The original near-32K capture files and array hashes were checked while loading all 16 prompt/layer archives.

| Replayed material | Source SHA-256 | Receipt SHA-256 |
| --- | --- | --- |
| Historical stream | `aa3cfbf4601117c3958c0a6702013b23ea073fb536ff4d48e90dcff5f2a90649` | `bad379599acc388dde84548885ba16fda222a34234d5de3e90a6b1c38f3aea0f` |
| Paired ordinary | `90981f7974e281eb3f39ded8bdd9049ef44cff2905b7ed6c6604dcb04a8b9d3b` | `17d95bf2e1cc1639f4ac20c61e7977fac268eb60f41d9d8abad10da24d8a9c0e` |
| Original RMS | `dad06f4fe0bf3e33b8f4dfa9b9e9aa9e49ae54c1232d5d696de1fedac54524f2` | `fe418b407b96131ce9bbb82503441d9ed34dbf490ead4244e53c7ea5ebe6367c` |
| Corrected RMS | `c26c17c90a4c4e1e55dfc98364412420dfcab4749c0dcaf91c2b3db0f8ccc232` | `186daed2c5d0d1c42c3c4e67bb28a11d95fc1003d21187e0d7eb88d1e7057c94` |
| Refined RMS, corrected dependency as above | `d37a366294aba4d4373cde0c19abe8fe16990ffd9c2622b774def66e67aa7a53` | `e3f77a2a99bd6a461c922d7a570236e67dc6697f8de4dd0a4d8aa958a4ee1530` |
| Compressed cost join | `cfc93da6ccb2bfc67713b636b4bb58fd2b4feb0ba5a9ee3acb33ef640f776bd1` | `435d0fdeb3ed0a50dc2d2108ac4810b9004ce819cae6daaf1b54750d6468402d` |

The compressed-cost input receipt is `1a894c27acea34616715eb3249110882acbcf5bbf5a8d626222abb8a3ebf267d`. Independent checker hashes are `714302f6dbcb844e9725b74b5c143b922d1cdbe2e47977cd6923c7bc74f8abb3` for the combined mask and RMS decisions and `921f3d442ed2bb4c476bf566435549abdd16eb9cfa65ee59411694b1f3558c47` for the compressed cost arithmetic. The continuation's original provenance header names its entry script. Pin the corrected RMS dependency separately as above.

The following shell commands reproduce the updated runs and the independent checks. The working directory contains a copy of the packed reader's original `artifacts/kv_decoder_exact_exponents_16k.json`. The original standalone RMS run can use the archived `retained_rms_before_boundary.py`, which has the SHA above.

~~~sh
k3=/private/tmp/k3-key-discovery.jmMsgM
pin=/private/tmp/k3-hierarchy.nWAE5t/seventh-manifest.json
cap=/private/tmp/sufficient-work-rekv-engineering.1Fs0sTnw/seventh-bf16
repo=/Users/Shared/Public/Github/sufficient-work
hist=/private/tmp/k3-hierarchy.nWAE5t/documented-repro
py=/private/tmp/sufficient-work-kv-round/capture/venv/bin/python
cd "$k3/review-joint"
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH="$k3:$k3/mass:/private/tmp/rekv-mlx-pinned:$hist/scripts:$hist/artifacts/kv-summary-sprint:$repo/artifacts/kv-bridge:$repo/artifacts/kv-lazy-tree"
rtk proxy "$py" -B "$k3/mass/replay_paired_mass.py" "$cap" "$pin" "$k3/mass/stops_first_entry.json" "$repo/artifacts/kv-bridge/progressive_first_entry.json.gz" paired.json.gz
rtk proxy "$py" -B "$k3/mass/replay_stream_mass.py" "$cap" "$pin" stream.json.gz
rtk proxy "$py" -B retained_rms.py "$cap" "$pin" paired.json.gz retained-rms-corrected.json
rtk proxy "$py" -B refine_rms.py "$cap" "$pin" paired.json.gz "$repo/artifacts/kv-bridge/stops_first_entry.json.gz" refined-rms.json.gz
rtk proxy "$py" -B "$k3/mass/test_mass_boundaries.py"
rtk proxy "$py" -B check_rms_boundaries.py
rtk proxy "$py" -B verify_continuation.py
rtk proxy "$py" -B verify_combined.py
~~~
