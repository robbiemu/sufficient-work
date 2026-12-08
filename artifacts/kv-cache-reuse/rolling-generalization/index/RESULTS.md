# Sample demand and cap traffic on three decoder families

On the primary addressed-clock tape, the median first-entry union was 5.73% of the pool, compared with 7.48% for Li's original stop. First-entry counts ranged from 57 to 18,696 rows and pool fractions from 0.22% to 45.41%. The charged chronological box tree exceeded a full exact signed K scan on 108 of 108 calls. [Input, scope and byte model](README.md) · [Broad summary](summary.json.gz)

Each table cell uses 12 group calls, from two histories, three layers and two query positions. The values below are medians over calls. Each original capture has 384 native generated queries. Its two listed endpoints straddle three seal boundaries.

| Checkpoint | Nominal rows | First-entry sampled rows | First-entry fraction | Original Li fraction | Charged box K / full signed K |
| --- | ---: | ---: | ---: | ---: | ---: |
| Qwen2.5-1.5B-Instruct | 16,384 | 1,936.0 | 12.04% | 16.19% | 138.24% |
| Qwen2.5-1.5B-Instruct | 32,768 | 2,816.0 | 8.67% | 11.29% | 138.41% |
| Qwen2.5-1.5B-Instruct | 65,536 | 3,756.5 | 5.76% | 7.48% | 138.60% |
| SmolLM3-3B | 16,384 | 2,974.0 | 18.29% | 24.41% | 138.08% |
| SmolLM3-3B | 32,768 | 4,211.5 | 12.98% | 16.92% | 138.42% |
| SmolLM3-3B | 65,536 | 5,190.0 | 7.93% | 10.89% | 138.49% |
| Qwen3-0.6B | 16,384 | 954.5 | 5.87% | 8.06% | 137.63% |
| Qwen3-0.6B | 32,768 | 701.5 | 2.16% | 2.99% | 137.90% |
| Qwen3-0.6B | 65,536 | 984.0 | 1.50% | 2.09% | 137.04% |

The fixed common-level mean has median pool fractions of 0.07%, 0.98% and 8.02% at grid levels 0, 16 and 32. Across three addressed tapes per call, original Li had 0 group fallbacks and first entry had 0. The largest observed RMS-scaled error across both rules was 1.45%. At the last middle-layer query in each history, the 64-tape Monte Carlo mean for the actual adaptive first-entry union ranges from 0.47% to 13.93% of the pool. Its largest per-input sample standard error is 0.05% of pool length. Those 1,152 tape replays had 0 first-entry fallbacks. [Fresh-mark replicas](seed_check/) · [Supplemental controls](controls-summary.json.gz)

## Where the byte budget goes

Perfect row discovery with raw exact key reveals costs a median 9.20% of a complete signed K scan, including the exact tail. Reading the same selected rows from the indexed signed bands costs a median 36.45% because a reveal acquires page metadata and shared mantissa lines. On the charged chronological tree, the median pivot touches 99.21% of pool rows and sampling proposes 100.00% even with the pivot granted. The actual tree-plus-signed-path ratios span 131.35% through 139.43%. Its median persistent box space is 63.89 bytes per pool row, also written once at node completion. The funded integer-pivot winner attains the dense replay's binary64 shift bit for bit on all 432 primary heads. [Funded pivots](funded-pivots.json.gz)

Granting the true live maximum in every chronological 16-row leaf, its pivot and every header lowers the raw-reveal median to 37.42% of full signed K, with p95 129.38%. Buying those proposed rows from the signed backing gives median 57.85% and p95 96.81%. Thus leaf granularity can consume substantial headroom even after current maxima are supplied. [Per-call ledgers](rows/)

On the 18 final middle-layer calls, the physical signed linear reader consumes 40.88% through 67.58% of its own complete K scan while reproducing every first-entry, heavy and sample mask. It leaves 65.98–82.62 B per pooled row above the ideal raw-reveal bill before paying any index. Charging the actual chronological headers reduces the median extra affordable proposal fraction to 3.92%, with pivot and candidate addresses still granted. [Physical signed controls](paid_signed/) · [Per-call budgets](margin/)

The current-query half-logit bands with free live maxima beat the physical signed comparator in the independent fixed-level cost screen on 18/18 middle endpoints. The first-query bands with free live maxima win on 1/18. With a stored BF16 coordinate-box cap on those first-query bands, 0/18 win. The cold-box raw candidate fraction ranges from 99.99% to 100.00%. With the actual shared marks, raw reveals alone including the tail beat the paid signed reader on 0/18. The fixed-level list and inverse charges, the free pivot and the favorable list-layout assumption are specified in the [cap accounting](README.md). [Band receipts](bands/)

## A sparse call and a test that could change the decision

At nominal 65,536 on SmolLM3 PG-19, the last layer-17 query samples 317 of 65,408 pooled rows. Its physical signed line reader costs 4,534,272 K bytes against 10,854,144 bytes for the complete signed scan. The first-query band's stored boxes propose 65,406 rows with the same marks, for 16,760,320 raw key bytes including the 64-row window. Granting the true live maximum inside those same cold bands reduces the fixed-level expected proposals to about 14,404. Granting bands formed from the current scores reduces that fixed-level expectation to about 375. The index and signed reader agree on the primary true sample, its initial levels and heavy membership. [Word-level and line-level control](paid_signed/smollm3-pg19-65536.json.gz) · [Cap breakdown](bands/smollm3-pg19-65536.json.gz)

At that call the actual chronological headers cost 4,181,504 bytes. After the ideal 317 hits and exact tail, at most 996 additional raw candidates can fit below the paid signed bill with the pivot and addressing granted. A concrete next test is to refresh one causal anchor at the preceding 128-row seal, publish its lists and a residual cap, and measure the next seal interval on the two SmolLM3 64K histories. Charge the exact scan and list writes for each refresh, the current-query cap reads, exact pivot, ID and key lines, value-norm metadata and dense completions. Compare the same marks, all membership and heavy events, and the total against the physical signed reader. A cheaper header or sufficiently tighter cap can change this finite comparison. An asymptotic conclusion requires a separate account of how sample load and cap cost grow. [Exact false-candidate budget](margin/smollm3-pg19-65536.json.gz)

## Matched exact K from the growing value reader

Joining the all-layer holdout on capture hash, KV group, position and sealed pool gives 108 matched exact-key bills. The charged box tree with indexed signed payloads beat the growing value reader's complete exact K scan on 0/108 calls, with median 126.92% of those K bytes and range 118.63%–140.91%. The complete signed K codec itself takes a median 91.82% of that other exact K encoding. Both bills include their aligned directories and the same raw key tail. This comparison uses the query's key reads. The parent experiments record value bytes and construction separately. [Cross-format receipt](rolling-keys.json.gz) · [Join and replay](compare_rolling_keys.py)
