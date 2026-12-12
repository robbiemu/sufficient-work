# Aggregate unopened mass from block residual spectra

A deterministic block summary makes complete, original-word attention certificates cheaper on selected development calls. It works with the **fully decoded, globally packed four-bit** local index. The earlier two-bit reader's cheaper first-level candidate set still fails to certify ordinary mass on the same fixed tape. Publishing and computing the new summary does not make the two-bit arm cheaper than its matched control on any call. [Initial plan](plan.md) · [Original local reader](../local-envelope/README.md)

On the 12 Alice development calls, the registered four-bit reader beats all of its matched independent-cap, historical globally packed four-bit, raw full-K plus selected-V and losslessly packed full-K plus selected-V controls on **5/12 ordinary-mass calls and 4/12 original-RMS calls**. This includes the entire external 53-bit input tape. A subsequent, separately declared four-bit policy removes marks and checks after each original key. It beats its otherwise identical independent-cap reader on all 12 calls for both targets. It beats all three historical controls and every tested cap-only variant on **6/12** for each target. These are cold source/index/tape byte counts. Over the four observed calls per layer, buying every raw original K costs less at every layer for both targets once the index publication reads and writes are included. [All paired comparisons](summary.json) · [Publication assumptions and receipts](writer_costs.py)

The data are the already studied Qwen3-0.6B post-RoPE development words. Group zero has two query heads sharing original K and V. The independent text, other models, device kernels and latency have separate evidence requirements. All policies here read all their mandatory code fields, and the successful four-bit arm reads both planes in full. The proof establishes an input-independent implication for sources within the checked numeric domain. The observed traffic depends on the actual words, query, and spending rule.

## The certificate

Each 128-row block adds a 256-byte vector of mean quantization residuals and a two-byte upper bound on their joint spectral norm. The writer has the original K block in hand at the existing seal. A new query first computes the individual proxy scores. The spectral bound limits their **total squared scalar error** over that block. After buying an original key, the reader removes its exact squared error from the budget. Thus the whole block cannot use every large per-row positive error simultaneously.

To bound the exponential mass, the reader divides the range of possible positive errors into 32 intervals. At a given interval only a bounded number of residuals can exceed its lower endpoint. It sums that many of the largest possible exponential gains. The same calculation, with paid nonnegative row multipliers, bounds the omitted norm-weighted mass used in the 5% original attention-weighted value-RMS certificate. Squared norm multipliers give a weighted-energy diagnostic. No dense softmax value, original denominator, unpurchased dot or query-trained summary enters a stop. [Derivation, directed arithmetic and finite example](proof.md) · [Writer and bound code](moment.py) · [Exhaustive and numerical boundary fixtures](fixtures.json)

The primary reader begins with the frozen exact maximum, shared finite-mark hits, and all retained tail rows. It sorts remaining rows by paid support and probes original K at predetermined checkpoints. At a feasible checkpoint it selects the necessary V from known rows by true score. Its paired cap-only variant takes the same steps with a sum of independent upper caps and no spectral metadata. Each head keeps its own selected set. The charged K and V are shared unions. Both return exact-rational lower-weight means rounded once to actual FP32 words. The secondary comparator tests each new K individually. Its no-mark start pays for the maximum and tail. [Primary decisions](run.py) · [Predeclared secondary checks](sensitivity-plan.md) · [Per-key decisions](incremental.py)

## Fixed-tape boundary

No seed containing only the true first-level hits and retained tail receives an ordinary 1/40 certificate on either new arm. The dense observer confirms that seven of 24 individual heads really meet the target, all in layer 27. At 16,385 rows the two actual missing fractions are 0.02378611 and 0.02239558. After the same fixed-tape acquisition the four-cell aggregate uppers are 0.92938358 and 0.96982614. The sixteen-cell aggregate uppers improve to 0.10574996 and 0.12155749. Their independent fine caps were 0.13578657 and 0.16485370. Across all inputs the sixteen-cell aggregate bounds on the **unprobed** mass are 61.1–91.0% of the matching independent sums. The analogous weighted squared-norm bounds are 60.1–95.7%. Further paid original probes are needed. [Initial-state receipts and observer intervals](summary.json)

## Complete development calls

An entry gives cold bytes including the full external tape in the primary column. The secondary reader has no marks. Each pair lists aggregate / otherwise matched cap-only. Every comparison below uses the complete union of bought original K/V, actual encoded metadata, optional norm codes and the actual selected FP32 output. Common 512-byte Q input and 1,024-byte FP32 output sit alongside all ledgers.

| Layer | Rows | Primary ordinary, aggregate / caps | Primary RMS, aggregate / caps | Secondary ordinary, aggregate / caps | Secondary RMS, aggregate / caps |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 4,097 | 974,592 / 987,136 | 998,656 / 1,014,272 | 971,008 / 1,123,840 | 1,020,160 / 1,166,080 |
| 0 | 4,098 | 1,660,672 / 1,652,480 | 1,712,384 / 1,704,192 | 1,455,104 / 1,585,664 | 1,570,304 / 1,687,296 |
| 0 | 16,385 | 4,793,600 / 5,060,736 | 6,331,136 / 6,298,240 | 5,163,520 / 5,228,928 | 5,551,360 / 5,609,856 |
| 0 | 16,386 | 5,168,640 / 6,241,664 | 6,490,112 / 6,464,384 | 5,238,272 / 5,356,416 | 5,582,592 / 5,696,896 |
| 13 | 4,097 | 673,536 / 884,736 | 704,512 / 904,192 | 728,064 / 903,680 | 753,152 / 922,112 |
| 13 | 4,098 | 969,984 / 975,104 | 995,072 / 1,001,216 | 898,048 / 1,031,168 | 918,784 / 1,055,744 |
| 13 | 16,385 | 4,335,744 / 4,053,504 | 3,918,208 / 3,987,712 | 4,210,560 / 4,850,944 | 4,099,712 / 4,681,472 |
| 13 | 16,386 | 4,180,608 / 4,315,904 | 4,190,592 / 4,297,984 | 4,511,360 / 4,931,840 | 4,430,208 / 4,862,464 |
| 27 | 4,097 | 380,672 / 436,736 | 445,696 / 527,360 | 353,280 / 411,392 | 433,920 / 547,584 |
| 27 | 4,098 | 508,928 / 630,272 | 707,840 / 912,640 | 488,960 / 656,896 | 679,680 / 886,784 |
| 27 | 16,385 | 1,573,120 / 1,721,472 | 2,043,392 / 2,006,912 | 1,489,408 / 1,640,576 | 1,855,744 / 2,046,848 |
| 27 | 16,386 | 1,622,272 / 1,807,488 | 1,955,840 / 2,076,032 | 1,538,048 / 1,728,896 | 1,852,416 / 2,086,016 |

The primary fine reader beats its matched cap-only arm on 10/12 ordinary and 8/12 RMS calls. It beats the older globally packed four-bit closure on 11/12 and 9/12 and the actually packed full-K/selective-V control on 5/12 for each. The 5/12 ordinary simultaneous wins occur on layer 13 at 4,097 and all four layer-27 calls. The 4/12 RMS wins omit layer 27 at 16,385, where the matched cap-only bill is smaller. The secondary simultaneous wins occupy the two short layer-13 calls and all four layer-27 calls for each target. The six other calls lose to compressed full K. For reference, a same-mark per-key cap-only control and both primary cap-only controls are all included in the stricter best-available-cap comparison. [Primary layer 0](receipt-00.json) · [Primary layer 13](receipt-13.json) · [Primary layer 27](receipt-27.json) · [Secondary layer 0](incremental-00.json) · [Secondary layer 13](incremental-13.json) · [Secondary layer 27](incremental-27.json)

At layer 27 and 16,385 rows the primary ordinary methods both buy 1,146 original keys. The aggregate allows retention of only 276 distinct V, down from 984. Its cold bill comprises 1,068,416 bytes of full four-bit index, 32,896 of spectral metadata, 293,376 of original K, 70,656 of original V and 107,776 of external marks. The old globally packed eager closure spends 1,716,608 bytes, and globally compressed full K plus its selected V spends 3,415,040. On the same call, the primary RMS method reaches its second head's bound a checkpoint earlier, retaining many values that the later checkpoint could have released. Its joint V union grows and its cap-only alternative wins. A tighter bound can therefore increase a batched reader's final bill. The isolated dense observer encloses the largest original-RMS errors of the four-bit RMS issuers at 0.01300223 for primary and 0.00577762 for secondary. The ordinary criterion certifies missed mass. [Detailed layer-27 primary](receipt-27.json) · [Detailed layer-27 secondary](incremental-27.json)

## Publication, temporary storage and work

The block means and scalar array together with their schema occupy 8,192 bytes at the short prefixes and 32,896 at the long prefixes, including padding. The extended writer stages each newly sealed original K block once to serve the existing local writer and the new summary. It charges every immutable mean write, the scalar line read/modify/write and descriptor publication. Through 127 seals the extra spectral writer spends 97,408 backing bytes and runs 532,676,608 integer multiply-accumulates in its two dense matrix products per block. The 148,352-byte cold saving against the same-architecture cap-only arm on the single layer-27 16,385-row ordinary call exceeds these incremental publication bytes by 50,944, before scratch traffic or arithmetic costs. The full fine writer additionally reads 4,161,536 original K bytes and writes 1,105,408 raw four-bit packet bytes plus descriptors. A value-aware writer reads 4,161,536 original V bytes and publishes 32,512 norm bytes. Peak traced temporary allocation during the isolated fine summary calculation was 926,304 bytes, excluding its prepaid original block and existing input packet.

For a global fine snapshot, the publication replay reads the raw sealed prefix once, constructs both permitted encodings, compresses them and writes the actual cheaper archive. Prefixes 31 and 127 serve all four calls. At layer 27 their raw reads plus global writes cost 2,704,512 bytes. Requiring a new global publication at every seal costs 139,122,304 bytes. The original-raw-K competitor already has the chronological source. Its compressed control builds a separate archive at each of the four distinct original-K lengths. Comparing the four measured calls plus on-demand publication gives the following totals. All include the same optional value-norm construction when applicable. All exclude the common original BF16 K/V writes of 8,389,632 bytes.

| Layer | Ordinary primary | Ordinary secondary | Ordinary raw all K | RMS primary | RMS secondary | RMS raw all K |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 20,493,440 | 20,723,840 | 12,911,872 | 27,622,272 | 25,814,400 | 17,519,872 |
| 13 | 18,252,800 | 18,440,960 | 11,804,928 | 22,095,360 | 22,488,832 | 16,075,520 |
| 27 | 12,186,496 | 11,971,200 | 10,625,024 | 17,448,320 | 17,117,312 | 14,990,592 |

This workload contains only four measured cold calls per layer during the construction of the full prefix. No unobserved decode calls amortize the writer. The separate query and writer columns permit a different declared reuse workload to be priced without imputing one. [Layer 0 publication](writer-00.json) · [Layer 13 publication](writer-13.json) · [Layer 27 publication](writer-27.json)

At the long prefix, the actual reference implementation materializes 8,843,264 bytes of two-head cap, baseline and 32-bin increment arrays. At layer 27 and 16,385 rows, writing these tables and reading their active rows alone gives 60,828,448 logical bytes for the primary ordinary reader and 52,917,056 for the secondary. These exclude sort workspace, bit-to-integer expansion, exact-weight caches and all other working arrays. The scratch ledger models the arrays as fixed-width logical transfers. Cache residency and physical DRAM transfers were not measured for either reader or comparator. Peak Linux process RSS across the three complete four-call executions was 411,260–428,176 KiB for primary and 368,484–374,488 KiB for secondary. These process totals include capture validation, original source, baseline and writer structures, all policy arms, numerical caches and the dense output auditor. [Peak-measurement command](peak.py) · [Primary layer-27 profile](profile-primary-27.json) · [Secondary layer-27 profile](profile-sensitivity-27.json)

The same inequality could regenerate a single block's 34 arrays as needed from staged paid codes and the query. Its typed cap/base/increment data are 34,816 bytes per block and head. Recomputing would repeat interval arithmetic. Using globally compressed code without staging it would require additional reads and decoding. The frozen replays keep their complete tables, and neither a streamed implementation nor device timing is claimed.

## Reproduction and scope

From this directory verify the fixed policy and evidence, then replay the panel. The parameterized generic command and authentication details are in the panel protocol. Its default suite uses primary policy only. The separate sensitivity is selected explicitly.

```sh
sha256sum -c primary-policy.sha256
sha256sum -c primary-evidence.sha256
sha256sum -c sensitivity-policy.sha256
sha256sum -c sensitivity-evidence.sha256
PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python fixtures.py
```

For the archived Alice receipts pass capture path `../native-screen/capture`, baseline directory `../local-envelope`, and manifest SHA-256 `a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686`. Run the three layers separately. The publication replay is `python writer_costs.py --layer 27 --output OUTPUT`, with 0 and 13 providing the other reports. The summary is `python summarize.py --output OUTPUT`. The full deposit hash list includes the numerical fixtures, full cold receipts, timing-free profiles and publisher receipts. Fresh independent review controls promotion beyond a development calculation. [Panel protocol](panel-protocol.md) · [Primary source seal](primary-policy.sha256) · [Secondary source seal](sensitivity-policy.sha256) · [Output summary](summary.json)
