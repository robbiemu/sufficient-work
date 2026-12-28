# The calibration comparison in numbers

[Study and interpretation](README.md) · [Original protocol](plan.md) · [Inputs and controls](fixed-inputs.md) · [Regenerate this file](tables.py)

Measured figures come from saved receipts. The separate shape check uses the published dimensions. Times are seconds unless the header gives another unit. A range runs from the smallest to the largest of four method orders on the same projections. A strict comparison uses unrounded nanoseconds paired within each order. The same four passes recur in several views of the data.

## Inputs

The two populations each use 64 last-cue columns per bank. Repeats refer to token prefixes within one population. Overlap counts prefixes shared with the previous population. Identical banks count byte matches at the same address after refresh, split between development and comparison. Even an identical bank is acquired afresh. The BF16 and packet columns cover every layer once.

| Model | Input | Maps | Banks | Repeats | Overlap | Truncated | Identical dev/held | BF16 bytes | Signed bytes |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Qwen2.5-0.5B | prior | 168 | 96 | 0 | 0 | 46 | – | 23,199,744 | 115,420 |
| Qwen2.5-0.5B | refresh | 168 | 96 | 0 | 0 | 42 | 1/0 | 23,199,744 | 115,049 |
| Pythia-160M | prior | 48 | 48 | 0 | 0 | 43 | – | 8,257,536 | 30,573 |
| Pythia-160M | refresh | 48 | 48 | 0 | 0 | 41 | 3/0 | 8,257,536 | 30,674 |
| Qwen2.5-7B | prior | 196 | 112 | 0 | 0 | 46 | – | 106,430,464 | 513,994 |
| Qwen2.5-7B | refresh | 196 | 112 | 0 | 0 | 42 | 1/0 | 106,430,464 | 515,110 |

### A check using dimensions alone

Sum the fixed-format capacity for every map reading the same bank. Compare that sum with the bytes for 64 original BF16 vectors counted once. This [shape check](../tc-overnight/shared/loss_sketch.py) predates the cost comparison. It needs no weights or activations. Count each bank once per architecture. Both populations have the same shapes. The last two columns identify the bank using the largest fraction of its input size. The comparison excludes common deployment fields.

| Model | Passes | Capacity B | Input B | Tightest bank | Capacity / input B |
| --- | --- | --- | --- | --- | --- |
| Qwen2.5-0.5B | 96/96 | 693,432 | 23,199,744 | gate_up | 21,060 / 114,688 |
| Pythia-160M | 48/48 | 189,840 | 8,257,536 | up | 6,771 / 98,304 |
| Qwen2.5-7B | 112/112 | 3,005,408 | 106,430,464 | gate_up | 80,726 / 458,752 |

For a single shared input of width 896, ten maps of 4,864 rows each need at most 105,300 B against 114,688 B. Eleven require a fixed allocation of 115,830 B. The guarantee ends there. A variable-length packet can still fit.

## Request mix

The triples count **infeasible / interior / unconstrained** budgets. A ceiling is interior when some mask fits but the first-loss winner without a constraint, including the tie rule, does not. Count each request once, before multiplying by methods or rotations. The repeated 64 requests include the first one. The separate boundary sequence probes each knot at equality and one loss tick to each side.

| Model | Input | Layers | Maps | Knots | First | All 64 | Maps ever interior | Boundary |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Qwen2.5-0.5B | prior | dev | 14 | 29 | 0 / 0 / 14 | 336 / 40 / 520 | 5 | 14 / 45 / 28 |
| Qwen2.5-0.5B | prior | hold | 154 | 511 | 0 / 9 / 145 | 3,696 / 688 / 5,472 | 74 | 154 / 1,071 / 308 |
| Qwen2.5-0.5B | refresh | dev | 14 | 40 | 0 / 1 / 13 | 360 / 16 / 520 | 1 | 14 / 78 / 28 |
| Qwen2.5-0.5B | refresh | hold | 154 | 493 | 13 / 5 / 136 | 3,736 / 152 / 5,968 | 15 | 154 / 1,017 / 308 |
| Pythia-160M | prior | dev | 8 | 24 | 0 / 1 / 7 | 192 / 24 / 296 | 2 | 8 / 48 / 16 |
| Pythia-160M | prior | hold | 40 | 143 | 0 / 4 / 36 | 960 / 264 / 1,336 | 26 | 40 / 309 / 80 |
| Pythia-160M | refresh | dev | 8 | 19 | 0 / 0 / 8 | 160 / 16 / 336 | 2 | 8 / 33 / 16 |
| Pythia-160M | refresh | hold | 40 | 145 | 3 / 2 / 35 | 976 / 88 / 1,496 | 8 | 40 / 315 / 80 |
| Qwen2.5-7B | prior | dev | 14 | 495 | 0 / 0 / 14 | 336 / 64 / 496 | 8 | 14 / 1,443 / 28 |
| Qwen2.5-7B | prior | hold | 182 | 4931 | 0 / 9 / 173 | 4,368 / 1,192 / 6,088 | 138 | 182 / 14,247 / 364 |
| Qwen2.5-7B | refresh | dev | 14 | 254 | 1 / 1 / 12 | 368 / 16 / 512 | 2 | 14 / 720 / 28 |
| Qwen2.5-7B | refresh | hold | 182 | 4867 | 15 / 12 / 155 | 4,336 / 432 / 6,880 | 48 | 182 / 14,055 / 364 |

## Development and comparison

Each entry names methods that beat **every other** applicable certified method in **all four** rotations. The numbers give the complete inclusive ranges of winning prefixes. A missing range means no break-even through 64 requests. Every priced method can also serve a mask. Float has no release guarantee.

The comparison below waives competitors' internal polling and reply encoding. The candidate pays both. The per-model sections give undiscounted component clocks and margins. The candidate also pays the conservative shared preparation charge below, including in comparisons with raw competitors. The stricter cross-model test uses the same candidate, contract and prefix on every held-out refresh.

| Model | Input | Layers | Fastest priced | Fastest mask |
| --- | --- | --- | --- | --- |
| Qwen2.5-0.5B | prior | dev | none | none |
| Qwen2.5-0.5B | prior | hold | `direct` 3-64 | `direct` 3-64 · `decision` 1 |
| Qwen2.5-0.5B | refresh | dev | none | none |
| Qwen2.5-0.5B | refresh | hold | `direct` 3-64 | `decision` 1-64 |
| Pythia-160M | prior | dev | none | none |
| Pythia-160M | prior | hold | none | none |
| Pythia-160M | refresh | dev | none | none |
| Pythia-160M | refresh | hold | none | none |
| Qwen2.5-7B | prior | dev | `global_price` 1 | `global` 1 |
| Qwen2.5-7B | prior | hold | `bounded_cost` 1 | `global` 1 |
| Qwen2.5-7B | refresh | dev | `global_price` 1-64 | `global` 1-64 |
| Qwen2.5-7B | refresh | hold | `bounded_cost` 1-64 | `global` 1-64 |

### Held-out refresh across all models

The first two results require a win against every applicable certified method with the same output. The next two ask only whether the indicated screen beat every full-precision production route in the five-method direct family. They do not establish superiority to another screen. The last column additionally gives direct controls the search, witness and other discounts described in the accounting notes.

| Screen | All, raw | All, free polls and encoding | Direct, raw | Direct, free polls and encoding | Direct, deeper discount |
| --- | --- | --- | --- | --- | --- |
| bounded_cost | none | none | none | none | none |
| bounded_price | none | none | none | none | none |
| global_price | none | none | none | none | none |
| decision | none | none | 1-64 | 1-64 | 1-64 |
| global | none | none | 1-64 | 1-64 | 1-64 |

## What went wrong without a certificate?

This retrospective check [recomputes both exact losses](analyze.py) for each different wrong mask from the floating control. It leaves the timing comparisons unchanged. Count every request, including repeats, once per pass. The figures are identical in all four orders.

The four categories are disjoint. **Refused** means the answer was infeasible even though some mask fit. **Over** means the returned mask violated the budget. **Dearer** means it fit but its first loss was too high. **Tie** means it achieved the optimum with a larger unsigned mask. Boundary calls deliberately test exact knots and their immediate neighbors. Their error frequencies do not estimate error rates on naturally occurring jobs.

| Model | Input | Set | Calls | Count | Refused | Over | Dearer | Tie |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Qwen2.5-0.5B | prior | dev | ordinary | 896 | 72 | 0 | 0 | 0 |
| Qwen2.5-0.5B | prior | dev | stress | 87 | 18 | 10 | 20 | 0 |
| Qwen2.5-0.5B | prior | hold | ordinary | 9856 | 712 | 0 | 0 | 0 |
| Qwen2.5-0.5B | prior | hold | stress | 1533 | 178 | 180 | 484 | 0 |
| Qwen2.5-0.5B | refresh | dev | ordinary | 896 | 16 | 0 | 0 | 0 |
| Qwen2.5-0.5B | refresh | dev | stress | 120 | 20 | 4 | 52 | 0 |
| Qwen2.5-0.5B | refresh | hold | ordinary | 9856 | 0 | 0 | 0 | 0 |
| Qwen2.5-0.5B | refresh | hold | stress | 1479 | 190 | 149 | 498 | 0 |
| Pythia-160M | prior | dev | ordinary | 512 | 16 | 0 | 0 | 0 |
| Pythia-160M | prior | dev | stress | 72 | 4 | 7 | 30 | 0 |
| Pythia-160M | prior | hold | ordinary | 2560 | 224 | 0 | 0 | 0 |
| Pythia-160M | prior | hold | stress | 429 | 56 | 36 | 158 | 0 |
| Pythia-160M | refresh | dev | ordinary | 512 | 8 | 0 | 0 | 0 |
| Pythia-160M | refresh | dev | stress | 57 | 8 | 4 | 22 | 0 |
| Pythia-160M | refresh | hold | ordinary | 2560 | 0 | 0 | 0 | 0 |
| Pythia-160M | refresh | hold | stress | 435 | 52 | 43 | 152 | 0 |
| Qwen2.5-7B | prior | dev | ordinary | 896 | 56 | 0 | 0 | 0 |
| Qwen2.5-7B | prior | dev | stress | 1485 | 14 | 308 | 360 | 0 |
| Qwen2.5-7B | prior | hold | ordinary | 11648 | 704 | 0 | 0 | 0 |
| Qwen2.5-7B | prior | hold | stress | 14793 | 176 | 2484 | 4718 | 0 |
| Qwen2.5-7B | refresh | dev | ordinary | 896 | 8 | 0 | 0 | 0 |
| Qwen2.5-7B | refresh | dev | stress | 762 | 14 | 83 | 328 | 0 |
| Qwen2.5-7B | refresh | hold | ordinary | 11648 | 0 | 0 | 0 | 0 |
| Qwen2.5-7B | refresh | hold | stress | 14601 | 198 | 2054 | 5428 | 0 |

## Preparation shared between projections

The worker finished each projection's 64 calls before the next projection. A later projection can need an activation conversion at its first request that a previous projection paid for only at a later request. Boundary probes run on a copy. [The audit](prefix.py) tracks first use of each half-bank's codes, exact digits and widened values, independently by method and rotation.

The measured columns are sums of the indicated portions of these complete runs. For every aggregate win or margin we also charge the candidate **the whole recorded preparation stage** whenever the prefix omits a conversion that it uses. This can include weight work. We also charge any unassigned time in that product chunk once, covering call overhead. We leave competing methods their lower charges. This bounds omitted components of the recorded bill. It does not predict the timing of a new isolated run. A 64-call total never needs the correction. The layer and family win counts use that endpoint.

| Model | Input | Set | Layer | Method | First producer | Prefixes affected | Largest extra ms in layer |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Qwen2.5-0.5B | refresh | hold | 22 | cost_first | q_proj | 1-2 | 0.163249 |
| Qwen2.5-0.5B | refresh | hold | 22 | bounded_price | q_proj | 1-2 | 0.848164 |
| Qwen2.5-0.5B | refresh | hold | 22 | global_price | q_proj | 1-2 | 0.792419 |
| Qwen2.5-7B | prior | dev | 0 | bounded_price | gate_proj | 1 | 0.439348 |
| Qwen2.5-7B | prior | dev | 0 | decision | gate_proj | 1 | 7.404238 |
| Qwen2.5-7B | prior | hold | 1 | bounded_price | gate_proj | 1 | 0.360018 |
| Qwen2.5-7B | prior | hold | 1 | decision | gate_proj | 1 | 7.229999 |
| Qwen2.5-7B | prior | hold | 1 | global | gate_proj | 1 | 7.367006 |
| Qwen2.5-7B | prior | hold | 1 | global_price | gate_proj | 1 | 0.381794 |
| Qwen2.5-7B | prior | hold | 6 | bounded_price | gate_proj | 1 | 0.105200 |
| Qwen2.5-7B | prior | hold | 6 | decision | gate_proj | 1 | 7.000186 |
| Qwen2.5-7B | prior | hold | 22 | global | gate_proj | 1 | 7.483741 |
| Qwen2.5-7B | prior | hold | 22 | global_price | gate_proj | 1 | 0.099825 |
| Qwen2.5-7B | refresh | hold | 3 | cost_first | gate_proj | 1-2 | 0.462706 |
| Qwen2.5-7B | refresh | hold | 3 | bounded_price | gate_proj | 1-2 | 6.938215 |
| Qwen2.5-7B | refresh | hold | 3 | global_price | gate_proj | 1-2 | 6.918519 |
| Qwen2.5-7B | refresh | hold | 16 | cost_first | q_proj | 1-2 | 0.482195 |
| Qwen2.5-7B | refresh | hold | 16 | bounded_price | q_proj | 1-2 | 6.962073 |
| Qwen2.5-7B | refresh | hold | 16 | global_price | q_proj | 1-2 | 6.653799 |
| Qwen2.5-7B | refresh | hold | 19 | cost_first | q_proj | 1-2 | 0.449890 |
| Qwen2.5-7B | refresh | hold | 19 | bounded_price | q_proj | 1-2 | 6.697655 |
| Qwen2.5-7B | refresh | hold | 19 | global_price | q_proj | 1-2 | 6.724327 |

## Qwen2.5-0.5B

### Measured reader clocks

Comparison layers only. Resident starts with authenticated files and includes reading and hashing each bank and weight, measured preparation, verification, optimization and delivery. The [prefix audit](#preparation-shared-between-projections) adds missing shared preparation to comparisons at shorter prefixes. Cold adds startup, outer polls, one complete refresh capture and acquisition of the earlier ceiling including an earlier capture when needed. The final column includes two complete cold services with their two captures and **one** ceiling acquisition. These are attributed sums. The wrapper ledger below reports observed job wall time separately.

| Method | Prior 1 | Prior 64 | Refresh 1 | Refresh 64 | Cold refresh 64 | Both inputs 64 |
| --- | --- | --- | --- | --- | --- | --- |
| direct | 4.6108–4.6189 | 4.6155–4.6236 | 4.5805–4.5993 | 4.5853–4.6040 | 33.1041–33.1229 | 64.5627–64.5893 |
| signed | 4.6310–4.6503 | 4.6357–4.6549 | 4.6138–4.6279 | 4.6184–4.6324 | 33.1373–33.1513 | 64.6160–64.6493 |
| cost_first | 5.0188–5.0335 | 5.0236–5.0382 | 4.9458–4.9845 | 4.9870–5.0265 | 33.5058–33.5453 | 65.3781–65.4266 |
| price_first | 4.9242–4.9342 | 5.4071–5.4147 | 4.8886–4.9154 | 5.3638–5.3928 | 33.8827–33.9117 | 66.1328–66.1695 |
| bounded_cost | 4.6622–4.6781 | 5.7905–5.8017 | 4.6167–4.6487 | 4.6217–4.6535 | 33.1406–33.1723 | 65.7812–65.8171 |
| bounded_price | 4.9671–4.9782 | 6.7446–6.7625 | 4.8772–4.8983 | 4.9584–4.9791 | 33.4773–33.4980 | 67.0712–67.1008 |
| decision | 3.6083–3.6166 | 5.7470–5.7602 | 3.5841–3.5923 | 3.5891–3.5973 | 32.1080–32.1162 | 64.7008–64.7195 |
| global | 3.6099–3.6249 | 5.7502–5.7682 | 3.5903–3.6019 | 3.5951–3.6069 | 32.1139–32.1257 | 64.7072–64.7337 |
| float | 3.6015–3.6148 | 3.6058–3.6191 | 3.5750–3.5879 | 3.5796–3.5925 | 32.0985–32.1113 | 62.5474–62.5735 |
| global_price | 4.9696–4.9940 | 6.7551–6.7795 | 4.8908–4.9165 | 4.9762–4.9979 | 33.4951–33.5168 | 67.0932–67.1393 |
| limited | 4.6120–4.6384 | 4.6257–4.6522 | 4.5802–4.5957 | 4.5941–4.6097 | 33.1130–33.1286 | 64.5908–64.6238 |

### Refreshed margins

Each cell is the range of **competitor minus screen** milliseconds over all four rotations and all 64 prefixes. Positive favors the screen. The discounted control pays no guard or delivery encoding. Deeper discounts waive search and eager setup outside the product call as specified below.

| Screen | All peers | Discounted peers | All direct | Discounted direct | Deeply discounted direct |
| --- | --- | --- | --- | --- | --- |
| bounded_cost | -61.22 to -24.72 | -62.30 to -25.40 | -61.22 to -24.72 | -62.30 to -25.40 | -100.95 to -63.65 |
| bounded_price | -375.10 to -293.07 | -376.21 to -293.74 | -375.10 to -293.07 | -376.21 to -293.74 | -416.59 to -326.66 |
| global_price | -396.85 to -311.33 | -397.90 to -312.00 | -396.85 to -311.33 | -397.90 to -312.00 | -437.67 to -350.39 |
| decision | +4.58 to +12.34 | +3.17 to +11.19 | +995.95 to +1010.91 | +994.88 to +1010.10 | +956.22 to +970.69 |
| global | -12.34 to -4.58 | -12.93 to -5.17 | +983.67 to +1006.05 | +982.59 to +1005.18 | +943.94 to +965.74 |

### Growth with reuse

Here the cells give **mean resident time over four rotations**. These are the planned reporting prefixes. All 64 prefixes enter the comparisons.

| Method | 1 | 2 | 4 | 8 | 16 | 32 | 64 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| direct | 4.5920 | 4.5923 | 4.5926 | 4.5934 | 4.5939 | 4.5949 | 4.5968 |
| signed | 4.6213 | 4.6215 | 4.6218 | 4.6225 | 4.6230 | 4.6240 | 4.6259 |
| cost_first | 4.9603 | 4.9606 | 4.9981 | 4.9988 | 4.9993 | 5.0003 | 5.0022 |
| price_first | 4.8998 | 4.9606 | 5.1938 | 5.3745 | 5.3751 | 5.3761 | 5.3780 |
| bounded_cost | 4.6332 | 4.6335 | 4.6339 | 4.6348 | 4.6353 | 4.6362 | 4.6381 |
| bounded_price | 4.8855 | 4.8994 | 4.9459 | 4.9627 | 4.9633 | 4.9643 | 4.9663 |
| decision | 3.5871 | 3.5874 | 3.5879 | 3.5889 | 3.5894 | 3.5903 | 3.5922 |
| global | 3.5952 | 3.5955 | 3.5959 | 3.5969 | 3.5973 | 3.5983 | 3.6001 |
| float | 3.5802 | 3.5804 | 3.5807 | 3.5814 | 3.5819 | 3.5829 | 3.5847 |
| global_price | 4.9075 | 4.9212 | 4.9692 | 4.9857 | 4.9863 | 4.9873 | 4.9892 |
| limited | 4.5898 | 4.5901 | 4.5995 | 4.6002 | 4.6007 | 4.6017 | 4.6036 |

### What changes if both populations need service?

Pair the same rotation, method and prefix on the two populations. A win at a prefix requires a shorter combined clock than **every one of the same five direct methods** in all rotations. Give the direct methods their guard and encoding discounts and let each candidate pay the extra preparation charge. The prior and refreshed schedules use the same previous minimum. The model captures, prior ceiling and input reads apply equally. The final column allows a different best direct method on each population.

| Screen | Prior only | Refresh only | Both, one direct method | Both, best per input |
| --- | --- | --- | --- | --- |
| bounded_cost | none | none | none | none |
| bounded_price | none | none | none | none |
| global_price | none | none | none | none |
| decision | 1 | 1-64 | 1 | 1 |
| global | 1 | 1-64 | 1 | 1 |

### Where the screen loses

A layer or family counts as a win only when that screen beats the indicated pool in all four orders at request 64, under the free-poll and free-encoding comparison. Each family is a projection name, aggregated over the comparison layers. A shared bank is still prepared by its first consumer. Common input reads cancel from each comparison.

| Screen | Layers vs all | Families vs all | Layers vs direct | Families vs direct | Families without a direct win |
| --- | --- | --- | --- | --- | --- |
| bounded_cost | 6/22 | 1/7 | 6/22 | 1/7 | q_proj, k_proj, v_proj, o_proj, gate_proj, up_proj |
| bounded_price | 0/22 | 0/7 | 1/22 | 0/7 | q_proj, k_proj, v_proj, o_proj, gate_proj, up_proj, down_proj |
| global_price | 0/22 | 0/7 | 1/22 | 0/7 | q_proj, k_proj, v_proj, o_proj, gate_proj, up_proj, down_proj |
| decision | 9/22 | 2/7 | 22/22 | 7/7 | none |
| global | 1/22 | 1/7 | 22/22 | 7/7 | none |

### Exact fallback and the floating control

Count once per comparison map. An internal cap means the provisional screen stopped and asked for exact work. New boundary fallback counts only a switch after request 64. The boundary clock includes all checks on that route's saved hot state. Independent comparison and result logging are outside the delivery clocks.

| Method | Prior falls | New at boundary | Refresh falls | Internal caps | New at boundary | Prior boundary s | Refresh boundary s |
| --- | --- | --- | --- | --- | --- | --- | --- |
| direct | 0 | 0 | 0 | 0 | 0 | 0.0018–0.0018 | 0.0019–0.0019 |
| signed | 0 | 0 | 0 | 0 | 0 | 0.0018–0.0019 | 0.0019–0.0019 |
| cost_first | 0 | 0 | 0 | 0 | 0 | 0.0018–0.0018 | 0.0038–0.0041 |
| price_first | 0 | 0 | 0 | 0 | 0 | 0.0019–0.0019 | 0.0019–0.0020 |
| bounded_cost | 154 | 0 | 0 | 0 | 154 | 0.0019–0.0019 | 1.1047–1.1178 |
| bounded_price | 154 | 0 | 0 | 0 | 154 | 0.0019–0.0020 | 1.7499–1.7667 |
| decision | 154 | 0 | 0 | 0 | 154 | 0.0017–0.0018 | 2.0881–2.0994 |
| global | 154 | 0 | 0 | 0 | 154 | 0.0018–0.0018 | 2.0940–2.1036 |
| float | 0 | 0 | 0 | 0 | 0 | 0.0016–0.0016 | 0.0016–0.0017 |
| global_price | 154 | 0 | 0 | 0 | 154 | 0.0019–0.0020 | 1.7528–1.7689 |
| limited | 0 | 0 | 0 | 0 | 0 | 0.0018–0.0018 | 0.0019–0.0020 |

| Input | Float errors on ordinary requests per pass | Errors on boundary requests per pass |
| --- | --- | --- |
| prior | 712, 712, 712, 712 | 842, 842, 842, 842 |
| refresh | 0, 0, 0, 0 | 837, 837, 837, 837 |

### Work and state

These are per-pass means on the 64 ordinary refreshed requests. Split and widen include source checks. Code includes actual quantizer selection and code checks. The original, encoded and reduction columns include retries as separate work. The wide column charges arbitrary-width arithmetic. Solve includes witness checks and any gate. Product and solve times are inside the full clocks above. An internal poll can overlap a component.

| Method | Split + widen | Code | Original | Packing + encoded | Reduction | Wide | Search and test | Table I/O | Hits |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| direct | 0.3271 | 1.5482 | 0.9296 | 0.1543 | 0.3935 | 0.2276 | 0.0131 | 0.0000 | 8624 |
| signed | 0.3270 | 1.5475 | 0.9291 | 0.1591 | 0.3941 | 0.2266 | 0.0112 | 0.0278 | 8624 |
| cost_first | 0.3260 | 1.5511 | 1.0850 | 0.1911 | 0.4720 | 0.3514 | 0.0137 | 0.0000 | 8624 |
| price_first | 0.3272 | 1.5513 | 1.0923 | 0.2180 | 0.6383 | 0.5193 | 0.0128 | 0.0000 | 8624 |
| bounded_cost | 0.4681 | 1.5487 | 0.9648 | 0.2006 | 0.2722 | 0.1754 | 0.0257 | 0.0000 | 8624 |
| bounded_price | 0.4656 | 1.5403 | 1.2960 | 0.2193 | 0.2765 | 0.1746 | 0.0086 | 0.0000 | 8624 |
| decision | 0.1168 | 1.5406 | 0.7557 | 0.1434 | 0.0504 | 0.0000 | 0.0082 | 0.0000 | 8624 |
| global | 0.1155 | 1.5392 | 0.7542 | 0.1436 | 0.0509 | 0.0000 | 0.0199 | 0.0000 | 8624 |
| float | 0.1164 | 1.5398 | 0.7556 | 0.1434 | 0.0253 | 0.0000 | 0.0126 | 0.0000 | 8624 |
| global_price | 0.4691 | 1.5387 | 1.2940 | 0.2256 | 0.2819 | 0.1747 | 0.0203 | 0.0000 | 8624 |
| limited | 0.3289 | 1.5482 | 0.9289 | 0.1519 | 0.3932 | 0.2268 | 0.0222 | 0.0000 | 8624 |

Array and Python payloads below are bytes. The peak array columns are maxima over visits, excluding borrowed arrays. The other columns sum stand-alone service states at 64 requests in the first rotation, as if retained together. BF16 columns count the underlying source data still needed for a possible later fallback, including each shared input only once. Borrowed FP32 weights and prepared arrays are separate. Python sizes include the cache and packet objects and depend on the runtime. Do not add packet and cached byte strings to them.

| Method | Peak W map | Peak X layer | BF16 X | BF16 W | Borrowed W | Prepared W | Python | Packet | Memo |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| direct | 78,621,696 | 8,223,744 | 0 | 0 | 0 | 0 | 450,011 | 0 | 56,321 |
| signed | 78,621,696 | 8,223,744 | 0 | 0 | 0 | 0 | 560,686 | 105,593 | 56,321 |
| cost_first | 78,621,696 | 8,223,744 | 114,688 | 1,605,632 | 3,211,264 | 14,482,944 | 472,575 | 0 | 56,321 |
| price_first | 79,866,880 | 8,223,744 | 0 | 0 | 0 | 0 | 483,587 | 0 | 56,321 |
| bounded_cost | 113,486,848 | 12,090,368 | 21,266,432 | 656,015,360 | 1,312,030,720 | 8,538,235,904 | 3,024,747 | 0 | 56,321 |
| bounded_price | 114,732,032 | 12,090,368 | 21,266,432 | 656,015,360 | 1,312,030,720 | 8,600,143,616 | 1,152,375 | 0 | 56,321 |
| decision | 43,698,176 | 4,354,048 | 21,266,432 | 656,015,360 | 1,312,030,720 | 3,286,767,616 | 1,059,398 | 0 | 4,372 |
| global | 43,698,176 | 4,354,048 | 21,266,432 | 656,015,360 | 1,312,030,720 | 3,286,767,616 | 530,330 | 0 | 4,372 |
| float | 43,698,176 | 4,354,048 | 0 | 0 | 0 | 0 | 398,062 | 0 | 4,372 |
| global_price | 114,732,032 | 12,090,368 | 21,266,432 | 656,015,360 | 1,312,030,720 | 8,600,143,616 | 628,263 | 0 | 56,321 |
| limited | 78,621,696 | 8,223,744 | 0 | 0 | 0 | 0 | 450,011 | 0 | 56,321 |

## Pythia-160M

### Measured reader clocks

Comparison layers only. Resident starts with authenticated files and includes reading and hashing each bank and weight, measured preparation, verification, optimization and delivery. The [prefix audit](#preparation-shared-between-projections) adds missing shared preparation to comparisons at shorter prefixes. Cold adds startup, outer polls, one complete refresh capture and acquisition of the earlier ceiling including an earlier capture when needed. The final column includes two complete cold services with their two captures and **one** ceiling acquisition. These are attributed sums. The wrapper ledger below reports observed job wall time separately.

| Method | Prior 1 | Prior 64 | Refresh 1 | Refresh 64 | Cold refresh 64 | Both inputs 64 |
| --- | --- | --- | --- | --- | --- | --- |
| direct | 1.0679–1.0800 | 1.0692–1.0813 | 1.0700–1.0846 | 1.0714–1.0859 | 24.4364–24.4509 | 25.6678–25.6944 |
| signed | 1.0734–1.0861 | 1.0747–1.0874 | 1.0759–1.0893 | 1.0772–1.0906 | 24.4422–24.4556 | 25.6791–25.7052 |
| cost_first | 1.1122–1.1253 | 1.1136–1.1266 | 1.1063–1.1247 | 1.1132–1.1317 | 24.4782–24.4967 | 25.7540–25.7839 |
| price_first | 1.1061–1.1124 | 1.1560–1.1668 | 1.1038–1.1138 | 1.1568–1.1699 | 24.5218–24.5349 | 25.8400–25.8637 |
| bounded_cost | 1.1098–1.1204 | 1.2810–1.2977 | 1.1076–1.1268 | 1.1089–1.1281 | 24.4739–24.4932 | 25.9171–25.9519 |
| bounded_price | 1.1703–1.1824 | 1.4591–1.4797 | 1.1572–1.1756 | 1.1775–1.1961 | 24.5425–24.5611 | 26.1699–26.2030 |
| decision | 0.9413–0.9472 | 1.3012–1.3276 | 0.9491–0.9547 | 0.9505–0.9561 | 24.3155–24.3211 | 25.7793–25.8108 |
| global | 0.9395–0.9444 | 1.3050–1.3150 | 0.9464–0.9531 | 0.9477–0.9545 | 24.3127–24.3195 | 25.7848–25.7961 |
| float | 0.9361–0.9398 | 0.9374–0.9410 | 0.9439–0.9510 | 0.9451–0.9523 | 24.3101–24.3173 | 25.4112–25.4175 |
| global_price | 1.1613–1.1880 | 1.4522–1.4858 | 1.1632–1.1796 | 1.1834–1.2000 | 24.5484–24.5650 | 26.1627–26.2129 |
| limited | 1.0666–1.0822 | 1.0700–1.0856 | 1.0686–1.0868 | 1.0720–1.0903 | 24.4370–24.4553 | 25.6692–25.7030 |

### Refreshed margins

Each cell is the range of **competitor minus screen** milliseconds over all four rotations and all 64 prefixes. Positive favors the screen. The discounted control pays no guard or delivery encoding. Deeper discounts waive search and eager setup outside the product call as specified below.

| Screen | All peers | Discounted peers | All direct | Discounted direct | Deeply discounted direct |
| --- | --- | --- | --- | --- | --- |
| bounded_cost | -48.17 to -37.53 | -48.38 to -37.78 | -48.17 to -37.53 | -48.38 to -37.78 | -56.65 to -43.43 |
| bounded_price | -110.98 to -87.71 | -111.27 to -87.90 | -110.98 to -87.71 | -111.27 to -87.90 | -120.38 to -94.06 |
| global_price | -114.83 to -87.22 | -115.12 to -87.41 | -114.83 to -87.22 | -115.12 to -87.41 | -124.22 to -95.51 |
| decision | -6.89 to +3.85 | -7.26 to +3.48 | +119.48 to +129.91 | +119.30 to +129.72 | +114.01 to +122.05 |
| global | -3.85 to +6.89 | -4.02 to +6.76 | +122.21 to +135.97 | +122.03 to +135.68 | +116.19 to +126.66 |

### Growth with reuse

Here the cells give **mean resident time over four rotations**. These are the planned reporting prefixes. All 64 prefixes enter the comparisons.

| Method | 1 | 2 | 4 | 8 | 16 | 32 | 64 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| direct | 1.0775 | 1.0776 | 1.0777 | 1.0779 | 1.0780 | 1.0783 | 1.0789 |
| signed | 1.0830 | 1.0831 | 1.0832 | 1.0834 | 1.0835 | 1.0838 | 1.0843 |
| cost_first | 1.1177 | 1.1178 | 1.1235 | 1.1237 | 1.1239 | 1.1241 | 1.1247 |
| price_first | 1.1108 | 1.1320 | 1.1603 | 1.1649 | 1.1650 | 1.1653 | 1.1658 |
| bounded_cost | 1.1211 | 1.1211 | 1.1212 | 1.1215 | 1.1216 | 1.1219 | 1.1224 |
| bounded_price | 1.1666 | 1.1718 | 1.1814 | 1.1858 | 1.1860 | 1.1863 | 1.1869 |
| decision | 0.9507 | 0.9508 | 0.9509 | 0.9511 | 0.9513 | 0.9515 | 0.9521 |
| global | 0.9497 | 0.9497 | 0.9499 | 0.9501 | 0.9502 | 0.9505 | 0.9510 |
| float | 0.9466 | 0.9466 | 0.9467 | 0.9469 | 0.9470 | 0.9473 | 0.9478 |
| global_price | 1.1686 | 1.1738 | 1.1833 | 1.1877 | 1.1879 | 1.1882 | 1.1888 |
| limited | 1.0783 | 1.0783 | 1.0806 | 1.0808 | 1.0809 | 1.0812 | 1.0817 |

### What changes if both populations need service?

Pair the same rotation, method and prefix on the two populations. A win at a prefix requires a shorter combined clock than **every one of the same five direct methods** in all rotations. Give the direct methods their guard and encoding discounts and let each candidate pay the extra preparation charge. The prior and refreshed schedules use the same previous minimum. The model captures, prior ceiling and input reads apply equally. The final column allows a different best direct method on each population.

| Screen | Prior only | Refresh only | Both, one direct method | Both, best per input |
| --- | --- | --- | --- | --- |
| bounded_cost | none | none | none | none |
| bounded_price | none | none | none | none |
| global_price | none | none | none | none |
| decision | 1 | 1-64 | 1 | 1 |
| global | 1 | 1-64 | 1 | 1 |

### Where the screen loses

A layer or family counts as a win only when that screen beats the indicated pool in all four orders at request 64, under the free-poll and free-encoding comparison. Each family is a projection name, aggregated over the comparison layers. A shared bank is still prepared by its first consumer. Common input reads cancel from each comparison.

| Screen | Layers vs all | Families vs all | Layers vs direct | Families vs direct | Families without a direct win |
| --- | --- | --- | --- | --- | --- |
| bounded_cost | 0/10 | 0/4 | 0/10 | 0/4 | query_key_value, dense, dense_h_to_4h, dense_4h_to_h |
| bounded_price | 0/10 | 0/4 | 0/10 | 0/4 | query_key_value, dense, dense_h_to_4h, dense_4h_to_h |
| global_price | 0/10 | 0/4 | 0/10 | 0/4 | query_key_value, dense, dense_h_to_4h, dense_4h_to_h |
| decision | 1/10 | 0/4 | 10/10 | 4/4 | none |
| global | 0/10 | 0/4 | 10/10 | 4/4 | none |

### Exact fallback and the floating control

Count once per comparison map. An internal cap means the provisional screen stopped and asked for exact work. New boundary fallback counts only a switch after request 64. The boundary clock includes all checks on that route's saved hot state. Independent comparison and result logging are outside the delivery clocks.

| Method | Prior falls | New at boundary | Refresh falls | Internal caps | New at boundary | Prior boundary s | Refresh boundary s |
| --- | --- | --- | --- | --- | --- | --- | --- |
| direct | 0 | 0 | 0 | 0 | 0 | 0.0005–0.0005 | 0.0006–0.0006 |
| signed | 0 | 0 | 0 | 0 | 0 | 0.0005–0.0005 | 0.0006–0.0006 |
| cost_first | 0 | 0 | 0 | 0 | 0 | 0.0005–0.0005 | 0.0020–0.0020 |
| price_first | 0 | 0 | 0 | 0 | 0 | 0.0005–0.0005 | 0.0006–0.0006 |
| bounded_cost | 40 | 0 | 0 | 0 | 40 | 0.0006–0.0006 | 0.1757–0.1876 |
| bounded_price | 40 | 0 | 0 | 0 | 40 | 0.0006–0.0006 | 0.2898–0.3011 |
| decision | 40 | 0 | 0 | 0 | 40 | 0.0005–0.0005 | 0.3524–0.3746 |
| global | 40 | 0 | 0 | 0 | 40 | 0.0005–0.0005 | 0.3593–0.3729 |
| float | 0 | 0 | 0 | 0 | 0 | 0.0004–0.0004 | 0.0005–0.0005 |
| global_price | 40 | 0 | 0 | 0 | 40 | 0.0006–0.0006 | 0.2947–0.2975 |
| limited | 0 | 0 | 0 | 0 | 0 | 0.0005–0.0006 | 0.0006–0.0006 |

| Input | Float errors on ordinary requests per pass | Errors on boundary requests per pass |
| --- | --- | --- |
| prior | 224, 224, 224, 224 | 250, 250, 250, 250 |
| refresh | 0, 0, 0, 0 | 247, 247, 247, 247 |

### Work and state

These are per-pass means on the 64 ordinary refreshed requests. Split and widen include source checks. Code includes actual quantizer selection and code checks. The original, encoded and reduction columns include retries as separate work. The wide column charges arbitrary-width arithmetic. Solve includes witness checks and any gate. Product and solve times are inside the full clocks above. An internal poll can overlap a component.

| Method | Split + widen | Code | Original | Packing + encoded | Reduction | Wide | Search and test | Table I/O | Hits |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| direct | 0.0687 | 0.3394 | 0.1638 | 0.0331 | 0.0821 | 0.0000 | 0.0034 | 0.0000 | 2240 |
| signed | 0.0681 | 0.3391 | 0.1637 | 0.0332 | 0.0820 | 0.0000 | 0.0028 | 0.0073 | 2240 |
| cost_first | 0.0685 | 0.3400 | 0.1871 | 0.0396 | 0.0957 | 0.0000 | 0.0033 | 0.0000 | 2240 |
| price_first | 0.0694 | 0.3401 | 0.1888 | 0.0453 | 0.1264 | 0.0000 | 0.0036 | 0.0000 | 2240 |
| bounded_cost | 0.0974 | 0.3408 | 0.1841 | 0.0506 | 0.0564 | 0.0000 | 0.0062 | 0.0000 | 2240 |
| bounded_price | 0.0927 | 0.3370 | 0.2541 | 0.0530 | 0.0602 | 0.0000 | 0.0021 | 0.0000 | 2240 |
| decision | 0.0189 | 0.3371 | 0.1635 | 0.0322 | 0.0127 | 0.0000 | 0.0020 | 0.0000 | 2240 |
| global | 0.0180 | 0.3367 | 0.1629 | 0.0306 | 0.0127 | 0.0000 | 0.0046 | 0.0000 | 2240 |
| float | 0.0190 | 0.3371 | 0.1634 | 0.0327 | 0.0063 | 0.0000 | 0.0032 | 0.0000 | 2240 |
| global_price | 0.0941 | 0.3362 | 0.2537 | 0.0511 | 0.0613 | 0.0000 | 0.0047 | 0.0000 | 2240 |
| limited | 0.0701 | 0.3394 | 0.1637 | 0.0324 | 0.0820 | 0.0000 | 0.0054 | 0.0000 | 2240 |

Array and Python payloads below are bytes. The peak array columns are maxima over visits, excluding borrowed arrays. The other columns sum stand-alone service states at 64 requests in the first rotation, as if retained together. BF16 columns count the underlying source data still needed for a possible later fallback, including each shared input only once. Borrowed FP32 weights and prepared arrays are separate. Python sizes include the cache and packet objects and depend on the runtime. Do not add packet and cached byte strings to them.

| Method | Peak W map | Peak X layer | BF16 X | BF16 W | Borrowed W | Prepared W | Python | Packet | Memo |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| direct | 42,577,920 | 5,856,256 | 0 | 0 | 0 | 0 | 121,732 | 0 | 14,484 |
| signed | 42,577,920 | 5,856,256 | 0 | 0 | 0 | 0 | 148,862 | 25,810 | 14,484 |
| cost_first | 42,577,920 | 5,856,256 | 98,304 | 1,179,648 | 2,359,296 | 10,644,480 | 132,308 | 0 | 14,484 |
| price_first | 43,364,352 | 5,856,256 | 0 | 0 | 0 | 0 | 130,788 | 0 | 14,484 |
| bounded_cost | 61,452,288 | 8,608,768 | 6,881,280 | 141,557,760 | 283,115,520 | 1,842,739,200 | 763,448 | 0 | 14,484 |
| bounded_price | 62,238,720 | 8,608,768 | 6,881,280 | 141,557,760 | 283,115,520 | 1,850,790,912 | 187,876 | 0 | 14,484 |
| decision | 23,666,688 | 3,100,672 | 6,881,280 | 141,557,760 | 283,115,520 | 709,447,680 | 163,472 | 0 | 1,044 |
| global | 23,666,688 | 3,100,672 | 6,881,280 | 141,557,760 | 283,115,520 | 709,447,680 | 138,276 | 0 | 1,044 |
| float | 23,666,688 | 3,100,672 | 0 | 0 | 0 | 0 | 108,292 | 0 | 1,044 |
| global_price | 62,238,720 | 8,608,768 | 6,881,280 | 141,557,760 | 283,115,520 | 1,850,790,912 | 164,132 | 0 | 14,484 |
| limited | 42,577,920 | 5,856,256 | 0 | 0 | 0 | 0 | 121,732 | 0 | 14,484 |

## Qwen2.5-7B

### Measured reader clocks

Comparison layers only. Resident starts with authenticated files and includes reading and hashing each bank and weight, measured preparation, verification, optimization and delivery. The [prefix audit](#preparation-shared-between-projections) adds missing shared preparation to comparisons at shorter prefixes. Cold adds startup, outer polls, one complete refresh capture and acquisition of the earlier ceiling including an earlier capture when needed. The final column includes two complete cold services with their two captures and **one** ceiling acquisition. These are attributed sums. The wrapper ledger below reports observed job wall time separately.

| Method | Prior 1 | Prior 64 | Refresh 1 | Refresh 64 | Cold refresh 64 | Both inputs 64 |
| --- | --- | --- | --- | --- | --- | --- |
| direct | 125.2262–125.8396 | 125.2326–125.8458 | 127.3182–128.2361 | 127.3244–128.2423 | 1048.1575–1049.0754 | 1173.8071–1174.8171 |
| signed | 125.2694–125.6056 | 125.2759–125.6119 | 127.5120–127.7626 | 127.5182–127.7687 | 1048.3514–1048.6019 | 1174.0062–1174.5507 |
| cost_first | 138.6102–141.0573 | 138.6171–141.0642 | 136.1930–136.8468 | 140.3807–141.0652 | 1061.2138–1061.8983 | 1200.2099–1203.3414 |
| price_first | 137.2654–139.1876 | 161.9425–164.1909 | 142.0508–142.3812 | 166.2670–166.6640 | 1087.1002–1087.4972 | 1249.4216–1251.9698 |
| bounded_cost | 111.2063–112.0253 | 151.9230–153.2571 | 110.9929–112.1549 | 110.9994–112.1613 | 1031.8325–1032.9944 | 1184.1344–1185.6942 |
| bounded_price | 121.6696–124.5195 | 172.7178–177.2325 | 116.5333–117.2370 | 121.5256–122.8535 | 1042.3587–1043.6866 | 1215.4555–1220.3083 |
| decision | 90.1876–91.0839 | 144.7283–145.8777 | 89.1931–89.3917 | 89.2074–89.4059 | 1010.0405–1010.2391 | 1155.1477–1156.3476 |
| global | 81.2754–81.7266 | 145.3655–146.4629 | 78.2179–78.4106 | 81.5141–81.6589 | 1002.3473–1002.4921 | 1148.0917–1149.2458 |
| float | 76.0156–76.4339 | 76.0215–76.4399 | 75.6717–75.9127 | 75.6775–75.9185 | 996.5107–996.7517 | 1072.9111–1073.3867 |
| global_price | 119.0042–119.6106 | 177.5957–178.2757 | 113.0390–113.4797 | 121.6859–122.1065 | 1042.5191–1042.9396 | 1220.5297–1221.1737 |
| limited | 125.3486–125.5606 | 125.5268–125.7389 | 127.3007–127.5894 | 127.4755–127.7637 | 1048.3086–1048.5968 | 1174.2763–1174.5463 |

### Refreshed margins

Each cell is the range of **competitor minus screen** milliseconds over all four rotations and all 64 prefixes. Positive favors the screen. The discounted control pays no guard or delivery encoding. Deeper discounts waive search and eager setup outside the product call as specified below.

| Screen | All peers | Discounted peers | All direct | Discounted direct | Deeply discounted direct |
| --- | --- | --- | --- | --- | --- |
| bounded_cost | +1324.87 to +10638.73 | +1036.60 to +10552.88 | +15402.57 to +16473.79 | +15274.07 to +16314.25 | +14796.21 to +15763.26 |
| bounded_price | -10692.20 to -5102.02 | -10780.06 to -5189.35 | +4878.32 to +10747.08 | +4711.56 to +10702.72 | +4104.03 to +10202.62 |
| global_price | -10764.70 to -1345.02 | -10808.94 to -1432.36 | +5582.95 to +14241.81 | +5451.80 to +14197.45 | +4820.90 to +13697.35 |
| decision | -11071.55 to -7596.33 | -11116.49 to -7686.52 | +38055.74 to +38331.16 | +38011.29 to +38190.50 | +37504.02 to +37560.26 |
| global | +7596.33 to +11071.55 | +7549.49 to +10932.14 | +45810.09 to +49236.21 | +45728.62 to +49107.80 | +45151.43 to +48630.73 |

### Growth with reuse

Here the cells give **mean resident time over four rotations**. These are the planned reporting prefixes. All 64 prefixes enter the comparisons.

| Method | 1 | 2 | 4 | 8 | 16 | 32 | 64 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| direct | 127.6556 | 127.6559 | 127.6565 | 127.6575 | 127.6582 | 127.6594 | 127.6618 |
| signed | 127.6024 | 127.6028 | 127.6033 | 127.6043 | 127.6050 | 127.6062 | 127.6085 |
| cost_first | 136.6270 | 136.6276 | 140.8353 | 140.8363 | 140.8370 | 140.8383 | 140.8407 |
| price_first | 142.1761 | 147.8143 | 161.4441 | 166.4657 | 166.4665 | 166.4678 | 166.4703 |
| bounded_cost | 111.3585 | 111.3589 | 111.3595 | 111.3607 | 111.3613 | 111.3626 | 111.3648 |
| bounded_price | 116.8165 | 116.9601 | 121.7891 | 121.9728 | 121.9736 | 121.9749 | 121.9774 |
| decision | 89.2684 | 89.2702 | 89.2729 | 89.2784 | 89.2791 | 89.2803 | 89.2827 |
| global | 78.3097 | 78.3105 | 81.5819 | 81.5839 | 81.5845 | 81.5856 | 81.5879 |
| float | 75.8002 | 75.8005 | 75.8011 | 75.8020 | 75.8026 | 75.8038 | 75.8060 |
| global_price | 113.2335 | 113.4861 | 120.9498 | 121.8668 | 121.8675 | 121.8688 | 121.8712 |
| limited | 127.4524 | 127.4528 | 127.6219 | 127.6229 | 127.6235 | 127.6248 | 127.6271 |

### What changes if both populations need service?

Pair the same rotation, method and prefix on the two populations. A win at a prefix requires a shorter combined clock than **every one of the same five direct methods** in all rotations. Give the direct methods their guard and encoding discounts and let each candidate pay the extra preparation charge. The prior and refreshed schedules use the same previous minimum. The model captures, prior ceiling and input reads apply equally. The final column allows a different best direct method on each population.

| Screen | Prior only | Refresh only | Both, one direct method | Both, best per input |
| --- | --- | --- | --- | --- |
| bounded_cost | 1 | 1-64 | 1 | 1 |
| bounded_price | 1 | 1-64 | 1 | 1 |
| global_price | 1 | 1-64 | 1 | 1 |
| decision | 1 | 1-64 | 1-64 | 1-64 |
| global | 1 | 1-64 | 1-64 | 1-64 |

### Where the screen loses

A layer or family counts as a win only when that screen beats the indicated pool in all four orders at request 64, under the free-poll and free-encoding comparison. Each family is a projection name, aggregated over the comparison layers. A shared bank is still prepared by its first consumer. Common input reads cancel from each comparison.

| Screen | Layers vs all | Families vs all | Layers vs direct | Families vs direct | Families without a direct win |
| --- | --- | --- | --- | --- | --- |
| bounded_cost | 24/26 | 2/7 | 24/26 | 2/7 | q_proj, v_proj, o_proj, gate_proj, up_proj |
| bounded_price | 0/26 | 0/7 | 9/26 | 1/7 | q_proj, k_proj, v_proj, o_proj, gate_proj, up_proj |
| global_price | 0/26 | 0/7 | 10/26 | 1/7 | q_proj, k_proj, v_proj, o_proj, gate_proj, up_proj |
| decision | 3/26 | 3/7 | 24/26 | 5/7 | gate_proj, up_proj |
| global | 18/26 | 2/7 | 25/26 | 7/7 | none |

### Exact fallback and the floating control

Count once per comparison map. An internal cap means the provisional screen stopped and asked for exact work. New boundary fallback counts only a switch after request 64. The boundary clock includes all checks on that route's saved hot state. Independent comparison and result logging are outside the delivery clocks.

| Method | Prior falls | New at boundary | Refresh falls | Internal caps | New at boundary | Prior boundary s | Refresh boundary s |
| --- | --- | --- | --- | --- | --- | --- | --- |
| direct | 0 | 0 | 0 | 0 | 0 | 0.0174–0.0177 | 0.0172–0.0173 |
| signed | 0 | 0 | 0 | 0 | 0 | 0.0174–0.0176 | 0.0171–0.0173 |
| cost_first | 0 | 0 | 0 | 0 | 0 | 0.0175–0.0179 | 0.0173–0.0175 |
| price_first | 0 | 0 | 0 | 0 | 0 | 0.0175–0.0176 | 0.0173–0.0174 |
| bounded_cost | 182 | 0 | 1 | 0 | 181 | 0.0180–0.0181 | 42.4370–43.8790 |
| bounded_price | 182 | 0 | 37 | 36 | 145 | 0.0180–0.0181 | 53.7774–56.5127 |
| decision | 182 | 0 | 37 | 36 | 145 | 0.0161–0.0164 | 57.8117–58.4376 |
| global | 182 | 0 | 5 | 0 | 177 | 0.0162–0.0165 | 65.9146–66.3032 |
| float | 0 | 0 | 0 | 0 | 0 | 0.0151–0.0153 | 0.0152–0.0152 |
| global_price | 182 | 0 | 5 | 0 | 177 | 0.0179–0.0183 | 59.9870–60.1980 |
| limited | 0 | 0 | 0 | 0 | 0 | 0.0172–0.0174 | 0.0169–0.0171 |

| Input | Float errors on ordinary requests per pass | Errors on boundary requests per pass |
| --- | --- | --- |
| prior | 704, 704, 704, 704 | 7378, 7378, 7378, 7378 |
| refresh | 0, 0, 0, 0 | 7680, 7680, 7680, 7680 |

### Work and state

These are per-pass means on the 64 ordinary refreshed requests. Split and widen include source checks. Code includes actual quantizer selection and code checks. The original, encoded and reduction columns include retries as separate work. The wide column charges arbitrary-width arithmetic. Solve includes witness checks and any gate. Product and solve times are inside the full clocks above. An internal poll can overlap a component.

| Method | Split + widen | Code | Original | Packing + encoded | Reduction | Wide | Search and test | Table I/O | Hits |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| direct | 6.1403 | 27.7776 | 22.0403 | 3.0430 | 4.9468 | 34.5590 | 0.1924 | 0.0000 | 10192 |
| signed | 6.1125 | 27.7663 | 21.9339 | 3.0449 | 4.9561 | 34.5433 | 0.1678 | 0.1062 | 10192 |
| cost_first | 6.1019 | 27.7646 | 29.1164 | 4.1692 | 7.0430 | 37.3362 | 0.1902 | 0.0000 | 10192 |
| price_first | 6.1086 | 27.7628 | 29.0819 | 4.5202 | 10.2047 | 59.3986 | 0.1870 | 0.0000 | 10192 |
| bounded_cost | 8.2987 | 27.6731 | 23.4101 | 4.3041 | 3.8061 | 14.9306 | 0.3434 | 0.0000 | 10192 |
| bounded_price | 8.2467 | 27.5956 | 32.4227 | 5.0110 | 4.7231 | 14.8274 | 0.2117 | 0.0000 | 10192 |
| decision | 4.3875 | 27.5742 | 21.4054 | 4.0742 | 2.8315 | 0.0000 | 0.2224 | 0.0000 | 10192 |
| global | 2.4834 | 27.5719 | 15.8067 | 3.0960 | 0.4402 | 3.1253 | 0.5392 | 0.0000 | 10192 |
| float | 2.0884 | 27.5770 | 14.1408 | 2.9487 | 0.1549 | 0.0000 | 0.1977 | 0.0000 | 10192 |
| global_price | 8.2248 | 27.5793 | 29.5335 | 4.6514 | 4.6669 | 17.9631 | 0.5307 | 0.0000 | 10192 |
| limited | 6.1212 | 27.7696 | 21.9338 | 3.0769 | 4.9365 | 34.5296 | 0.3399 | 0.0000 | 10192 |

Array and Python payloads below are bytes. The peak array columns are maxima over visits, excluding borrowed arrays. The other columns sum stand-alone service states at 64 requests in the first rotation, as if retained together. BF16 columns count the underlying source data still needed for a possible later fallback, including each shared input only once. Borrowed FP32 weights and prepared arrays are separate. Python sizes include the cache and packet objects and depend on the runtime. Do not add packet and cached byte strings to them.

| Method | Peak W map | Peak X layer | BF16 X | BF16 W | Borrowed W | Prepared W | Python | Packet | Memo |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| direct | 1,222,797,312 | 32,316,416 | 0 | 0 | 0 | 0 | 1,984,120 | 0 | 76,916 |
| signed | 1,222,797,312 | 32,316,416 | 0 | 0 | 0 | 0 | 2,467,104 | 476,978 | 76,916 |
| cost_first | 1,222,797,312 | 32,316,416 | 0 | 0 | 0 | 0 | 2,002,172 | 0 | 76,916 |
| price_first | 1,240,802,048 | 32,316,416 | 0 | 0 | 0 | 0 | 2,025,904 | 0 | 76,916 |
| bounded_cost | 1,765,959,680 | 47,520,768 | 98,828,288 | 11,982,602,240 | 23,965,204,480 | 155,819,632,640 | 13,950,240 | 0 | 76,916 |
| bounded_price | 1,783,964,416 | 47,520,768 | 89,522,176 | 7,094,140,928 | 14,188,281,856 | 92,484,519,936 | 23,758,056 | 0 | 76,916 |
| decision | 1,765,959,680 | 40,179,200 | 89,522,176 | 7,094,140,928 | 14,188,281,856 | 35,485,241,344 | 23,654,848 | 0 | 14,520 |
| global | 1,765,959,680 | 36,508,416 | 91,553,792 | 11,439,439,872 | 22,878,879,744 | 57,227,022,336 | 2,791,228 | 0 | 14,520 |
| float | 679,407,616 | 17,108,992 | 0 | 0 | 0 | 0 | 1,921,724 | 0 | 14,520 |
| global_price | 1,783,964,416 | 47,520,768 | 91,553,792 | 11,439,439,872 | 22,878,879,744 | 149,178,265,600 | 2,912,972 | 0 | 76,916 |
| limited | 1,222,797,312 | 32,316,416 | 0 | 0 | 0 | 0 | 1,984,120 | 0 | 76,916 |

## One joint product for a priced decision

This [separate test](fused.md) followed the original small-model comparison. It uses development layers only. The stronger endpoint control has the same digit and code grids. A win requires the fused bound's full time to beat the fastest discounted priced alternative. Each comparison includes fresh local reads. Independent replay checks every variant's ordinary and boundary replies. The development gate requires at least three of the same four orders to win at **both** prefixes on each model.

| Development model | Maps | Prefix | Fused | Fastest discounted | Rivals in order | Winning orders (0–3) | Fallback visits through 64, all passes |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Qwen2.5-0.5B | 14 | 1 | 0.4035–0.4047 | 0.4127–0.4167 | direct, bounded_cost, limited, limited | 0, 1, 2, 3 | 20 |
| Qwen2.5-0.5B | 14 | 64 | 0.4104–0.4114 | 0.4135–0.4171 | direct, direct, direct, direct | 0, 1, 2, 3 | 20 |
| Pythia-160M | 8 | 1 | 0.2092–0.2112 | 0.2131–0.2139 | endpoint, direct, direct, limited | 0, 1, 2, 3 | 12 |
| Pythia-160M | 8 | 64 | 0.2136–0.2154 | 0.2134–0.2152 | signed, direct, direct, direct | 0 | 12 |

Development gate passed on 1 of 2 model runs. This comparison leaves the original decision rule unchanged.

## Shared charges and independent checks

Every recorded worker call belongs to one time allowance. Stopped calls are included in the totals. Development policies used the earlier population only. Arithmetic selection used the sums through first reply on two development layers and both method orders. The Gram ratios are time for an expanded floating Gram application, even with free formation, divided by time through the 32-column factors on the preselected development map. This comparison did not certify exact floating solutions.

| Model | Compact s | Repair s | Chosen | Gram ratios | First-only solve ×16 s | Full solve ×16 s |
| --- | --- | --- | --- | --- | --- | --- |
| Pythia-160M | 0.3430 | 0.2757 | repair | 26.54 / 27.07 | 0.0110 | 0.0111 |
| Qwen2.5-0.5B | 0.7953 | 0.6484 | repair | 31.61 / 32.96 | 0.0195 | 0.0195 |
| Qwen2.5-7B | 22.4558 | 19.8331 | repair | 125.22 / 125.94 | 0.5386 | 0.5368 |

### Local cold accounting

Capture includes model and input validation, tokenization, the FP32 forward, conversion and durable output verification. The 7B refresh uses the first pinned capture. The second is a separate repeatability check. Prior acquisition is the earlier forward when needed for refresh, then a separate job for the exact previous minimum in this set of layers. The smaller Qwen can acquire that minimum from authenticated historical packets. Startup is charged once for each distinct serving process with completed layers. Read includes every map weight. The same shared charges apply to each method.

| Model | Input | Layers | Capture | Old forward | Old ceiling | Startup | Poll | Read | Common cold | Extra upper |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Qwen2.5-0.5B | prior | dev | 26.6743 | 0.0000 | 0.3955 | 0.1609 | 0.0008 | 0.0935 | 27.3250 | 0.5390 |
| Qwen2.5-0.5B | prior | hold | 26.6743 | 0.0000 | 1.9353 | 0.1608 | 0.0080 | 0.9764 | 29.7548 | 5.2500 |
| Qwen2.5-0.5B | refresh | dev | 26.4151 | 0.0000 | 0.3955 | 0.1626 | 0.0007 | 0.0924 | 27.0664 | 0.6174 |
| Qwen2.5-0.5B | refresh | hold | 26.4151 | 0.0000 | 1.9353 | 0.1608 | 0.0077 | 0.9660 | 29.4849 | 5.9357 |
| Pythia-160M | prior | dev | 10.6867 | 0.0000 | 0.6035 | 0.1639 | 0.0006 | 0.0780 | 11.5328 | 0.4259 |
| Pythia-160M | prior | hold | 10.6867 | 0.0000 | 2.2335 | 0.1599 | 0.0023 | 0.3761 | 13.4585 | 1.7951 |
| Pythia-160M | refresh | dev | 10.2814 | 10.6867 | 0.6035 | 0.1600 | 0.0006 | 0.0781 | 21.8104 | 0.4382 |
| Pythia-160M | refresh | hold | 10.2814 | 10.6867 | 2.2335 | 0.1610 | 0.0023 | 0.3825 | 23.7475 | 1.9485 |
| Qwen2.5-7B | prior | dev | 404.7507 | 0.0000 | 10.7969 | 0.1614 | 0.0014 | 2.1773 | 417.8876 | 0.9807 |
| Qwen2.5-7B | prior | hold | 404.7507 | 0.0000 | 111.3954 | 0.3248 | 0.0541 | 28.7289 | 545.2539 | 14.9363 |
| Qwen2.5-7B | refresh | dev | 404.1869 | 404.7507 | 10.7969 | 0.3236 | 0.0010 | 2.1558 | 822.2148 | 3.6248 |
| Qwen2.5-7B | refresh | hold | 404.1869 | 404.7507 | 111.3954 | 0.4853 | 0.0150 | 28.4240 | 949.2571 | 30.1074 |

**Common cold** includes the displayed reads. Add only the method's own measured prefix to it. **Extra upper** adds the entire remaining paired job wall time after subtracting the included startup, outer polls and reads plus every arm's ordinary, stress and audit intervals once. It thus charges one deployment for all shared recovery, independent reference loading, every journal write, teardown and packaging for the full study, even other methods' records. It is a deliberately high common allowance. In particular it includes stopped attempts' uncompleted work. The retained-state clocks stop at reply delivery. Teardown after stress does not time disposal at a shorter prefix.

The two development-only layers are the only layers used to choose between arithmetic implementations. The comparison jobs in this table cover the other layers and still charge a **full** model capture. Prior and refresh are different jobs. When adding both, count the previous minimum and prior forward once. Independent oracle construction, code compilation and the supplemental development tests appear in the job ledger, outside cold service use.

| Model | Input | Layers | Paired job wall | Oracle wall | Journal write | Journal read | Recovered visits | Peak KiB |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Qwen2.5-0.5B | prior | dev | 17.9816 | 4.0028 | 0.1622 | 0.0000 | 0 | 685,288 |
| Qwen2.5-0.5B | prior | hold | 201.4469 | 40.9438 | 1.8847 | 0.0000 | 0 | 861,576 |
| Qwen2.5-0.5B | refresh | dev | 17.9329 | 3.9923 | 0.1651 | 0.0000 | 0 | 615,564 |
| Qwen2.5-0.5B | refresh | hold | 200.9864 | 40.9462 | 1.8930 | 0.0000 | 0 | 807,948 |
| Pythia-160M | prior | dev | 8.0260 | 2.2366 | 0.1025 | 0.0000 | 0 | 419,240 |
| Pythia-160M | prior | hold | 39.7974 | 9.8106 | 0.5278 | 0.0000 | 0 | 423,928 |
| Pythia-160M | refresh | dev | 8.0405 | 2.1403 | 0.0991 | 0.0000 | 0 | 412,288 |
| Pythia-160M | refresh | hold | 39.9420 | 9.9752 | 0.5274 | 0.0000 | 0 | 379,560 |
| Qwen2.5-7B | prior | dev | 515.0191 | 49.5398 | 0.3510 | 0.0000 | 0 | 4,100,084 |
| Qwen2.5-7B | prior | hold | 4990.2363 | 645.8504 | 5.3694 | 0.2450 | 226 | 4,177,976 |
| Qwen2.5-7B | refresh | dev | 369.7717 | 49.0522 | 0.2232 | 0.3598 | 292 | 3,636,432 |
| Qwen2.5-7B | refresh | hold | 5114.2555 | 654.8727 | 5.1897 | 0.6424 | 558 | 4,005,176 |

### Worker ledger

A stopped attempt includes telemetry vetoes, memory failures and failed checks. The wrapper covers only on-worker commands. Coordinating edits, transfers between hosts, formulation, offline analysis and review are outside it. Preparation includes obtaining the public inputs missing from the worker. The existing small Qwen checkpoint was already available. The common preparation includes mixed-model files. Charge the whole common row once if provisioning just one model from that starting state.

| Allocation | Work | Jobs | Stopped | Stopped s | Total s |
| --- | --- | --- | --- | --- | --- |
| common | build | 2 | 0 | 0.0000 | 1.9884 |
| common | paired_build | 1 | 0 | 0.0000 | 2.3401 |
| common | preparation | 3 | 0 | 0.0000 | 10.9298 |
| Qwen2.5-0.5B | capture | 2 | 0 | 0.0000 | 53.0894 |
| Qwen2.5-0.5B | menu | 1 | 0 | 0.0000 | 153.4821 |
| Qwen2.5-0.5B | oracle | 4 | 0 | 0.0000 | 89.8851 |
| Qwen2.5-0.5B | paired | 1 | 0 | 0.0000 | 16.2784 |
| Qwen2.5-0.5B | pilot | 1 | 0 | 0.0000 | 1.9910 |
| Qwen2.5-0.5B | previous | 2 | 0 | 0.0000 | 2.3308 |
| Qwen2.5-0.5B | trial | 4 | 0 | 0.0000 | 438.3478 |
| Pythia-160M | capture | 2 | 0 | 0.0000 | 20.9682 |
| Pythia-160M | menu | 1 | 0 | 0.0000 | 31.5465 |
| Pythia-160M | oracle | 4 | 0 | 0.0000 | 24.1627 |
| Pythia-160M | paired | 1 | 0 | 0.0000 | 7.2685 |
| Pythia-160M | pilot | 1 | 0 | 0.0000 | 1.3387 |
| Pythia-160M | previous | 2 | 0 | 0.0000 | 2.8371 |
| Pythia-160M | trial | 4 | 0 | 0.0000 | 95.8059 |
| Qwen2.5-7B | capture | 2 | 0 | 0.0000 | 808.9376 |
| Qwen2.5-7B | diagnosis | 25 | 10 | 682.9489 | 1330.6136 |
| Qwen2.5-7B | menu | 1 | 0 | 0.0000 | 3297.2517 |
| Qwen2.5-7B | oracle | 4 | 0 | 0.0000 | 1399.3151 |
| Qwen2.5-7B | pilot | 1 | 0 | 0.0000 | 49.5526 |
| Qwen2.5-7B | preparation | 1 | 0 | 0.0000 | 177.3359 |
| Qwen2.5-7B | previous | 3 | 1 | 47.9091 | 122.1922 |
| Qwen2.5-7B | replication | 4 | 1 | 405.7410 | 836.9314 |
| Qwen2.5-7B | trial | 9 | 5 | 4282.5170 | 10989.2826 |
| Qwen2.5-7B | width | 3 | 2 | 1239.1639 | 3690.5501 |
| Qwen2.5-7B | width_check | 1 | 0 | 0.0000 | 0.7978 |

Across 90 wrappers, 1,726 of 1,741 telemetry checks passed. The smallest passing available-memory reading was 25,790,172 KiB. The two smaller models and common preparation used 954.5906 of 7,200 s. The 7B work used 22702.7605 of 34,200 s. The 12,600 s mark fell in `lsph02`. All worker calls together cost **23657.3511 s**, including 6658.2800 s stopped.

The [ledger check](ledger.py) matches all 128 comparison layer files to their wrapper times, sizes, memory readings and recovered visits. Within the first 12,600 seconds of 7B jobs, the completed 7B layer counts were prior dev 2/2, prior hold 7/26, refresh dev 2/2, refresh hold 26/26. Each completion uses its process start plus the elapsed clock reported after writing the layer. Interrupted work consumes time even when the layer finishes in a later attempt.

### Accounting notes

* Raw and discounted times always keep the candidate's full clock. The ordinary discount removes competitors' calls to the internal poller and their reply encoding time through each prefix. The deeper discount also removes the entire ordinary search, gate and signed table encoding and decoding charges, even if some occur later. For direct and signed it additionally removes every part of eager setup outside the product call. Nested polls can be discounted twice. The lower charge is floored at zero per map. It is a sensitivity to recorded stages, without a runtime claim for an unimplemented solver.
* All 64 ceilings are issued separately, with their repeated values. Each method starts its own cache. The original direct method can retain the efficient list. The signed method can serve arbitrary masks as well. The decision screens can require the source again. The solver's internal cap can trigger exact work. A terminal resource exception would be unknown and disqualify the comparison.
* To obtain every prefix and each projection family and individual layer, run `python3 -B analyze.py --jsonl detail` from this directory. The raw times for a group exclude common reads. The three timing series per rotation are observed time, free guard and encoding, and the deeper discount. The separate `carry` vector is the conservative extra charge in a layer or model comparison. The full-sequence breakdown by family attributes each conversion to its original producer. Fields under `products`, `stages`, `routes`, `falls` and `accounted` report the recorded operations. A fallback index of zero means no fallback during ordinary requests.
