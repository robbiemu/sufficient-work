# Buying live bounds before reading row prefixes

On SmolLM3 PG-19, layer 17, KV group 0, the paid reader recovered the complete-tape decisions at both 64K interior seals and issued all four FP32 vectors. It saved **1,041,920 B at 127** and **664,704 B at 255** against physical split on the same marks and thresholds. Both savings survive charging the reader alone for padded random-source lines. The [full histories](histories.md) show where that advantage ends.

The result addresses part of [K](../../../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) and [Li’s candidate-generation question](https://arxiv.org/html/2610.24991v1#A1.SS9). It uses original BF16 keys and values, four heads, a prespecified error scale and an already published append-only index. The theorem concerns an exogenous call under fresh independent bits. The experiments use seeded draws on fixed histories. No claim about serving latency or a model generating under approximate feedback follows.

[Reproduce or check the deposit](reproduce.md) · [Proof and cost model](proof.md) · [Gap inversion](receipt-proof.md) · [Terminal and dense issuance](issuer-proof.md) · [Separate ordinary-mass measurement](ordinary.md)

## What transferred to longer walks

At 32K and 64K the same policy reduced p95 joint K/V against matched split on both published workloads and on a carried PG-19 trajectory. **All three 16K windows lost at p95.** The [full comparison](histories.md) keeps every fallback and the cost of indexing, appending and sealing. The following numbers are full-lifetime savings in bytes, so a negative number is a loss. Both source sensitivities give split its entire tape for free.

| Panel | Calls | Dense | Joint wins | Fused saving | With eager source | With deferred source |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Six separate histories | 2,304 | 9 | 2,141 | 424,614,656 | −280,523,392 | 291,576,832 |
| One nested history | 1,152 | 5 | 1,015 | 211,080,448 | −141,800,448 | 137,793,024 |

![P95 savings against matched split. Eager source charging reverses every 64K win. Deferred charging preserves all 32K and 64K wins and loses at 16K.](p95.svg)

The frozen reader draws the original, eager source. A [post hoc deferred schedule](deferred.md) buys eight bits of a proposed mark first and requests more only when needed. All 3,456 paired replays matched the decisions, addresses and outputs. Each used fewer source lines. Replaying the same numeric seed in a new order generally changes the tape. The comparison therefore supplies a coupled forward stream. [Independent audit of every call](review/walk/review.md) · [Source audit](review/walk/source.md)

At least one whole sealed region was skipped on 873 separate and 457 nested calls. Most of the measured K/V savings would survive charging every first-prefix line. The frozen index and its exact sampling guarantee still matter to the growth argument. The [one-call prefetch control](lookahead.md) prices speculative transfers separately.

## The two tests that determined the design

1. **Grant the four supports.** At 127, the archived width-16 joint maximum leaves 2,730,112 B before any index and 2,599,680 B after its modeled 32 B per region and 128 B descriptor. Taking a maximum separately in each of four 32-coordinate groups reduces the pre-index room to 1,295,488 B in contiguous order or 1,415,040 B in rotary-pair order. Thus loss of cross-group correlation is expensive even with exact supports. [Inherited grant](../native-grants/README.md) · [Support receipt](evidence/support-127.json)
2. **Publish a small hull.** Following [Blum, Har-Peled and Raichel](https://arxiv.org/abs/1507.02574v2), the [writer](prototype.py) selects local vertices and certifies each eligible projected row by a vertex or a dyadic segment in their convex hull. It stores IDs and four outward FP16 Euclidean radii. At width 16 with four shared IDs in rotary order, 8,633 grant proposals become 65,025. The cheapest of 34 rounded layouts costs **16,458,624 B** against **3,808,384 B** for historical split. The problem persists even when prototype and proposal reads receive full overlap credit. [Rounded records](evidence/prototypes-127.json) · [Historical split reconstruction](evidence/historical-split-127.json)

A stronger exclusion holds on this one archived tape, conditioned on the earned cuts. Among disjoint aligned dyadic covers at widths 4 through 256 with layout and positive prototype count chosen per node, even free metadata forces at least **14,734 additional native K rows**. The 65 retained K and 651 V rows bring the bill to 3,955,200 B, 146,816 B over split. The lower bound needs common local IDs across groups, a fixed cover through the cuts and full native purchases for prototypes and proposals. Independent IDs, joint supports, prefix-only refinements and filtering by ancestors are outside it. [Witness and optimization](review/hull/review.md) · [Independent check and boundary example](review/frontier/review.md)

The paid reader below cleared 127 before 255 was opened. At 255 the original joint-grant room after modeled records was 2,949,760 B. Rotary width 16 gave 6,865 proposals with granted group supports and 65,274 after publishing four shared vertices. [Grant](evidence/support-255.json) · [Rounded replay](evidence/prototypes-255.json)

## Why the paid record helps

For each chronological node the writer keeps four group radii and four signed supports, **16 B per phase**. It maximizes a fixed template score **plus the residual penalty for the same row**. A query purchases one such phase and the shared projection, page rails, refinement radii, descriptor and norm. It fits a coefficient vector to its actual query and pays the residual in the original coordinates. A positive-part correction covers any excess over the stored slopes. No live maximum comes from the full population.

For example, let two possible centered projections be \((5,0)\) and \((0,5)\). A template pricing the first coordinate and residual allowance pricing the second give a joint maximum of 5. Maximizing the two parts separately gives 10. With unit diagonal, nonnegative multiplier 1 and query \((1,1)\), these are exactly the two calculations. The outward implementation stores 5.00390625 in the [small replay](review/growth/example.py). A template can also be nearly useless on a different query. In that case the reader still pays for its records.

[The writer](dyadic_index.py) seals pages causally and merges old nodes at width doublings. [The live reader](bounds.py) may read a row string only at a proposed address during sparse issuance. Each 128 B line contains four 32 B strings. [The controller](issue.py) revisits old proposals when a threshold falls and requests original K only after two directed row estimates. It buys row zero and the live suffix up front, takes the best retained dot per head as origin and buys V for the retained and hit union. The complete tape, full keys and independent score enclosures enter [the observer](audit_paid.py) after output and billing have frozen.

## Interior ledger and expansion gate

All numbers are distinct aligned 128 B backing lines with query-local staging. Joint K/V omits a common 128 B value-norm line on both sides. Add it to both to get the incl-norm query charge. The additional source column charges only the new reader for whole lines of generated bits. These are traffic sensitivities, separate from computation.

| PG-19 64K offset | Paid K | Paid V | Paid K + V | Matched split | Saving with source | Regions without prefixes |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [127](evidence/pg19-65536-127.json) | 2,633,600 | 166,656 | 2,800,256 | 3,842,176 | 586,240 | 1,882 / 8,144 |
| [255](evidence/pg19-65536-255.json) | 2,954,496 | 106,496 | 3,060,992 | 3,725,696 | 129,792 | 561 / 8,160 |
| [0](evidence/pg19-65536-0.json) | 2,551,296 | 144,384 | 2,695,680 | 3,745,408 | 556,544 | 2,042 / 8,128 |
| [383](evidence/pg19-65536-383.json) | 2,598,016 | 102,400 | 2,700,416 | 3,517,184 | 326,400 | 1,457 / 8,176 |

At 127 the descriptor, basis, phase, rails, radius stream and nodes total 428,800 B. Prefix lines add 1,542,656 and 380,800 B. Native K adds 281,344 B. Only 1,099 native keys are opened despite 44,895 proposals. At 255 there are 56,357 proposals and 840 native keys. Region zero always contains the paid sink. At the two interiors the independent address replay confirms the full no-prefix counts also had no native key.

The historical split totals were 3,808,384 B and 3,717,376 B. They use a different random tape. [Matched split](split_control.py) receives the same retained set, paid thresholds and complete continuous-mark decisions as the candidate. This isolates physical K traffic with the V union held fixed. It is a control with granted marks. The primary ledger and the one-sided source sensitivity expose that grant.

The four zero-based stops were \((1,3,1,2)\) and \((2,3,1,3)\). Against full evaluation the original hit masks, heavy masks, first entries, stops and emitted FP32 words agreed. The maximum reported error limits were 4.972% and 4.973% of original weighted value RMS. The independently enclosed realized errors were at most 0.656% and 0.708%. [Independent replay](review/reader/review.md) · [Signed accumulator regression](review/reader/observer.md)

**Sensitivity to the mark tape.** In a post hoc check with 32 extra seeds per interior, all 64 calls issued and beat split. After charging only the reader for the original random-source lines, savings ranged from **583,424 to 610,432 B** at 127 and from **36,224 to 143,360 B** at 255. Every draw skipped at least 1,855 and 480 entire regions respectively. The full-tape observer checked 801 reached head-level tests and 32,768 final FP32 words. These are repeated draws on two fixed queries, excluded from the histories. [Seed rule and commands](reproduce.md#additional-tapes-at-the-interiors) · [Per-draw records](evidence/replicates/)

## What the proof gives

For fixed inputs use original shifted weights \(w_{hi}\), their sum \(D_h\), dense output \(o_h\) and \(M_h^2=\sum_i w_{hi}\|v_i\|_2^2/D_h\). For the four actually emitted FP32 vectors \(x_h\),

\[
 \Pr\bigl[\exists h:\|x_h-o_h\|_2>M_h/20\bigr]\le 1/20 .
\]

The budget covers every preassigned head and level before any adaptive stop. The early checks use directed residuals on packed output words. A separate all-light terminal check succeeds on every completed draw when armed. Any unresolved numerical comparison or failed pilot grid takes paid deterministic recovery. The fixed seeds in the evidence define replay examples. There is no simultaneous confidence claim over a history.

The expected query bound is \(O(\sqrt n\,\mathrm{polylog}(n+1))\) under the [stated growing-cache regime](proof.md#expected-discovery-including-every-dense-exit). It requires successful pre-mark publication and range checks, narrow retained intervals, bounded shifted scores and a uniform bound \(C\) on the purchased upper-to-lower total mass ratio for each head. Node width grows as \(\Theta(\sqrt n)\). The bound \(W-1>2\cdot2^{23}C\) eventually arms the terminal, completely removing the risk of grid exhaustion there. The proof prices the descriptor and search, exact references, fresh bits, gaps, refinements, output arithmetic and even sunk work on dense exits. [Independent proof and receipt review](review/growth/review.md)

The mass ratio alone is insufficient. In a [boundary test](review/criterion/README.md), a retained sink has a positive weight below the smallest binary64 subnormal. At the same logical length the all-zero control arms the terminal. The modified sink passes the all-light test with \(U/L<1.062\), but its enclosure fails the relative-width test. This forces dense recovery above the pilot length limit. Only the small writer and reader and the large pre-mark plan were executed for this fixture.

At 127 and 255 the largest purchased ratios are approximately \(5.23\times10^5\) and \(7.10\times10^6\), with width **8**. These measured calls use the five early checks. They offer no empirical evidence for an asymptotic constant or a practical crossover of the terminal branch.

**Ordinary mass is a different test.** For the initial sparse outputs at the two interiors, the largest observed shares of attention on unopened native keys were approximately 5.7648% and 3.8684%. The [separately priced K3 pass](ordinary.md) certifies at most 2.5% for every head by opening additional keys after issuance. Its linear work lies outside the expected discovery result. The primary ledger’s `K3_completion_K_B` is the counterfactual cost of completing a full native scan after a failed initial cap. The [selective K3 bills](evidence/mass/summary.json) keep the entire primary charge and add the extra lines actually bought. The four-head experiment does not settle the [six-head K4a criterion](../../../../../investigation/7461a2a8-ef42-45f8-835d-0510f1ce557c.md).

## What remains open

The proof establishes a conditional discovery result for this format. It assumes a successful publication, a paid ratio bound and fresh independent bits. The seeded four-head evidence uses one model, one layer, one group, a bank fitted on development prefill and fixed queries. The terminal regime is far from the measured widths. Even the underlying memory model assumes query-local retention and leaves out working-array traffic. [Earlier hardware work](../../bounded-sampled-metal/review/review.md) illustrates why a serving claim would need an end-to-end comparison against certified dense.

A practical follow-up is to bound peak staging, include its rereads and recheck the 64K savings under a fixed memory budget. Can the second-prefix and value requests be ordered so that first-entry certificates survive eviction without a new native scan? The [separate K3 floor](ordinary.md#exact-cost-of-extra-keys-with-free-discovery) also leaves room for better paid discovery of the additional keys.
