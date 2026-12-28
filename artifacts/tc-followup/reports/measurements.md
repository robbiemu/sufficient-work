# When the pilot helps and what it buys

**The readout failed on 63 of 64 new Pythia requests. The pilot rejected those 63 and the only good one.** This supplies the bad rankings missing from the first Qwen experiment. On the same Pythia checkpoint a proxy including the last two attention groups worked well. That choice transferred poorly to a deeper model. Picking the backward depth from a full query gave seven ranking releases in eight further paired requests, with modest savings on both models. Every one of the eight chosen rankings was good. Neither bank demonstrates a reliable field error rate among approvals.

[Decision model and proofs](../papers/selection.md) · [All counts](measurements.txt) · [Recompute from archived results](measurements.py) · [Worker and failures](../worker/README.md)

## What was fixed

A request orders 64 candidates by decreasing cosine to a validation gradient, ties by increasing position. We test a **frozen** numerical scorer. The reference includes every parameter gradient. An approval supplies the proxy order. An abstention completes and returns the reference order. This is a one-shot decision before completing selection. Every release requires stable positive score denominators and pilot orders identical to the restriction of the frozen orders. Those properties are natural for individually scored examples in evaluation mode with deterministic execution. A service with position-dependent batching, shared batch statistics or unstable ties needs an independent check or fallback. Rechecking by full scoring on every request erases any saving. The [fresh timer](../selection/fresh.py) assumes positive norms and can stop on invalid input. A production fallback on invalid inputs is untested.

The registered ranking pilot takes a uniform 32 without replacement and counts discordances among the 496 pairs. **Release at 48 or fewer**. A population with 505 or more of 2,016 discordances fails Kendall $\tau\ge1/2$. Its chance of release is below 4.975% under the [finite counting bound](../../tc-overnight/t/theory/pilot_kendall.md). This applies after a query alone chooses a proxy independently of the random sample. Trying several on the same pilot requires separate control. A full query and 32 full probes produce both sets of keys. A pass leaves 32 proxy-only scores. A refusal reuses the probes and finishes at 64 full candidates. All clocks include completion. No repeated draws after refusals.

* [Qwen2.5-0.5B](../../tc-overnight/reports/selection.md) uses single-token answer losses in MMLU. Five development, 26 random audit and 26 disjoint final subjects. The cheap key uses the readout contribution alone to the tied embedding. Full includes the input contribution and their cross term. The cheap key is not an orthogonal projection of the tied gradient. In one final subject all 65 capped prompts coincided. All subjects stay in the denominator.
* [Pythia-70M primary](../plans/heldout.md) has eight disjoint panels each on ARC Easy, ARC Challenge, OpenBookQA and HellaSwag. The two losses are designated letter and up to six correct text tokens. Four answer letters were balanced in each panel. Primary means first query. Every bank with four queries also has a separate four-gradient mean before normalization. [Late attention](../plans/attention.md) used indices 0 and 1 for development after acquisition. Indices 2–7 were held back from choosing it. Its readout plus the final two attention groups includes input normalizations.
* [Transfer](../plans/transfer.md) takes four panels per source from CommonsenseQA, QuaRTz, WikiText-2 and MBPP. Each panel is shared between Pythia-70M and 160M, respectively six and twelve blocks. [Fresh](../plans/fresh.md) uses one additional panel each of BoolQ, GSM8K, SQuAD and MRPC on both. Use at most 48 prompt tokens and 12 response tokens, mean teacher-forced negative log likelihood. Truncation affected 232 of 272 fresh prefixes. Training exposure is unknown.
* A fixed suffix includes the last third of blocks, readout and final normalization on Pythia. [Query choice](../plans/query-policy.md) uses the shallowest suffix retaining at least 90% of query squared norm, allowing the readout alone. Reaching all layers routes directly to full. On Qwen it excludes the tied cross term from the depth decision and omits small parameters from partials. **Only fresh was prospective for this choice.** The later Qwen draws are separate from the original study. Pythia draws are coupled across proxies and within paired checkpoints. They never supply independent replications.

## Quality and fallback on first queries

In each row the first four counts are targets reached by the proxy **before** any correction. Hits means at least 12 of 16. Exact concerns membership alone. Centered compares the two selected means after subtracting the pool mean in full coordinates, with cosine at least .8 and undefined counted as failure. The release column concerns **Kendall only**. Each row had zero wrong Kendall releases. A row with no release has undefined conditional error. Full rows exclude queries.

| Bank and proxy | N | Kendall | Hits | Exact | Centered | Released | Full fallback | Full rows |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Qwen final, readout, original | 26 | 26 | 25 | 9 | 26 | 19 | 7 | 1,056 |
| Primary 70M, readout | 64 | 1 | 9 | 0 | 7 | 0 | 64 | 4,096 |
| Held 70M, late attention | 48 | 48 | 48 | 29 | 48 | 48 | 0 | 1,536 |
| Transfer 70M, readout | 16 | 0 | 0 | 0 | 0 | 0 | 16 | 1,024 |
| Transfer 160M, readout | 16 | 0 | 0 | 0 | 0 | 0 | 16 | 1,024 |
| Transfer 70M, late attention | 16 | 15 | 14 | 8 | 14 | 12 | 4 | 640 |
| Transfer 160M, late attention | 16 | 5 | 3 | 0 | 2 | 0 | 16 | 1,024 |
| Transfer 70M, fixed suffix | 16 | 15 | 14 | 8 | 14 | 13 | 3 | 608 |
| Transfer 160M, fixed suffix | 16 | 15 | 15 | 1 | 11 | 9 | 7 | 736 |
| Fresh 70M, readout | 4 | 1 | 0 | 0 | 0 | 0 | 4 | 256 |
| Fresh 160M, readout | 4 | 2 | 1 | 0 | 1 | 0 | 4 | 256 |
| Fresh 70M, query choice | 4 | 4 | 4 | 2 | 3 | 3 | 1 | 160 |
| Fresh 160M, query choice | 4 | 4 | 4 | 3 | 4 | 4 | 0 | 128 |

Read rows separately. Shared prompts, losses, queries, draws, models and retrospective splits preclude treating these as independent trials. The 19 original Qwen releases included a case with **11** hits. Among nine transfer 160M fixed-suffix releases two missed centered direction and one missed raw direction. The fresh pilot paid for 288 full candidates and 224 partial candidates across eight requests plus eight full queries. The seven approved choices all had at least 15 hits and reached .8 centered. Two changed membership. [Primary replay](../reviews/primary/review.md) · [Transfer](../reviews/transfer/review.md) · [Fresh](../reviews/fresh/review.md) · [Qwen](../../tc-overnight/reviews/final-panels/review.md)

The separate transfer policy tested readout, attention and suffix on the **same** pilot, in order at thresholds 25, 40 and 25. A [union bound](../reviews/risk/review.md) gives below 4.813% per failing decision with three fixed population orders. At 70M it released 12 attention rankings and at 160M two suffix rankings, all correct for Kendall. At 160M another 13 refusals had an eligible proxy. This is a cost of screening multiple choices conservatively.

**Later bound, untimed.** [At most 51](../reviews/risk51/review.md) sample discordances still gives at most .049907093 risk per fixed bad ranking. The [retrospective comparison](../plans/pilot51.md) changes no original Qwen final decision and no primary or transfer decision in the four single-proxy columns. The *new* Qwen draw also released 19 first-query readout rankings at 48, with three different approvals in each direction. Relative to that new draw at 48, raising its cutoff to 51 adds subjects 02 and 15. The fresh 70M GSM8K choice is the most informative change. It had 51 sampled discordances, 201 population discordances and 14 hits. Raw cosine .915893 falls to **.765907** after centering. The stronger threshold correctly authorizes its ranking. Attributing update quality to that authorization would be wrong. Timed requests retain the old fallback.

## Separate membership and direction decisions

These gates use **all** proxy scores first, then full insider and outsider probes. A clean check means each sampled insider beats every sampled outsider. Use 9 and 22 for recall, or 16 and 46 for exact or direction, paying a visible nonzero centered witness for direction. A separate thinned direction check uses 16 and 16 and a $3/40$ coin. Refusals finish at 64 full scores. A passing 62-probe check can save just two full candidates. The offline comparison uses stored Grams for nonvanishing. The primary timer instead accumulates one readout coordinate as a sufficient witness. No timing is inferred from the Gram comparison.

| Gate | Attempts | Good | Released | Wrong | Full candidates |
|---|---:|---:|---:|---:|---:|
| Primary readout, recall | 64 | 9 | 2 | 0 | 4,030 |
| Primary readout, direction | 64 | 7 | 0 | 0 | 4,096 |
| Held attention, recall | 48 | 48 | 41 | 0 | 1,719 |
| Held attention, exact | 48 | 29 | 29 | 0 | 3,014 |
| Held attention, direction | 48 | 48 | 29 | 0 | 3,014 |
| Held attention, thinned direction | 48 | 48 | 3 | 0 | 2,976 |
| Transfer 70M **mean query**, attention, exact | 16 | 4 | 5 | 1 | 1,014 |
| Transfer 70M **mean query**, suffix, exact | 16 | 5 | 6 | 1 | 1,012 |

The two wrong assurances are **one paired draw**, `common0-average`. Both proxies changed one winner, each with a clean-check pass probability of $1/24$. The empirical wrong rate is $1/16$ per attempt in each series and $1/5$ or $1/6$ per approval. This is compatible with the fixed-panel probability guarantee. The [full log](measurements.txt) covers both query definitions and all four planned proxies, including raw-direction counts. Exact, recall and direction gates in the table do not issue ranking assurances.

## Resident cost, with the refusals

One CPU thread. Two rotations of the same requests. The last column is one minus the ratio of paired total seconds. Full candidates are logical evaluations across both rotations, excluding one full query per call. Qwen's 704 plus queries gives 720 physical full positions, with another 320 readout positions. No extrapolation to training, GPU or cold service.

| Timed bank | Rule | Distinct requests | Released calls / calls | Full candidates | Full seconds | Rule seconds | Saved |
|---|---|---:|---:|---:|---:|---:|---:|
| Qwen **audit** | Readout | 8 | 10/16 | 704 | 978.364 | 792.124 | 19.04% |
| Primary, indices 0–1 | Readout | 16 | 0/32 | 2,048 | 171.955 | 172.352 | −0.23% |
| Held, indices 2–3 | Late attention | 16 | 32/32 | 1,024 | 172.237 | 144.575 | 16.06% |
| Transfer 70M, indices 0–1 | Late attention | 8 | 10/16 | 704 | 108.750 | 97.824 | 10.05% |
| Same 70M | Three choices | 8 | 10/16 | 704 | 108.750 | 96.831 | 10.96% |
| Transfer 160M, indices 0–1 | Late attention | 8 | 0/16 | 1,024 | 334.554 | 335.151 | −0.18% |
| Same 160M | Three choices | 8 | 2/16 | 960 | 334.554 | 326.389 | 2.44% |
| Fresh 70M | Query choice | 4 | 6/8 | 320 | 53.905 | 48.538 | 9.96% |
| Fresh 160M | Query choice | 4 | 8/8 | 256 | 166.387 | 145.642 | 12.47% |

A 160M three-choice request, `program0`, accounts for 7.886 of 8.165 seconds of the apparent advantage across the two rotations. The primary readout recall and direction checks cost 177.260 and 178.628 seconds. Both refused every timed call. For Qwen a different procedure audited all endpoints on one half before issuing bank assurances on the rest. The trace accounting gives 5,522.304 versus 3,179.048 seconds across all 52, **1.737×**. The audit includes direction recovery and journal work. The direct route includes scoring and encoding only. These costs quantify the extra work of the audit. They come from existing trace components, without a standalone bank timing.

Within each clock comparison the resident checkpoint, candidate inputs and numerical ranking task agree. Pythia starts from tokenized rows. Qwen includes encoding. Each direct method buys its own full query and 64 full scores and has no proxy gate to run. Pythia charges a representative shuffle and uses archived priorities, Qwen selects archived IDs with draw generation offline. A release still pays a forward pass and, except at the readout, backward propagation through intervening blocks. Scoring only attention coordinates can require traversing MLPs. Sorting, gates and completion are charged. The reference acquisition, full selected updates, explicit audit, loading, warmup and receipt validation sit outside the request comparison.

The [Qwen](../../tc-overnight/reviews/timing/review.md), [primary](../reviews/clock-primary/review.md), [transfer](../reviews/transfer/review.md) and [fresh](../reviews/fresh/review.md) checks independently replayed the measured decisions, shared keys and orders. The clock receipts permit resumption and do not establish chronology. Selected explicit parameter-gradient controls and order checks against the retained Grams support these numerical decisions. They give no uniform real-arithmetic error bound. Across all six earlier Qwen timing routes the represented setups add 35.365 s and post-decision checks .0264 s. Separate fresh reference acquisition took 55.726 and 208.339 s with another 1.889 and 7.301 s for the BoolQ audits. The [follow-up ledger](../worker/README.md) charges 15,461 worker seconds to selection and shared data, including 3,330 in unsuccessful attempts. Those spans overlap the resident figures. A complete cold-start and verification time is unavailable.

## Replay

```sh
x=artifacts/tc-followup
python3.11 -B "$x/reports/measurements.py" | cmp - "$x/reports/measurements.txt"
```

This inexpensive check starts at numerical summaries. Use the linked cohort checks for the full stored-score replay. Neither path reloads weights or times new runs. The [mechanism study](../reviews/depth-lines/review.md) uses overlapping panels. Its 30 first-query releases cost a reverse sweep through every layer with no policy clock. Its separate results appear in the [research note](../papers/selection.md).
