# Independent review of the Pythia resident clocks

**Internal computational review.** The stored clocks support an attention-pilot speedup of **1.1913× by paired totals**, with 31 of 32 paired calls faster. The primary readout Kendall pilot refused every timed request and used 172.352 seconds against 171.955 seconds for direct full. Both suites reproduced the numerical ranking decisions from the retained Grams. Each covers a fixed Pythia-70M checkpoint, four corpora, two losses and one validation query per timed request. [Clock evidence](../../selection/timed.sha256) · [Primary evidence](../../selection/primary.sha256)

## Decision replay

The clock manifest digest is `aeece313f164c5eb8f671bfa38845744dc6621ed248b253a6cd90ef1b136b3d6`. All 276 clock entries and the 107 entries in the nested primary manifest passed verification. The replay also matched all acquisition and clock code stamps to the local sources. Each attention clock receipt records the hash of `timed_attention.py`. This binds it through the clock manifest. The standard-library replay assembled full and projected cosine keys from the packed Grams, applied the original-ID tie break and counted restricted discordances by enumerating pairs. It independently checked stratified samples, clean decisions, returned orders and the presence of full and proxy keys on exactly the charged IDs. [Replay](replay.py) · [Timing code](../../selection/timed.py) · [Attention timing code](../../selection/timed_attention.py)

All 170 readout and 102 attention clock receipts matched, including 16 SciQ development calls excluded from the paired totals. Across retained key values, the largest absolute difference from this replay was $2.59\times10^{-14}$ for the readout clocks and $1.91\times10^{-14}$ for the attention clocks. The benchmark's archived verifier reports $2.59\times10^{-14}$ and $1.90\times10^{-14}$ with its accumulation order. Every comparable candidate key agreed exactly between each timed policy and its same-rotation direct scorer. The repeated key arrays, probe IDs, decisions and returned orders agreed exactly across rotations. These comparisons verify the numerical scoring and decisions against the retained evidence. The earlier explicit FP32 autograd audit covered selected rows at index zero. The attention timings at indices 2 and 3 use the all-pairs factor reference. [Clock summaries](../../selection/results/clocks.json) · [Attention clock summaries](../../selection/results/proxy-clocks.json) · [Direct-gradient audit scope](../primary/review.md#inputs-metric-and-numerical-checks)

Each gate cell gives the number meeting its target and the number of releases. The requests count distinct panel and loss combinations for each query definition. The attention proxy includes the readout and attention groups 4 and 5, with their input layer normalizations.

| Cohort and query | Requests | Kendall $\tau\ge 0.5$ | Recall at least 12 of 16 | Centered cosine at least 0.8 | Exact top 16 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Primary readout, first query | 64 | 1 / 0 | 9 / 2 | 7 / 0 | 0 |
| Primary readout, mean query | 64 | 0 / 0 | 0 / 0 | 2 / 0 | 0 |
| Timed readout, first query | 16 | 0 / 0 | 3 / 0 | 1 / 0 | 0 |
| Held attention, first query | 48 | 48 / 48 | 48 / 41 | 48 / 29 | 29 |
| Held attention, mean query | 48 | 48 / 48 | 48 / 41 | 47 / 25 | 25 |
| Timed attention, first query | 16 | 16 / 16 | 16 / 14 | 16 / 10 | 10 |

The timed readout repeats indices 0 and 1 and the timed attention repeats indices 2 and 3. The attention recall and direction cells above come from the numerical replay. The attention clock includes the Kendall gate alone. All realized gate releases met their own targets. All readout Kendall attempts refused, so the error fraction among its releases is undefined. Its timed sample saw 135–275 discordant pairs against the threshold of 48. The only Kendall-qualified primary readout request was the untimed `easy2-letter-single`, with 492 population discordances and 137 in the sample. The held attention Kendall sample saw 1–32 discordances on first queries and 2–37 on mean queries. Its held data supply zero bad Kendall cases for measuring discrimination. [Primary requests](../../selection/results/requests.json) · [Attention summaries](../../selection/results/attention-summary.json) · [Attention design](../../plans/attention.md)

On the timed `challenge2-text-single` request, the attention pilot approved with 24 discordances. The complete ranking had 109 discordances and the proxy chose candidate 3 in place of candidate 56. The centered cosine was 0.984495. The secondary `openbook7-text-average` request also passed the Kendall pilot, with 15 sample discordances, while the candidate 59 for 61 substitution gave centered cosine 0.774650. These examples delimit the ranking assurance. [Attention requests](../../selection/results/attention.json.gz)

## Paired resident runtime

Each row compares the same 32 panel, loss and rotation pairs within its runner. A speedup is the sum of direct-full seconds divided by the sum of route seconds. Each rotation uses the same 16 requests and the same saved priorities. The ratio gives each second equal weight. [Primary clock totals](../../selection/results/clocks.json) · [Attention clock totals](../../selection/results/proxy-clocks.json)

| Route | Full seconds | Route seconds | Full divided by route | Faster pairs | Gate releases |
| --- | ---: | ---: | ---: | ---: | ---: |
| Direct readout | 171.955 | 75.224 | 2.2859× | 32 / 32 | — |
| Readout Kendall | 171.955 | 172.352 | 0.9977× | 13 / 32 | 0 / 32 |
| Readout recall | 171.955 | 177.260 | 0.9701× | 1 / 32 | 0 / 32 |
| Readout direction | 171.955 | 178.628 | 0.9626× | 1 / 32 | 0 / 32 |
| Direct attention proxy | 172.237 | 112.094 | 1.5365× | 32 / 32 | — |
| Attention Kendall | 172.237 | 144.575 | 1.1913× | 31 / 32 | 32 / 32 |

The readout Kendall ratio was 1.0047× in rotation 1 and 0.9906× in rotation 2. Seven of 16 readout requests changed which route was faster. The recall and direction comparisons each changed sign on one request. The attention Kendall ratio was 1.1754× and 1.2076× in the two rotations, and 1.2125× and 1.1748× for letter and text respectively. Its one slower call was `hellaswag3-text-single` in rotation 1, at 6.984 seconds versus 6.066. In rotation 2 the same call took 4.842 seconds versus 5.836. The receipts preserve both observations. The repetitions share panels and draws, so the counts describe these clocks. [Slower attention pair](../../selection/attention-clock/1-15-kendall.json) · [Second rotation](../../selection/attention-clock/2-15-kendall.json)

## Work inside the timers

- Within a runner all policies share the checkpoint loader, row input builder, panel and loss. The loader verifies the public input files, uses CPU FP32 with frozen weights and evaluation mode, and checks the untied readout. Panel files are checked against the preparation receipt when loaded. Each policy starts its query and candidate factors fresh in a resident process. The row input and backpropagation conventions also feed the archived all-pairs acquisition. The clock headers identify requests and source hashes. Input file hashes reside in the separate preparation receipts. [Shared features](../../selection/features.py) · [Panel metadata](../../selection/prepared.json) · [Acquisition](../../selection/collect.py)
- The clock starts before query computation and priority generation and ends after sorting, gating, completion and release of retained tapes. For a gate it charges a fresh `SystemRandom` permutation and uses the pre-generated permutation for its decisions. The total charged draw time for each timed gate is about 0.0022 seconds over 32 calls. The request pays for its guard polling. The telemetry check runs on a process cadence, with a forced check outside the timer at panel entry, and receipts give no per-poll durations. Imports, checkpoint and public-file verification, warmup, panel loading and its digest check, outer guard polls, and receipt writing sit outside the resident timer. The declared method order is cyclic in the first rotation and reversed in the second. The receipts record the planned order and can be resumed by method. They lack timestamps and process identifiers to verify the execution chronology of resumed methods. The `peak_kib` field is a process high-water mark. [Readout request and runner](../../selection/timed.py#L109-L244) · [Attention request and runner](../../selection/timed_attention.py#L76-L167) · [Telemetry polling](../../../tc-overnight/checks/night_guard.py#L63-L67)
- Direct full uses one full query and 64 full candidate evaluations for cosine keys. It carries out pair contractions for norms and query dots. The direct full result is the reference order. An approval returns the proxy order with its gate's assurance. Materializing the selected model update, building an all-pairs Gram, and explicit autograd auditing are outside the clock. Direct proxy routes score one partial query and 64 partial candidates. In the primary Kendall route a refusal keeps all 32 full pilot keys and completes the 32 missing ones. In the primary recall and direction routes the scan stores all 64 reverse tapes while producing readout keys. It then consumes each tape as a probe or during completion. Thus all three primary gate routes made 2,048 full candidate evaluations each over the 32 timed calls, plus 32 full queries each. The direction route also sums a selected readout coordinate over the centered provisional update. That sufficient nonzero witness was true on all 32 direction calls, and the clean test refused all 32. [Readout request](../../selection/timed.py#L119-L191)
- The attention pilot also pays for one full query. It derives both keys from each full probe, then obtains the other 32 proxy keys through a forward through all layers and a reverse sweep cut at the output of block 3. The sweep retains the intervening paths through the final two MLPs and final normalization. The scored gradient coordinates are only the readout and the two attention groups. Across 32 timed releases it made 1,024 full and 1,024 partial candidate evaluations. The attention runner's direct full comparator contracts the active and remaining coordinates separately using the same full factors. The refusal branch would retain 32 full keys and compute the others. Every recorded attention Kendall call passed, including the development calls, so this branch's latency and live behavior remain unmeasured in the pinned evidence. [Attention request](../../selection/timed_attention.py#L21-L114)

## Guarantees and scope

The archived uniform-32 bound applies to one fixed pair of total orders and a fresh uniform draw without replacement. A full-order failure has at least 505 discordances. The event of sampling at most 48 has probability bounded by 0.04974234. The clean 31-probe recall rule draws 9 insiders and 22 outsiders. A bad top-16 overlap provides five displaced insiders and five incoming outsiders. Seeing at least one of each refutes cleanliness, giving the bad-panel bound $1683/39104$. The clean 62-probe direction rule draws all 16 insiders and 46 outsiders. At least one incoming outsider exists for a bad direction after a nonzero visible witness, and missing a fixed such outsider has probability $2/48$. Each bound concerns false release of its own target on a fixed bad request. The bound supplies neither conditional error among releases nor a simultaneous guarantee for several tests. Timed reuse of a draw checks repeatability. [Uniform pilot proof](../../../tc-overnight/t/theory/pilot_kendall.md) · [Uniform bound transcript](../../../tc-overnight/t/theory/uniform32.txt) · [Clean recall bound](../../../tc-overnight/t/theory/minimax.md) · [Direction assumptions](../../../tc-overnight/t/theory/direction-cap.md)

The initial readout study planned its inputs before acquisition. The attention proxy was chosen using indices 0 and 1 after acquisition, with indices 2–7 marked held for the comparison. The two clock suites use different panels. The design therefore supports an attention within-cohort resident measurement on one checkpoint. It leaves new-checkpoint timing, attention fallback cost, and cold setup unverified. The ranking gates leave the deterministic individual cutoff criterion open. [Primary design](../../plans/heldout.md) · [Attention design](../../plans/attention.md) · [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)

## Reproduction

Run from the repository root. The replay ran with Python 3.11.15 and the standard library, in about one second. It reads retained clocks and Gram tables. A fresh benchmark would require the guarded worker and an authorized checkpoint load. [Worker plan](../../plans/worker.md)

```sh
set -e
r=artifacts/tc-followup/reviews/clock-primary
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c artifacts/tc-followup/selection/timed.sha256
shasum -a 256 -c artifacts/tc-followup/selection/primary.sha256
python3.11 -B "$r/replay.py"
```
