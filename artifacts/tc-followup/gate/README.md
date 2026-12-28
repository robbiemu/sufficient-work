# An early direction decision with partial gradients

**On first-query key lines, the rule certified all 29 good directions before the last probe when given each missing length.** It refused the three bad ones and saved 862 of 2,048 candidate rows after fallback. Without lengths it saved 85. Checking lengths by computing full gradients spends the entire first-pass saving. These are retrospective probe counts.

The [safety proof](safety.md) covers every input in the observation model. Given the visible rows and full query, probe the 16 proxy winners first and the other rows by descending upper key. Charge the proxy, query and auxiliary information separately. Instead of trying to identify all the full winners, check the angle simultaneously for up to 256 possible sets. An inconclusive query or a bad proxy costs all 64 in the direction comparison. No direction check uses a pilot score from an unpurchased row. The full reference is revealed to the verifier.

## Comparisons

The [plan](../plans/direction-gate.md) and [implementation choices](../plans/gate-implementation.md) follow the [single-row study](../omission/README.md). Identical panels, queries and projections. Read each cell below as **early releases / full rows saved** in 32 requests costing 2,048 full candidates directly. Rank means Kendall at least .5, hits means at least 12 of 16, direction means centered cosine at least .8 with both updates defined. Joint requires rank and direction together. Each column runs on its own. The direct set decoder uses global upper-key order with the same information, returning the full set even if it disagrees with the proxy. It has a different target. Every tested assurance matched its reference. This is an audit of numerical Gram decisions, without new model evaluations or runtime estimates.

| First query | Length information | Rank | Hits | Direct set | Direction | Joint |
|---|---|---:|---:|---:|---:|---:|
| Readout | None | 2 / 4 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| Readout | Exact | 2 / 3 | 0 / 0 | 0 / 0 | 1 / 3 | 1 / 2 |
| Key lines | None | 32 / 268 | 32 / 210 | 2 / 85 | 2 / 85 | 2 / 50 |
| Key lines | Cap | 30 / 320 | 30 / 416 | 18 / 214 | 27 / 264 | 27 / 186 |
| Key lines | Exact | 32 / 715 | 32 / 1,030 | 31 / 758 | 29 / 862 | 29 / 654 |
| Chosen suffix | None | 32 / 291 | 31 / 308 | 3 / 117 | 3 / 117 | 3 / 76 |
| Chosen suffix | Cap | 30 / 359 | 29 / 514 | 19 / 311 | 27 / 370 | 27 / 256 |
| Chosen suffix | Exact | 32 / 855 | 31 / 1,158 | 32 / 929 | 28 / 1,019 | 28 / 786 |

The cap requires every hidden length to be at most the corresponding visible length. It failed on all readout panels and on two panels each for the other two proxies. With key lines one candidate broke the cap at `160-quartz1`, two at `160-wiki1`. For the chosen suffix there were 36 exceptions at `70-math` and two at `160-quartz1`. Each such request pays for full completion. One cannot simply assume the cap. With exact lengths the order can change relative to the less informed policy because the probe priorities change too.

For the separate four-query means, early direction decisions with key lines saved 213, 481 and 1,083 rows under no length information, cap and exact lengths. For suffixes the corresponding counts were 306, 600 and 1,293. With supplied lengths both probes of interest recovered all good directions early, 30 and 31 respectively. Readout alone gave no direction release. The four-query means share candidates with the first query. See [all counts](counts.txt), including the two direct decoders, the hindsight interval cost, perfect membership and cumulative coverage by probe cap. No favorable choice across those views is built into the guarantee.

## Where the savings came from

* **Set uncertainty.** First-query key lines with exact lengths saved 731 rows on 28 requests by waiting for identification on the same path. Checking multiple possible sets saved 862 on 29. It finished strictly ahead of the global direct set decoder on 27 requests. At `70-wiki1`, after 27 purchases there were 210 surviving sets. Every one passed the unbounded common-displacement test. The paid path did not identify the actual set until probe 44. The proxy in fact retained 15 winners. At `160-extract` two possible sets remained after 63 probes, both acceptable. Either direct decoder paid 64.
* **Before the first probe.** At `70-bool`, selecting the last three blocks by query energy and using exact lengths certified seven possible sets together, with the Kendall proof as well. At `160-bool` the exact-length readout needed 61 probes, a bounded common sum and eight simultaneous cases. That was its only direction release. The bounded refinement first proved a direction on just three requests over all information and query variants. In the other two cases it concerned four-query means, key lines and the cap. The simpler proof accounts for the main gains.
* **Checkpoint costs.** First-query key lines with exact lengths released 16 directions by 32 probes. For a policy that always completes on a miss at this cap the saving with early stopping is the sum of $64-j$ over those releases at $j\le32$. Checking only at 0, 16, 24, 32, 40, 48, 56, 60, 62 and 63 through completion saves 805 in total, compared with 862 checking at every prefix after 16. The suffix figures for the whole schedule are 928 and 1,019.
* **Limits.** Without the extra lengths the [pointwise obstruction](../reviews/panel-measurements/review.md) forces all 64 purchases on 27 of 29 good first-query key-line panels for any error-free rule. All 85 savings came from `70-bool` and `70-same`. Exact lengths remove the single-row obstruction in many places. That observation alone proves no simultaneous release.

## Work and replay

A fixed query costs one full validation gradient or the four-gradient sum, plus all projected candidate information. A suffix buys the chosen depth for each candidate. The key lines still need a reverse sweep to every block. Reading norms, validating the contract, arithmetic, retaining purchased rows or sufficient dots and finally forming the update all cost extra. If one starts by acquiring all lengths by 64 full passes, every nonzero initial saving in those columns becomes **zero**. Even when reusing lengths the direct method can retain full gradients if its storage budget allows.

For $n$ candidates, a simple implementation needs $O(n^2)$ visible dots, at most the same number of paid hidden dots and $O(n^2)$ rank comparisons per checkpoint. With the list of feasible sets capped at 256, testing the angle directly from Gram entries costs at most $O(n^2)$ arithmetic per set plus a bounded scalar search. The free common-displacement check needs only the switched hidden dots. The [simulator](rule.py) runs different decisions on one shared probe path and continues past early release for comparisons. Its 504 valid paths over all variants include 14,358 skips of oversized enumerations, 231,625 listed sets and 8,112 calls to the angle test in the multiple-set branch with early exits. These are whole-replay counters. A stopped service need not execute later branches. With strict inputs, [replay](replay.py) checks all 192 base cases against the original scores and every approval against the actual outcome, and requires that known one-row counterexamples have been purchased. The [split validation](../omission/README.md#cost-and-replay) establishes the required positive Grams for this corpus.

Use Python 3.11 with assertions, standard library. One single-thread replay took 7.97 seconds on the saved summaries. Keys did not tie or overlap after all 64 paid intervals. All comparisons are against these recorded numerical references.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/gate
shasum -a 256 -c "$d/inputs.sha256"
cd "$d"
shasum -a 256 -c SHA256SUMS
python3.11 -B replay.py | cmp - attempts.json
python3.11 -B summary.py | cmp - counts.txt
~~~
