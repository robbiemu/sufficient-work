# How many bytes preserve the optimum?

For the two measured W4A8 menus, **every first-error value at every second-error budget** can be retained on all 168 projections at 3.50 bits per weight plus the binary16 row scales. The threshold is sharp for each projection and policy within the specified packet format. Requiring every possible mask to fit is stronger and fails once.

[First plan](../plans/low-bits.md) · [Packet format](../shared/theory/low-bits.md) · [First measurements](transfer.json) · [Independent transfer check](../reviews/transfer/review.md) · [Rate-constrained plan](../plans/wire-frontier.md) · [Exact thresholds](wire.json) · [Independent price check](../reviews/wire/review.md)

## Check before shipping

An inference worker can receive a single calibrated projection for two populations, unpack it once and then use the ordinary W4 integers. Three low bits pick the representative in $[-4,3]$. Within $[-7,7]$, a nonzero residue has just one alternative. For instance $-4$ and $4$ have identical low bits. An exception mask restores the intended values. In each group of 16, two tag bits specify zero, one, two or more exceptions, separating the two-exception case from the denser case. The four block lengths are 50, 54, 57 or 66 bits. The fixed tag counts $1,16,120,65399$ force the additional 0, 4, 7 or 16 bits under this separate-field convention. These are bounds for this format on the full alphabet.

Count the exceptions of each proposed word. Few exceptions can occur naturally when row maxima exceed most magnitudes. Pay for counting them. Sum lengths without intermediate padding, round up once, take the cheaper of this and direct W4, add one format byte in either case, and add two bytes per scale. Summing worst-case block lengths **per selectable group** before rounding gives an all-pattern check with no product evaluation. With the physical scales paid separately, it passed 167/168 at 3.50. With the scale bytes inside the allowance only 163 passed. Every one of the original 540 saved tiled witnesses passed the primary rate check.

Projection 1 is the exception. Its 128 rows of width 896 allow 50,432 bytes including scales. Uniform divisor 8 takes 50,657, but the stored tiled optimum uses only 49,590. Thus failing the simple sufficient condition need not change a single attainable optimal loss. Across all projections the sum of the individual worst-pattern packets is 152,280,028 bytes including scales, saving 27,241,508 versus unframed W4. This does not reduce the decoded weight bank or the A8 bytes. Discarding the exception information changes millions of levels.

## Exact answer with a second loss and a rate limit

Use the [registered two-batch problem](shared.md) and either its activation rule or the [joint menu](private.md). Within each allowed activation choice accumulate triples of unpadded length, second error and first error. Discard only dominated or duplicate triples. Adding a common completion preserves weak dominance. Padding once, applying the direct fallback and adding fixed charges also preserve it. Combine the allowed activation choices after the per-choice calculation. Filtering the final list by length and second loss gives a matching lower bound and an attaining mask for the smallest first coordinate. If the filtered list is empty there is no allowed packet. This is a per-draw ceiling.

For each nondominated unrestricted loss pair find the cheapest witness of **that pair**. The maximum of those prices is necessary, since at the pair's own second coordinate preserving its optimum requires both losses. It is sufficient because the same witnesses serve every budget between changes. A joint tie can lower a required price. The [proof and synthetic check](../shared/theory/wire.md) identify exactly what to minimize. In the measured data the highest required rate was $49799/14336\approx3.473703$ bits plus scales, at position 166 for both policies. On 123 positions holding all values requires strictly less than holding all masks.

| Weight rate plus scales | Every value | Some feasible, incomplete | No feasible packet | Original midpoint, base | Original midpoint, joint |
|---|---:|---:|---:|---|---|
| 3.25 | 12 | 24 | 132 | 12 equal, 156 infeasible | 12 equal, 1 worse, 155 infeasible |
| 3.50 | 168 | 0 | 0 | 168 equal | 168 equal |
| 3.75 | 168 | 0 | 0 | 168 equal | 168 equal |

The columns compare each policy with its own unlimited answer. At 3.25 the sole feasible but worse joint midpoint is position 118. A limit of 1,772,288 bytes admits arm 11 and mask `0x2bbd` at 1,770,769 weight bytes. Preserving all values needs 1,773,436. The base midpoint there is infeasible. The fixed activation fields are additional.

```sh
python3.11 -B ../shared/wire.py 1 middle 50432 --policy base
python3.11 -B ../shared/wire.py 118 middle 1772288 --policy joint
```

## Charges and qualifications

The 672 paired round trips returned the same decoded fields. In aggregate direct W4 packing, unpacking and verification took 2.102, 8.145 and 1.412 s. The framed method took 11.676, 4.937 and 1.415 s. Encoding more than consumed the unpacking improvement. Total measured setup and wall time for rebuilding and checking words and these trials was 58.471 s. No physical transmission was timed.

The separate price calculation completed all projections, with 38,165,684 expansions, 40,137,327 second-sweep rows and 4,686,576 exhaustive rows. Peak retained prefix size was 11,910 and peak process memory 44,828 KiB. Recorded elapsed times sum to 62.241 s including 14.882 s search, 34.326 s second sweep, 5.699 s exhaustive checks and 5.342 s output preparation. Add the [upstream calibration](private.md), [worker overhead](resources.md), storage and any later queries. The compressed receipts occupy 2,199,043 bytes plus reservations and logs. The [independent verifier](../reviews/wire/check.py) repriced 487,225 saved entries and checked all partially covered cases by enumeration. Completeness elsewhere also uses the recurrence and implementation checks.

For a different finite side message, a **single scalar correction** chosen from an installed dictionary, [the interval result](../shared/theory/side-index.md) gives a sharp count of disjoint admissible intervals for deterministic delivery or for all priced tests under mixing. [Review](../reviews/side-index/review.md). That theorem optimizes which levels are installed. It supplies no optimality claim over arbitrary W4 packet formats.
