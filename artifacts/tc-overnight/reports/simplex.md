# Every mixture of four validation examples

**What the full rankings say.** On the 26 final subjects all 26 head rankings meet Kendall $\tau\ge1/2$ at the center, 24 meet it throughout the contracted simplex of radius $1/4$, and **16** meet it for every mixture. Checking only the [four rays](paths.md) would count 23 at full radius. Seven additional subjects have a failing mixture off those rays.

**What can be certified before finishing selection.** The optional pilot with additional geometry certified 23, 16 and 3 subjects respectively, with zero observed wrong assurances. Only the final four candidates were spared on each unrestricted pass. Direct full scoring is an important comparator here.

This is retrospective. We knew the ray results and used the same frozen subjects and scores. The policy and follow-up were each written down before their own calculation. They do not create another prospective test sample. They leave the [primary diagnostic](selection.md) untouched.

[Original plan](../plans/simplex-pilot.md) · [First outcomes](simplex.json) · [Extension](../plans/simplex-extension.md) · [Revised policy results](extended.json) · [Separate boundary witnesses](boundary.json) · [Initial review](../reviews/simplex/review.md) · [Extension review](../reviews/extended/review.md)

## Whole-region test

For radius $r$ the user can choose **any** weights $(1-r)u+r x$, where $u$ is uniform and $x$ is any probability vector on the four queries. Equivalently every weight is at least $(1-r)/4$. Use the [same stored keys](four.md), positive query norm checks and independent uniform prefix assumptions as in the [optional proof](../t/theory/optional-radius.md). The regions are nested. A fixed violating inversion graph in the smallest bad graph image suffices for the proof across the nested chain. The per-subject probability bound below 5% concerns the hypothetical procedure with the fixed chain, fixed orders and independent draw. It supplies no risk bound for picking a family after seeing results, nor a guarantee conditional on acceptance. Passing any valid sufficient check implies the count event used by the proof. Giving a second sound proof method to an unresolved prefix does not enlarge that event.

For each ID pair $i<j$, record one bit if $j$ outranks $i$. A difference of scores is affine. If a bit is identical at all four vertices of a cell, then it is identical throughout the cell, including its faces. This works for strict and weak sides because ID priority is fixed. Write $H_\cup,H_\cap$ for the bitwise union and intersection over head orders at the vertices, and likewise $F_\cup,F_\cap$ for full orders on the same prefix. A valid upper bound for the number of disagreements everywhere in the cell is the cardinality of
$$
 (H_\cup\setminus F_\cap)\ \cup\ (F_\cup\setminus H_\cap).
$$
The comparisons in that union need not be simultaneously realizable. Accept a cell only when this upper bound is small enough. An actual violating vertex rejects. Otherwise split an edge at the midpoint and cover the two closed children. At a cap withhold assurance for that prefix.

Consider two groups of 32 identical score rows apiece. Give the second group score zero in both modes and the first group scores $(-1,1,2,2)$ and $(-1,3,1,1)$ at the four vertices. Give the first group smaller IDs. Both center scores are 1 and on each center-to-vertex ray the signs agree including ties. At weights $(3/4,1/4,0,0)$ the two scores are $-1/2$ and 0. The priorities now reverse 1,024 pairs. [Synthetic checks](../t/test_simplex_pilot.txt) reproduce this and test isolated ties.

The same distinction occurs in the data. On [moral_scenarios](../t/four/four-14.json) the maximum on the four rays was 304. The mixture $(7,37,34,50)/128$ produced **525** disagreements, $\tau=23/48$. This is the truncated, degenerate subject discussed in [the numerical audit](four.md). It illustrates the scoring contract even with repeated rows. The other six newly failing subjects do not depend on this one example.

## Computation and failures

The [first implementation](../t/simplex_pilot.py) splits a longest Euclidean edge with at most 2,047 visits and depth 36. It approved 23, 11 and 0 with optional inspection. Across all 702 tests, including every prefix and full validation, 68 stopped unresolved. The full checks alone gave 26/0/0, 22/1/3 and 4/2/20 in verified, failing, unknown order. All initial approvals were verified.

The [extended implementation](../t/extend_simplex.py) works only on those 68 prefixes. It found 14 violations on rays, 18 more at weights from the 165 compositions of eight, then used the [rank-based split](../t/rank_simplex.cpp). It bisects the edge with the largest summed Kendall distance between its endpoints across both modes. The same bound licenses each cell. Of the 36 remaining cases, 27 passed, five failed and four reached depth 44. A returned unknown abstains at that prefix. The original optional pilot may still proceed to the next scheduled prefix. On international_law the moderate 56-prefix was undecided and 60 passed. A rule terminating at the first unknown would lose that authorization.

| Region | 64-ID check, pass / fail / unknown | Fixed 32 pass / fallback | Optional pass / fallback | Optional full / head-only candidates | Actual good after extra witnesses |
|---|---:|---:|---:|---:|---:|
| Center | 26 / 0 / 0 | 15 / 11 | 23 / 3 | 1,084 / 580 | 26 |
| Quarter | 24 / 2 / 0 | 1 / 25 | 16 / 10 | 1,492 / 172 | 24 |
| All | 16 / 8 / 2 | 0 / 26 | 3 / 23 | 1,652 / 12 | 16 |

There is a deterministic guarantee at the last stop. At 60 observations at most $2016-1770=246$ further pairs can disagree. A certified upper bound of 258 therefore gives at most 504 even without a random-sampling assumption. All three full-simplex approvals reached this stop, on formal_logic, college_computer_science and clinical_knowledge. Their small savings are the price of this particularly strong guarantee.

The two unresolved 64-ID cases had witnesses **at** the allowed count 504. The [separate equality audit](../plans/simplex-boundary.md) examined exact line segments from them. The segments toward vertex 1 for high_school_macroeconomics and vertex 0 for high_school_world_history include weights with 507 and 505 respectively, using zero-based IDs. Direct sorts at the [rational weights](boundary.json) prove both failures. Thus every full panel has a mathematical classification, with both diagnostic caps preserved. Similarly a moderate 60-prefix of college_chemistry reaches 268 against 258 allowed. The 56-prefix in international_law remains unresolved. These checks changed no approvals. All approvals in the table have full validation. A zero-approval cell gives no conditional error estimate.

## Cost

Charge 104 full validation examples in every policy, the common draw and two query Gram checks per subject. Direct scoring needs 1,664 full candidate evaluations, and can reuse the same coefficient table on future weights. The fixed 32 policies require 1,184, 1,632 and 1,664 full candidates respectively plus the balance in head-only scores. Full fallback reuses the probe. These counts simulate selective acquisition. To reproduce the evidence add [all four-query acquisitions](four.md) once, including the candidate bank, control, verification and retention work.

| Optional policy | Initial cells / order pairs | Extensions | Additional pair crossings on rays | Grid queries | Additional cells / order pairs |
|---|---:|---:|---:|---:|---:|
| Center | 86 / 86 | 0 | 0 | 0 | 0 / 0 |
| Quarter | 67,976 / 14,172 | 29 | 34,600 | 3,465 | 31,747 / 15,939 |
| All | 29,339 / 6,352 | 14 | 63,727 | 1,815 | 88,407 / 44,236 |

The [per-policy accounting](extended.json) includes coefficient rows reread from scratch, grid evaluations and split work. Add four ray scans and one ray witness reranking per extension, one repeated grid witness check per grid reached and one additional weight check per split call. The whole first analysis performed 165,997 cell visits and 34,400 order pairs plus 780 query support systems. The extension reread 3,856 row pairs and processed 8,910 grid checks, 228,254 pair crossings, 235,350 cell visits and 117,878 split order pairs. The separate boundary investigation spent 63 segments and 23,441 pair crossings plus direct checks. [Offline receipts](../checks/offline-times.json) give 1.757 s, 3.974 s including compilation, and 0.382 s respectively on the coordinator. Neither a live inference speedup nor an update-direction guarantee was tested here.

## How far the sampling cutoff can be pushed

The ranking policy kept the original 48-disagreement cutoff at 32. A [separate extremal calculation](../reviews/pilot57/review.md) allows 57 if independently justified deletions of 12 IDs can leave at most two inversion edges, or nine can leave at most 31, or seven universal vertices leave maximum degree three. Every bad graph in the union has probability below 5% of showing at most 57. A [58-disagreement witness](../t/theory/pilot-cover.md) exceeds 5% and satisfies both deletion conditions. Thus 57 is sharp for this union. We did not assume these population conditions on the measured tasks. The unrestricted sharp cutoff remains open.
