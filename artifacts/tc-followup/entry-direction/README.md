# Proving a good direction without deciding who wins

For **73 of 104 first validation queries** the direction check stopped with several different top sets still possible. In one case 77 sets were possible. Every one had to give a centered cosine of at least $4/5$ with the proposed update. This is a deterministic guarantee in the [ordered oracle](theorem.md). These are retrospective Pythia counts. We had already seen the outcomes before designing the test.

[Plan](../plans/entry-direction.md) · [Proof](theorem.md) · [Reader](reader.py) · [Costs](counts.txt) · [Receipts](prices.csv) · [Joint service](../ordered-direction/README.md)

## Why an unknown row can be safe

Take the full query and proxy, complete the proxy's top 16 rows and consider the remaining candidates in order of their best possible score. A challenger that enters the top 16 must beat a finished score. If that score exceeds the remaining query length in the same units, a very long hidden gradient cannot do it. The hidden vector must lie in a particular ellipsoid. Calculate the largest change of the difference of the two updates from possible entrants. The unselected candidates move both updates together. Check the [worst common displacement](../ordered-direction/theorem.md#one-quartic-is-enough) on every possible top set. Use integer units and outward bounds.

At a common depth, with at least two free outsiders for each possible set, the mathematical test is necessary and sufficient under the stated positive cut and nonzero visible sums. At mixed depths the enclosure can be loose. The implementation also caps enumeration at 256 possible sets, testing the finished set first. On an inconclusive result purchase another block. After the winner set is determined advance the shallowest unfinished group together. Pay for full scoring on a refusal. No proxy-only authorization is issued on a full fallback.

## What it costs

Use the [same panels and charges](../ordered-direction/README.md#counts), fixed order, cached full validation query for one request only and no prior candidate record. *Deeper* means paying each row through the first prefix containing 90% of validation gradient energy. *Early* counts approvals before completing all rows. *Several* counts those where different winner sets are still realizable. *Lower* is the [one-row necessary cost](theorem.md#a-lower-bound-on-this-panel), charging full on bad requests. *Wait* runs the same priority path with the variable-set test disabled. All comparisons count full fallback and a compulsory proxy prefix, with resumption unless marked restart.

| Proxy and requests | Good | Early | Several | Lower | Priority | Wait | Direct | Restart priority |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Readout, first 104 | 8 | 8 | 5 | 46,320 | 46,473 | 46,499 | 47,616 | 206,135 |
| Deeper, first 104 | 100 | 76 | 73 | 35,568 | 36,677 | 37,027 | 47,616 | 120,220 |
| Readout, mean 104 | 2 | 2 | 2 | 47,232 | 47,302 | 47,315 | 47,616 | 211,311 |
| Deeper, mean 104 | 103 | 92 | 76 | 32,305 | 33,675 | 34,218 | 47,616 | 106,475 |
| Readout, all 1,560 | 53 | 53 | 35 | 705,275 | 706,769 | 706,934 | 714,240 | 3,153,200 |
| Deeper, all 1,560 | 1,519 | 1,265 | 1,093 | 508,502 | 529,569 | 536,376 | 714,240 | 1,760,582 |

Every early decision agreed with the reference. On the first 104 deeper requests the priority rule paid all blocks on 3,190 of 6,656 rows. Of the 76 early approvals, 23 had different actual and proposed sets. The remaining 28 requests include all four bad directions. The one-row lower bound is attained on 49 of the 100 good requests. A breadth step that advances a shallowest row when the cut is too low needed 36,712 visits, with 74 approvals under set uncertainty. It also spent 47,010 visits for the readout. No schedule was chosen after inspecting which was cheaper.

Waiting for certainty costs only 350 more visits across the first 104 deeper requests. Most of the gain over direct scoring comes from ordered access. On `hellaswag4-text` the cut was high enough after 244 of 384 visits, with 16 full rows. The actual proxy retained 15 true winners. The [reader](reader.py) proved the direction across 77 sets. On `70-math` the direction missed even with 14 hits and the request cost all 384 visits.

Add 744 single-query blocks to each first-query comparison, 744 batches containing 2,976 individual query blocks for means, or 11,160 batches with 23,808 individual blocks across the overlapping subsets. Also charge the query and candidate forwards, readouts and storage of paid vectors or sufficient products. The common deeper prefix is 20,608 of the 36,677 first-query visits. Restart counts buy that prefix once and then restart to each later depth, including forced rows. Additional readouts and activation costs depend on implementation. Computing the actual centered update generally still requires the whole pool.

The first deeper priority run tried 569 bounded menus, deferred 282 oversized menus and checked 3,017 alternative sets in 3,106 total geometry tests. Sorting, forming the Gram quantities and testing sets are extra. A direct implementation can sum paid coordinates for every trial. A simulation with precomputed Gram entries needs quadratic work in the number of rows per set, fixed-degree polynomial operations and up to 24 rational bisections for the radius bound. Bit complexity depends on the inputs. The extra work can easily exceed 350 saved visits. These counts give no speed claim or post-training endpoint.

## Exact control

Query $(2,1)$, first coordinate visible. Fifteen initial winners are $(1/50,1/100)$. The next winner is $(1,0)$. A challenger has visible coordinate one and a later ID. The 47 remaining rows have visible coordinate $-(10a-29)/470$. Here $a=8$ or $6$. The visible scores of the first 17 tie. Once the 16 proposed winners are paid, the challenger enters exactly for hidden coordinate $0<u<4/3$. Both possible visible centered sums are $a$ in the scaled convention. When the challenger enters the hidden difference is $-4u$. The common test becomes $4a^2\ge9(4u)^2$.

At $a=8$ all possibilities pass. We can stop after 16 purchases. At $a=6$ take $u=6/5$ and one loser's hidden coordinate $45/100+u$, the others zero. The updates have cosine $21/29$. With $u=0$ the set stays fixed and passes. Both panels give identical first 16 replies. The safe reader has to continue. [Integer test](controls.py)

## Reproduction

Python 3.11, standard library, one bank at a time. Check from repository root with assertions. The receipts include both schedules and waiting on all 15 overlapping subsets. Passing `0` to the replay limits it to the first queries, with the same header.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
d="$x/entry-direction"
shasum -a 256 -c "$x/cutoff/inputs.sha256"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/controls.py" | cmp - "$d/controls.txt"
python3.11 -B "$d/report.py" | cmp - "$d/counts.txt"
python3.11 -B "$d/replay.py" | cmp - "$d/prices.csv"
~~~

How much of the remaining gap to the one-row bound is required by changes to several candidates at once?
