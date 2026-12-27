# Independent check of exact ceiling queries

The [serving comparison](../../serving/README.md) meets its [plan](../../plans/serving.md) for one attaining joint mask and both exact losses, or infeasibility. Across 168 maps the solved frontiers use **29,908 bytes** against **535,379** for the coefficient tables and 575,654 for the original packets. Every map saves space. This internal review takes the [prior packet check](../packet/review.md) as the link to the frozen calibration inputs. Under [criterion C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md), the frontier preserves the feasibility threshold and optimal first loss at every feasible ceiling. The table also prices arbitrary supplied masks.

## Decisions and charges

The [independent replay](check.py) decoded all five source frames per map, differenced their offsets and weight jumps, then searched the signed polynomial using sorted candidate unions. It recovered all 577 archived knots and witnesses. Separate packing reproduced both complete files byte for byte, including the 24-byte header, stream padding and 32-byte checksum per map. All-zero streams use shift zero and width one.

I replayed the [comparison code](../../serving/compare.py) with a counter replacing its clock. The two passes alternated and reversed method order. All 336 paired receipts matched on every non-clock field. Both paths used the same restored cells, shifts and queries. Each solved once, during table load or frontier construction, then cached the complete list and used the same lookup. Both checked witnesses. Readback checked every restored cell for the table and every decoded witness for the frontier. Every search reservation agreed, with 31,480 admissions per method per pass and peak reservation 311. All 8,560 replies matched at knots, adjacent ticks and gap midpoints, including infeasibility. [Replay output](check.txt)

The [archived clocks](../../serving/saved/pairs.json) sum to 0.453505930 s for the table and 0.307120093 s for the frontier across both 154-map comparison passes, from build through replies. Only map 131 favored the table, in both passes. Frontier builds cost more in aggregate. Every fresh load plus query batch favored the frontier. A persistent process can keep either index in memory. Common preparation took 0.169822132 s plus 0.000222625 s once for the ledger. Additional audits took 0.001891913 s and 0.001520994 s respectively. Adding the bound to every frontier build gives 0.417020546 s. A selection policy would also need the table widths. The bound alone returns a frontier byte limit. Order and replies are recoverable from the implementation and inputs. The receipts contain counts and digests. I checked clock arithmetic without collecting new timings.

## Limits and counterexamples

Each sign elimination preserves an attaining representative of every efficient pair. With $f$ free bits this leaves at most $2^f$ pairs. Dropping negative terms bounds the loss from above, and every common binary factor of the coefficients divides every loss. Together with $g+8$ mask bits this certified smaller storage on 152 maps, with 16 abstentions. The test fixed all bits on 83 maps. On map 005 the predicted and actual frontier both use 138 bytes for two knots. With a two-slot limit its search raises `Stop` because a transition reserves three slots.

Ties matter. Use one active weight row $(7,-4,0)$ and eight identical first-task columns $(4,7,127)$ in the first block, all other entries zero. Divisor 7 gives exact cancellation with either activation setting. Divisor 8 gives errors $-49/8$ and $-(49/8)(127/128)$. Weak dominance fixes the activation bit to one. The solver returns joint mask 2 while mask 0 also attains zero loss.

The [quantizer checks](examples.py) confirm the powers-of-four example. For the sum $S$ over divisor-7 tiles, the two candidate second losses have positive slopes proportional to $1/64$ and $(14400-49)/1024^2$. Their minimum strictly increases while first loss strictly decreases. Distinct base-four subset sums give all $2^g$ pairs. The frontier grows from 244 versus 320 table bytes at four tiles to 452 versus 389 at five. Twenty active tiles plus 56 zero tiles exceed the million-point cap by counting. Tile 21 would clip the divisor-7 scale to 65,504. This finite family limits explicit lists. It leaves open cheaper single-ceiling algorithms and total cost from raw operands with equal caching. [Examples and output](examples.txt)

## Reproduction

The [pinned inputs](inputs.sha256) include serving manifest `ee2c2fdfb35cbad1e938f89c125811ede75ec3ea9855d6a6a80bc1d4e1e4b3dc`. Run from the repository root with Python 3.11 and the standard library.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
r="$x/reviews/serving"
shasum -a 256 -c --status "$r/inputs.sha256"
shasum -a 256 -c --status "$x/serving/inputs.sha256"
(cd "$x/serving" && shasum -a 256 -c --status SHA256SUMS)
(cd "$r" && shasum -a 256 -c --status SHA256SUMS)
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
python3.11 -B "$r/examples.py" | cmp - "$r/examples.txt"
python3.11 -B "$x/serving/compare.py" --timing | cmp - "$x/serving/totals.txt"
python3.11 -B "$x/serving/boundary.py" | cmp - "$x/serving/boundary.txt"
~~~
