# Independent review of the transfer ceiling

**Verdict.** I support the [proof](../../shared/theory/wire.md) and independently reproduced both exact all-value thresholds for each of the 168 projections, plus all three budget comparisons in the [report](../../reports/wire.json). This addresses the [supplementary question](../../plans/wire-frontier.md) for the two frozen menus. The proof revision is `0ef0b1d7f1e36e5d7914f0d74805e1d9e9517c21e3735eb8bcd4394bfd461258`. The report revision is `09229beea9278e9a085035b425bb3fda447b0518123e0788eedc2be6ef1caecc`. See the [input hashes](inputs.sha256) for the remaining revisions.

## What the ceiling preserves

I assumed the [two batches](../../plans/shared.md), the [admissible activation pairs](../../plans/private-menus.md) and their prior coverage certificates. Each allowed pair admits all tile masks. For fixed activations, squared errors add over disjoint row groups. Unpadded lengths add because the [format](../../plans/low-bits.md) concatenates the fields and rounds only once. There are 48 residue bits, two tag bits and 0, 4, 7 or 16 side bits per block. The full price includes the scale bytes and one mode byte even on direct fallback. Both activation batches together add $64(k+2)$ bytes.

Within one arm a weakly better prefix admits the same completions. Induction therefore gives coverage of every possible triple by a retained witness. Rounding the total length and taking the shorter of two bodies preserve weak order. Repeating dominance removal then combining whole arms is safe. Thus a filtered minimum is attainable and lower-bounds every feasible answer. An empty filtered set certifies infeasibility when all required arms completed. This argument needs per-draw constraints. Allowing a distribution to exceed a ceiling on some draws changes the problem.

At a nondominated unrestricted pair $(b,a)$, querying the exact second loss $b$ forces both coordinates if the optimum is preserved. Among ties only the cheapest witness matters. Their maximum price is sufficient at every intermediate budget because the attainable set is finite. The mathematical conclusion covers real second bounds. The [query program](../../shared/wire.py) accepts exact rationals in physical units and aliases for the original tiled endpoints and midpoint.

A synthetic one-tile check uses prices 529 and 531 bytes. In order of increasing price, arm 00 gives loss pairs $(0,3),(1,1)$ and arm 11 gives $(1,1),(2,4)$. The first arm alone needs 531 bytes. Together they need 529. In the measured data I found **no tied nondominated unrestricted pairs** in either policy. Direct pricing of the original unrestricted masks attained all the measured minima.

## Independent numerical checks

The [replay](check.py) imports only the Python standard library. It checks the [source pins](../../shared/wire-inputs.json), both worker logs, the 168 reservations and completed receipts, and all three underlying numerical inputs for every projection. I reconstructed the physical unit ratios, grouped costs and lengths, and checked the activation menu against the saved class counts. The original factors, empirical exception counts and coverage certificates are upstream inputs.

* For the unrestricted pairs I eliminated any group choice strictly dominated in its two losses. An exactly tied group can take its shorter body. Enumerating the remaining conflicts needed 14,928 complete choices across 666 arms with at most 12 conflicts per arm. This recovered 540 base and 564 joint frontier pairs. Each threshold keeps the whole curve and one byte less loses a breakpoint. This shortcut applies only to the unrestricted pairs. A worse reconstruction can become useful under a byte ceiling.
* I decoded and priced all 487,225 saved entries, checked pairwise nondominance by merging adjacent price intervals, and recomputed all reported ceiling and midpoint decisions. Floors and all-value thresholds settle the empty and complete cases. I also enumerated every allowed mask at all 24 partially covered projections and at position 1, totaling 1,310,792 arm and mask combinations. At 1 and 118 I checked the entire three-coordinate frontier against literal sums and direct dominance tests.
* For arbitrary budgets elsewhere I rely on the induction and the checked [worker](../../shared/measure_wire.py) logic. The length sweep queries the smallest first loss up to the current second loss. The second sweep orders by second loss and queries minimum length over first-loss ranks. Equal triples use the smallest remaining tag. At each prefix, both process the same generated tuples. The worker asserts equality and also checks exhaustive paid triples through 14 groups. The stored stage sizes allow checking the work and cap arithmetic. They cannot reconstruct every intermediate tuple. I did not rerun large prefix searches.

| Bits per weight plus scales | All values | Partial | Empty | Original midpoint, base | Original midpoint, joint |
|---|---:|---:|---:|---|---|
| 3.25 | 12 | 24 | 132 | 12 equal, 156 infeasible | 12 equal, 1 higher, 155 infeasible |
| 3.50 | 168 | 0 | 0 | 168 equal | 168 equal |
| 3.75 | 168 | 0 | 0 | 168 equal | 168 equal |

Each comparison uses its own unrestricted first loss at the original tiled midpoint. Both policies peak at $49799/14336$ bits per weight plus scales at position 166. In each policy, 123 thresholds are strictly below the price of all masks. Position **1** illustrates why the 3.50 screen matters. The 50,432-byte allowance covers the 49,590-byte optimum and excludes the 50,657-byte maximum. Position **118** is the sole higher joint midpoint at 3.25. Its 1,772,288-byte limit admits arm `11` and mask `0x2bbd` at 1,770,769 weight bytes, or 2,082,193 bytes with activations. Base is infeasible at that midpoint. Both complete curves need 1,773,436 weight bytes there.

## Work, controls and limits

All 168 completed. The maximum expansion count per projection was 1,798,758 against 10 million and the largest retained arm prefix had 11,910 triples against 200,000. The code checks the work ceiling before expansion and the retained count just after pruning. Transient working memory includes the expansion, sort, previous curves and verification. The [transcript](check.txt) accounts separately for 38,165,684 expanded rows, 40,137,327 second-sweep rows and 4,686,576 exhaustive rows. Raw offline tags use 4,792,659 bytes across both policies. Completed JSON receipts with compressed indices occupy 2,199,043 bytes plus 49,954 reservation bytes and 35,304 log bytes.

Recorded projection times sum to 62.241 seconds, including 14.882 for search, 34.326 for the second sweep, 5.699 for exhaustive checks and 5.342 for output preparation within the build. The process RSS high-water mark reached 44,828 KiB. The [wrapper](../../checks/one_cpu.sh) and [guard](../../checks/night_guard.py) provide a lock, timeout, resource checks and deadline polling. The receipts omit external startup and guard intervals. The recorded sum alone cannot certify the full shared worker allowance or host telemetry. Upstream candidate creation, future queries and actual transmissions incur separate work.

For [question C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) this gives exact objective preservation at a stated rate and a charged table-based calculation. The evidence leaves open whether building and using a sketch saves total calibration work against full inputs. It makes no inference speed or unseen-task guarantee.

## Reproduction

From the repository root with Python 3.11 and assertions enabled, run the following commands. The independent check and the production controls are separate. Query timings vary.

```sh
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=artifacts/tc-overnight/reviews/wire
shasum -a 256 -c "$d/inputs.sha256"
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
(cd "$d" && shasum -a 256 -c SHA256SUMS)
cd artifacts/tc-overnight
python3.11 -B checks/night_guard.py --self-test
python3.11 -B shared/test_wire.py | diff -u shared/test_wire.txt -
python3.11 -B shared/wire.py 1 middle 49589 --policy joint
python3.11 -B shared/wire.py 1 middle 49590 --policy joint
python3.11 -B shared/wire.py 118 middle 1772288 --policy base
python3.11 -B shared/wire.py 118 middle 1772288 --policy joint
```

The guard self-test and all three recorded test lines passed, including 72 synthetic trials. The four query results were infeasible, optimal, infeasible and optimal. I also exercised the production tie, padding, direct fallback and work-cap boundaries with the following small control in `artifacts/tc-overnight/shared`.

```sh
python3.11 -B - <<'PY'
from fractions import Fraction
import wire
x = dict(g=1, m=64, k=16, arms=["00","11"], rates=[(3200,3216)],
         tables={"00":[((3,0),(1,1))], "11":[((1,1),(4,2))]},
         base=[(0,3),(1,1)], joint=[(0,3),(1,1)], middle=Fraction(1,2))
study=wire.build(x)
assert [study["results"][key]["all_answers"] for key in ("base","joint")] == [531,529]
assert [wire.price(x,z) for z in (3204,3208,4089,4096,4104)] == [530,530,641,641,641]
assert wire.build(x,work=1)["books"] == wire.build(x,held=1)["books"] == {}
short=wire.build(x,work=2)
assert not short["complete"] and list(short["books"]) == ["base"]
print("Tied prices, padding, fallback and partial-cap tests passed")
PY
```

This was an independent Codex agent review using Python 3.11.15, with no new model runs or external measurement.
