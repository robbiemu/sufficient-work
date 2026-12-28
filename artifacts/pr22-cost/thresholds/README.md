# Every winner survived. Every switching budget moved.

[Calibration study](../README.md) · [Exact check](check.py) · [Counts](checked.txt) · [Lean statement and limits](lean/README.md)

The floating control missed **none** of the 24,064 ordinary mask decisions on the three refreshed comparison sets. Yet it missed 8,764 of the 16,515 decisions at and next to the true switching budgets. We can explain the direction of every error using the same numerical records.

## A two-mask example

At first no mask fits. A mask $P$ becomes optimal at 3 ticks of allowable error on the second task. The better mask $Q$ becomes feasible at 9. Suppose a second table gives the same masks in the same order, at 1 and 11 respectively.

| Budget in ticks | Exact reply | Second table | What changed? |
| --- | --- | --- | --- |
| 0 | Infeasible | Infeasible | Nothing |
| 1, 2 | Infeasible | $P$ | The first switch came early. |
| 3 through 8 | $P$ | $P$ | Nothing |
| 9, 10 | $Q$ | $P$ | The second switch came late. |
| 11 or more | $Q$ | $Q$ | Nothing |

For ceilings 2, 3, 4 we see one error. For 8, 9, 10 we see two. A shift of one tick from 9 to 10 instead gives only one error in the second triple.

## Which budgets give different answers?

Use two completed services with the same ordered list of distinct winning mask labels. Include the first switch out of infeasibility. Let $b_i,h_i$ be their strictly increasing lists of switching budgets. At any nonnegative integer ceiling $B$, return the last affordable label, or infeasibility if there is none. Then

$$
\text{the mask replies differ}
\iff B\in\bigcup_i[\min(b_i,h_i),\max(b_i,h_i)).
$$

Each service admits a prefix of the list. The replies differ precisely when the prefixes have different lengths, since all labels are distinct. That happens precisely when some index belongs to one prefix alone. At index $i$ exactly one of $b_i,h_i$ must then be at most $B$. This proves the formula, including equality at the lower endpoint.

The formula allows overlapping intervals. For switches at 3 and 4 versus 6 and 7, the union covers four integer ceilings, although each of the two intervals has length three. Simply adding lengths would double count ceilings 4 and 5. Different winning lists can also produce errors with identical switching budgets. Exchanging the labels assigned at 3 and 9 is enough.

If $b_i\ge1$, $|h_i-b_i|\ge2$ and no other disagreement interval meets $b_i-1,b_i,b_i+1$, the three checks have an especially simple form.

| Change in the second-loss threshold | One tick below | Exactly at | One tick above |
| --- | --- | --- | --- |
| Earlier | Wrong | Right | Right |
| Later | Right | Wrong | Wrong |

The [Lean proof](lean/README.md) concerns **mask** replies, including infeasibility. Even two services that return the same mask may quote different prices. The empirical applicability checks follow separately.

## What happened on the measured inputs?

The [initial comparison](https://github.com/robbiemu/sufficient-work/tree/aed27307af9964dec029e434c144fbd1f659f0ee/artifacts/pr22-cost) supplied 412 projections on each of two populations. The 824 instances include development layers. Each was run in four method orders. We inspected the signs after observing the errors. This analysis adds neither a checkpoint nor a timing.

We checked the complete exact frontier for each table. On the archived floating cells, we then priced those same masks and proposed them in that order. The [independent verifier](../check_frontier.py) enumerates the remaining choices or constructs the frontier by merging sorted lists. It would reject a missing, extra or reordered winning mask. All 824 comparisons passed. This says nothing about the ranking of masks that never win.

Every one of the 11,951 switches moved by at least two $2^{-532}$ ticks. The relative change $|h_i-b_i|/b_i$ was below $5\times10^{-16}$ in every case. The enclosing intervals of successive switches were more than two ticks apart. The first-loss values of the winning masks also changed in all 11,951 cases. The floating control only returns a mask or infeasibility.

| Inputs | Maps | Earlier | Later | Ordinary errors / calls | Boundary errors / calls |
| --- | ---: | ---: | ---: | ---: | ---: |
| Qwen2.5-0.5B refresh, comparison | 154 | 149 | 344 | 0 / 9,856 | 837 / 1,479 |
| Pythia-160M refresh, comparison | 40 | 43 | 102 | 0 / 2,560 | 247 / 435 |
| Qwen2.5-7B refresh, comparison | 182 | 2,054 | 2,813 | 0 / 11,648 | 7,680 / 14,601 |
| All refresh comparison layers | 376 | 2,246 | 3,259 | 0 / 24,064 | 8,764 / 16,515 |
| All layers and both populations | 824 | 5,362 | 6,589 | 1,816 / 52,736 | 18,540 / 35,853 |

The four orders matched. Count one, including repeated requests. For the 376 comparison maps, $2246+2\cdot3259=8764$. Each early switch produced an over-budget mask. Late switches accounted for 440 false refusals and 6,078 feasible but more expensive replies. The [same check for all calls](checked.txt) also recovers every ordinary error. The sign here is that of a tiny change in the estimated second loss. It gives no indication of a reversed product or mask convention. [Separate sign checks](../REVIEW.md#which-signs-can-be-checked)

These budget probes deliberately target differences. They cannot estimate a deployment error rate. Knowledge of the exact switch locations would usually cost the very calculation a screen tries to avoid. For a prospective decision use proved enclosures and allow fallback.

From the repository root, after the [primary replay](../REPRODUCE.md), run

~~~sh
cd artifacts/pr22-cost/thresholds
python3.11 -SB check.py | cmp checked.txt -
python3.11 -SB lean/verify.py
~~~
