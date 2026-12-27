# Which budgets can we answer before computing the exact losses?

[Calibration study](../README.md) · [Proof in Lean](lean/README.md) · [Index](box.py) · [Receipt replay](check.py) · [Output](checked.txt)

Suppose the two losses of every option have rigorous error bounds. A mask for the weights is safe if **every table inside those bounds would choose it**. We can find all budgets with a safe answer, even when the set of winners changes across the tables.

On 376 refreshed comparison projections, the index alone decides 24,056 of 24,064 requests. One budget on a 7B projection needs more information. The client asked for it eight times. At all 16,515 probes of exact switching budgets and their neighbors, the index declines. The same difficulty explains why simply trusting floating point gives [wrong decisions](../thresholds/README.md).

## A hand example

Use two tiles, with the first tile at bit zero. Give the first one choices $(0,s)$ and $(10,3)$ in first loss and second loss, for $s=0,1,2$. Give the other choices $(1,0)$ and $(0,1)$. The first option of the first tile always beats its alternative. The only possible winners are masks 0 and 2, switching in at costs $s$ and $s+1$.

| Budget | $s=0$ | $s=1$ | $s=2$ | Safe answer |
| ---: | --- | --- | --- | --- |
| 0 | 0 | Infeasible | Infeasible | Need more information |
| 1 | 2 | 0 | Infeasible | Need more information |
| 2 | 2 | 2 | 0 | Need more information |
| 3 or more | 2 | 2 | 2 | 2 |

At budget 1 the two end tables miss mask 0. **Every** table uses it somewhere. There is **no** budget at which all tables choose it. The two switch intervals $[0,2)$ and $[1,3)$ overlap. [Tests](test_box.py)

## The information available

A projection has $g$ binary tiles. First loss $A$ and second cost $C$ add over the chosen options. All option losses are nonnegative integer ticks, independently variable within their own finite closed intervals. This product of intervals is the **box**. It describes the information the reader gets. No assumptions about statistical independence of rounding errors are needed. For a nonnegative integer ceiling $B$ minimize

$$K(m)=2^g A(m)+m \qquad\text{subject to } C(m)\le B.$$

Here $m$ is the unsigned mask in the [comparison convention](../controls.md). Different masks have distinct keys. Write $L(m),U(m)$ for the minimum and maximum of $C(m)$.

A **possible winner** wins somewhere in the box for at least one budget. A **certain reply** wins throughout the box at the particular budget under discussion. Uniform infeasibility is also a certain reply. A **common list** is a single complete ordered list of distinct winners, starting at the first feasible budget, valid for every table in the box.

### Find the possible winners

A rival $x$ uniformly dominates $m$ if its cost is always at most that of $m$ and its key is always smaller. The corner favoring $m$ puts its selected cells at their lower endpoints and the opposite cells high. At that corner **both** $C(x)-C(m)$ and $K(x)-K(m)$ attain their maxima simultaneously for every $x$. A matching tile cancels. At a differing tile take the upper rival cell minus the lower selected cell. For a key difference also multiply the price difference by $2^g$ and add $x-m$.

Therefore $m$ is possible exactly when nobody uniformly dominates it. A dominator excludes it everywhere. In the absence of one, $m$ wins at its own cost in its favorable corner. Otherwise the actual winner there would be a uniform dominator.

Starting with the empty prefix, extend each retained prefix by both bits. Delete the uniformly dominated extensions. A common suffix adds the same quantities on both sides, so a deleted prefix can be replaced under every completion. Dominance is transitive. A chain of replacements terminates because the key decreases at any one fixed table. Consequently any dominator lost by pruning also has a retained replacement. This proves that the final survivors are exactly the possible winners.

The [implementation](box.py) sorts each batch at the all-low table by cost then packed key. A dominator must precede the candidate and have a lower key there. A running minimum skips prefixes of the sorted list on which even this necessary condition fails. Only differing bits enter the exact pairwise comparison.

### Find all the budgets where an answer is forced

For mask $m$, set the first prices of its chosen cells high and all other prices low. Write $K_{-m}$ for the key at this adverse corner. With $S$ the possible winners, define

$$H(m)=\min\{L(y): y\in S,\ K_{-m}(y)<K_{-m}(m)\},$$

with empty minimum $+\infty$. The exact certainty region of $m$ is

$$[U(m),H(m)).$$

An interval is empty if its right endpoint is at most its left. Below $U(m)$ the mask can be infeasible. At or above $H(m)$ an adverse rival can beat it, since the box admits those adverse prices together with all costs low. Between the endpoints $m$ fits. If it lost somewhere, the actual winner there would be a possible rival with $L(y)\le B$ that still beats $m$ at the adverse prices. That contradicts $B<H(m)$.

The service is uniformly infeasible exactly below $\min_m L(m)$. Everywhere else outside those certainty regions, no mask or infeasibility reply is safe given this information alone. A priced reply also needs the chosen first loss to be fixed. For example, the only possible winner can have cost zero and price anywhere in $[0,1]$. Refining just that mask's first cells suffices once the mask is certain. A cap on computation can also force a refusal.

**Price alone.** Count infeasibility as a price above every finite value. Raising costs can only shrink the affordable set. Raising first losses can only increase its minimum or leave it unchanged. At a fixed absolute budget the price is therefore forced exactly when the all-low and all-high replies have the same price. Both endpoints belong to the box. If every mask has a strictly higher first loss at all-high, no finite price is forced. Any all-high minimizer would also fit at all-low for strictly less. Positive width for both first losses on a single tile suffices. [Lean statement and proof](lean/LossRectangles/Quote.lean)

At zero budget with zero costs and one tile, first losses in $[2,3]$ and $[2,2]$ give a fixed minimum of 2. The lower tie selects mask 0 and the upper table selects mask 1. With first losses in $[1,2]$ and $[4,5]$, mask 0 is forced and its price varies. [Both replays](lean/fixtures.json)

**A single query.** An alternative avoids forming $S$. Solve at all lower endpoints. If a mask $m$ wins it is the only candidate for certainty. Require $U(m)\le B$, then solve a second time at its adverse prices with all costs low. Agreement suffices by the same argument. For all budgets, only masks on the first solve's frontier can have a nonempty certainty region. For each of those, the first adverse switch with key smaller than its own gives $H(m)$. The [second construction](check.py) checks every resulting interval independently of possible-set pruning.

### When do we know the whole list?

Sort the possible winners at the all-low table. Test whether each adjacent pair has strictly increasing cost and strictly decreasing key **throughout** the box using the two extreme differences. This is necessary for the same complete list in every realization. It is sufficient too. At the cost of each proposed winner, all earlier ones have worse keys and later ones do not fit. Any true winner must be on the list.

With a common list the exact set of ambiguous budgets is

$$\bigcup_{m\in S}[L(m),U(m)).$$

At a budget inside any one interval the all-low table admits that label while the all-high table does not. Prefix lengths differ. Outside the union every label has fixed affordability. This is the [threshold argument](../thresholds/README.md) with simultaneous witnesses. It requires the same full list, including membership. For a single tile with choices $(1,0)$ and $([0,2],1)$, all costs are fixed but the answer at 1 can change.

**Two limits.** Repeat that last tile $g$ times. At budget $g$ any mask can be forced by setting the option-one prices to zero at its one bits and two elsewhere. There can be $2^g$ possible masks, although the all-low curve has just $g+1$. Conversely the box can overstate what is physically possible. Give two tiles zero costs, option-zero prices both one, and option-one prices constrained to $(0,3)$ or $(3,0)$. Mask 0 never wins. The box also allows $(3,3)$ where it does. Safety transfers to physical tables inside the box. Ambiguity need not.

## What the saved intervals actually certify

This analysis followed the [measured comparison](https://github.com/robbiemu/sufficient-work/tree/aed27307af9964dec029e434c144fbd1f659f0ee/artifacts/pr22-cost). For each projection take the first two-sided loss bounds of the global screen. All four orders have the same input digest. Build the index from those cells alone. Look up every ordinary ceiling in a byte copy of the index. Only then compare with the exact answers. Count one pass. The four repetitions test the same numerical inputs.

| Refreshed comparison maps | Common lists | Switches | Stored certainty intervals | Bytes | Need more information |
| --- | ---: | ---: | ---: | ---: | ---: |
| Qwen2.5-0.5B | 154/154 | 493 | 493 | 87,551 | 0/9,856 |
| Pythia-160M | 40/40 | 145 | 145 | 24,890 | 0/2,560 |
| Qwen2.5-7B | 182/182 | 4,867 | 4,828 | 843,028 | 8/11,648 |
| Combined | 376/376 | 5,505 | 5,466 | 955,469 | 8/24,064 |

* On Qwen2.5-7B layer 9, `gate_proj` has 296 tiles and 407 winners. At 101% of the previous minimum, the low and high tables land at positions 71 and 69. The exact table lands at 70. Positions start at zero. This one ceiling is used on calls 1, 9, 17, 25, 33, 41, 49 and 57. It explains every abstention in the table. The 9,048 replies that prove infeasibility count as decisions.
* All 51,224 first-loss cells in the refreshed comparison have positive width. The price criterion rules out a forced finite minimum at **any fixed absolute budget**, even for a caller asking only for that number. Every projection has at least one tile. This is a limitation of independently variable intervals. The original inputs can carry additional information.
* Across both populations including development, 823 of 824 projections admit a common list and 19 of these have overlapping bands. The exception is layer 6 of the 7B **prior**, `up_proj`. The exact frontier has 95 winners. There are 96 in the box. The extra one wins at its own favorable corner. It differs from the previous mask at tiles 169, 186, 206, 212 and 248, and from the next at the last four. The [full counts](checked.txt) include 3,376 ordinary abstentions in 52,736 calls and all 35,853 boundary probes. The prior schedule deliberately revisits its true minimum.
* All 824 indexes used 2,354,720 prefix extensions, 1,166,388 candidate comparisons and 5,766,058 differing-tile terms including the final checks. The largest batch had 1,084 candidates. Search can still be exponential. The replay caps extensions, visits and difference terms separately at 50 million and prefix points at one million per projection. On a cap there is no completed index. A production service must then charge exact work or return unknown.

## Does this fit in 16 GiB?

The [timed study](../RESULTS.md) processed each projection through all requests before moving to the next. At request 64 the 177 waiting global screens on the 7B comparison layers would together require 57,227,022,336 prepared weight bytes and 22,878,879,744 borrowed weight bytes if kept live at once. That is **74.60 GiB** before counting inputs and the rest of the service. For $m$ rows of width $k$, the prepared arrays include $8mk$ bytes for widened weights, $2mk$ for the two code matrices and $24m$ for row metadata. The borrowed FP32 array adds $4mk$. This is a sum of separate states, never a measured simultaneous allocation.

The interval index can be built and the prepared arrays released one projection at a time. Each record pays an 11-byte header, 32-byte checksum and minimum cost field. Its cost fields use the smallest common whole-byte width, and a mask uses $\lceil g/8\rceil$ bytes. Each nonempty region adds its two endpoints and mask. A zero stop denotes an unbounded ray. The caller keeps the projection order. The digest detects accidental damage to a record. It does not establish which projection it belongs to or authenticate its producer.

The 843,028 bytes for the 7B comparison are a serialized payload, excluding object overhead and any source for fallback. The [exact signed packets](../RESULTS.md) for the same maps use only **476,978 bytes** and answer more questions. This comparison offers a way of avoiding some exact products. It gives no storage advantage over the exact table here. Coverage alone cannot establish lower end-to-end cost.

After [checking the receipts](../REPRODUCE.md), run

~~~sh
cd artifacts/pr22-cost/rectangle
python3.11 -SB test_box.py
python3.11 -SB check.py | cmp checked.txt -
python3.11 -SB lean/verify.py
~~~

The [proof guide](lean/README.md) identifies the exact statements and the distinction between the exhaustive Lean reference and the Python search. The small tests include every two-tile box with endpoints in $\{0,1\}$ and variable integer examples.
