# A sharp side-index law for nested scalar grids

A shared calibration offset may have to serve two batches with different clipping errors. Under a finite, paid offset dictionary, the exact converse is a **count of disjoint intervals**. It can be strictly stronger when the offset must work deterministically than when losses are averaged over the encoder's coins. The number of supported states can be much larger than the number of entries in the dictionary. The formula below does not search subsets of dictionary entries.

This is a scalar nested-grid example of the rate and overload issues in [Open Problem 4](https://arxiv.org/html/2609.05641v1#S10). A second application below is **lossless** distribution of previously calibrated weights. The two codecs charge their side information differently.

## A common coarse correction

Suppose a row or group of rows undergoes a common shift, such as a change in a group zero point. Send the low $r$ bits of every fine-grid weight integer. In each scalar coordinate the grid has spacing $\Delta$ and the coarser spacing is $2^r\Delta$. Clip before integer conversion at the stated endpoints and use nearest-even on the fine grid. Decode the residues provisionally on a public range of $2^r$ consecutive integers. With a further shared index, add a public integer direction times an integer number of coarse steps. Every reconstruction has the transmitted low bits. This gives an ordered list of allowed reconstructed matrices
$$
                 U_j=U_0+jD,\qquad j\in J,
$$
where $D$ contains the signed coarse steps and $J$ is a finite ordered list of integers. Omitting levels is allowed. Require all these decoded values to be legal. There is no component clipping after the addition. After choosing $j$, the same $U_j$ serves both products. Fixed outer axes and identity inner change are enough.

Fix a finite set of possible states $u$ having the **same received base information**. This includes any paid scales, predictors or mode that makes the correction list available to the receiver. The first and second request words $V_{ut}$ are fixed by the contract and conveyed at their stated private rates. They can be actual activations or clipped, quantized approximations. The offset dictionary for the base information cannot adapt to the private requests. The sender observes the state and may select one of $M$ entries from **one preinstalled sublist** of $J$. It knows both requests at selection time. The receiver stores the chosen weight once. There is no free update to the sublist between draws. No independence or unbiasedness is imposed on the choice.

With $P$ weight entries the weight message costs $rP+\lceil\log_2 M\rceil$ bits plus all specified base information. Charge the private messages once each. The installed table can use $M\lceil\log_2|J|\rceil$ bits, in addition to public step, direction and range parameters. Multiple base patterns may have their own preinstalled tables. Charge storage for each table and take the maximum common index width over patterns. A state-dependent table chosen at dispatch would have to be sent and changes this model.

Against the original products $C_{ut}$ before clipping let
$$
  c_{ut}(j)=\|U_0V_{ut}-C_{ut}+jDV_{ut}\|_F^2,\qquad
  D_t=\max_u \mathbb E[c_{ut}(j)\mid u].
$$
The maximum is per task. The two expectations on each state use the same law. This is worst-case across states and average over any encoder randomization. The three coefficients of the quadratic are just the squared base residual, its doubled inner product with the correction and the squared correction norm. They depend on the **signed** relation of overload to the correction, even when the exact output norm is unchanged. These coefficients and the charged reconstruction list suffice. More generally the argument works for any two costs convex in this common scalar order.

## A packing certificate at every pair of budgets

Set the desired first and second limits to $x,B$. Reject an empty statewise feasible list in the following tests. Otherwise each test asks for the fewest elements of the ordered list meeting a family of intervals.

**Deterministic.** Include for each state the one interval of indices with $c_{u1}(j)\le x$ and $c_{u2}(j)\le B$. Convexity makes the intersection consecutive in $J$. A sublist meets all these intervals if and only if a deterministic assignment works, by taking a member at each state.

**Stochastic.** For every state and every $0\le t\le1$ include the interval
$$
 I_{ut}=\left\{j\in J:\ (1-t)(c_{u1}(j)-x)+t(c_{u2}(j)-B)\le0\right\}.
$$
A feasible sublist must meet them all by averaging. Conversely fix any sublist meeting them all. At a fixed state the convex hull of its loss pairs plus the nonnegative quadrant is closed and convex. If it omitted $(x,B)$ a separating linear functional would be nonnegative on the quadrant, and normalization to sum one gives some $t$ contradicting the intersection test. Equivalently, minimize first expected loss using the chosen entries under the second limit. An optimum uses at most two entries by a simplex with one budget constraint. Two entries with second losses on opposite sides of $B$ can use the unique mixture meeting $B$. The one- and two-entry checks recover a realizing encoder with exact probabilities for rational data. A distribution over different entire tables is excluded.

For each state interval membership can change only at the zeros in $[0,1]$ of the affine functions of $t$. Ignore identically zero functions when making the event list, keeping their index always eligible. Include the endpoints, all such events and one midpoint between consecutive events. This finite list accounts for equality exactly. It has at most $2|J|+3$ tests per state.

**The minimum number of shared choices is the maximum number of pairwise disjoint test intervals**, or infinity if one is empty. Repeatedly pick the right endpoint of the remaining interval with smallest right endpoint and delete the intervals it meets. Every survivor starts strictly after the chosen endpoint. The intervals used to make the picks are disjoint and force at least as many distinct entries. The picks attain the bound. Thus even a negative answer has a certificate, either one empty interval or $M+1$ disjoint intervals. The adversarial states and, for randomized codes, prices witnessing them need not agree.

## Entire error curve and work

At any fixed second budget run the second-only deterministic test first. This also tests stochastic feasibility since an average cannot improve the minimum second loss. On success make the finite list of all single-state first costs from feasible entries and, for stochastic codes, all costs of two-entry mixtures meeting the second budget strictly between their two second costs. Every sublist's best worst first cost belongs to the list. Indeed the encoder can independently minimize per state and the largest of the minima is attained on some state. Binary search the sorted list by the certificate test. The first successful value and its encoder are optimal. Failure at the previous candidate gives a matching lower certificate by discreteness of this candidate list. At the first candidate the list itself supplies the lower bound.

With $s$ states and $q=|J|$ the candidate list costs $O(sq^2)$ operations before sorting. A straightforward stochastic test takes $O(sq^2+sq\log(sq+1))$ arithmetic including sorting and evaluating each event, then linear interval scanning. One can instead update the ordered set of valid indices at event groups. The deterministic test can use one linear scan per state. Candidate costs and events are rational for rational data and rational budgets. To publish a single description valid for all real $B$, the single-state candidate functions are affine segments in $B$ with the singleton entries extended as rays. Their endpoints and pairwise intersections partition the budget line. In each open piece every sublist sees the same candidate order and availability, so an optimal sublist at one point stays optimal throughout. Check the boundaries separately. Encode probabilities as functions of the budget. This can require quadratically many candidate comparisons before merging adjacent pieces. These counts exclude integer bit costs and acquiring the base products and corrections. Forming $U_0V_{ut}$ and $DV_{ut}$ costs two matrix products per state and task if uncached. There is no saving claim for inference.

### Four allowed corrections, two possible states

Take scalar weights $A=2,4$, unit grid, clip to $[0,8]$ and send one low bit, here always zero. Decode initially on $\{0,1\}$, use $D=2$ and $J=\{1,2,3,4\}$. Private inputs are 1 and 2 on both states. Clip each to $[0,1]$ and send the nearest bit, here 1 and 1. The decoder returns $2j$ twice. Thus the costs are $(2j-A)^2,(2j-2A)^2$. The common correction is the only choice.

At $B=2$, one correction is infeasible. The second-only intervals force index 2 for $A=2$ and index 4 for $A=4$. With two choices the deterministic first optimum is 16. The randomized optimum is **14**. Use 2 on the first state and use 2 with probability $1/8$ and 4 otherwise on the second state. Its second-state losses are $(14,2)$. More weight on 2 would violate the second budget, giving the matching lower bound.

With three choices include index 3 as well. The second state can split equally between 3 and 4, giving first error 10 at the second budget. An encoder that could store different weights for the two products would reconstruct both exactly using the two respective indices on each state with a sufficient list. It would no longer satisfy the reuse constraint.

### Where interval counting can fail

Sending two copies of a scalar index through a componentwise clip **after** the common shift need not retain the condition. On the list $j=0,1,2$ let the decoded row be $(2j,\min(4j,4))$, the input $(-1,1)^\top$ and the target zero. The losses are $0,4,0$. The passing set at zero has a hole. The affine decoder hypothesis or a direct check of consecutive sublevels is needed. General enumerated lists still admit a finite hitting-set test by the same separation argument. The interval packing identity is no longer justified.

Run `python3.11 -B check_side_index.py` in this directory for the [independent subset comparison](check_side_index.py) and [transcript](check_side_index.txt). The related [transfer format](low-bits.md) instead charges for restoring every exact W4 weight without choosing a shared offset.
