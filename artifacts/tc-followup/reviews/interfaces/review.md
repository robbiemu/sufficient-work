# Exact information in two reduced calibration services

**The revised bounds hold for the fixed public W4A8 bank.** This internal Codex review checked [the interface result](../../interfaces/README.md) at manifest `fdef0914376ecff49c2756279b1682f811a43cf0875f1c171864b0d9521f31ef` on base `8e0069e1566e73d77940a5c363b619a09b0ceaa7`. I used the [previously checked counts and prefix correction](../price-challenge/review.md) as inputs. The [pinned replay](../../interfaces/check.txt) matched byte for byte. [Independent checks](check.py) · [Output](check.txt) · [Inputs](inputs.sha256)

## What the oracle identifies

The public cell bounds give $gR<2L$ for both lists. Deviations of a subset sum from its size times the mean are at most $gR/4$, with zero deviation at sizes zero and $g$. Adjacent cardinalities therefore have disjoint, increasing ranges in both price and gain. At an inclusive rational ceiling the optimal count is the largest affordable one. For value queries it is the nearest integer to $g(f_0-f)/(f_0-f_g)$, with a strict margin. The replay uses integer comparisons and searches both extremes of the public 138-bit range.

The value curve fixes both empty-mask losses and the multiset of pairs. At each first affordable count the forced price prefix can vary only within its last price group. The largest remaining first gains there give the optimal loss differences, even if witnesses change. Conversely this multiset and the offsets suffice by enumeration. At most $76!$ labelings share one curve. The resulting lower width is **15,558 bits**. The finite query grid also lets one fix source-independent random coins simultaneously for zero-error protocols with a sure cap.

Masks alone give the second offset and every labeled price by differencing masks at the ends of price runs. In the replay, the one- and two-tile witnesses from three ties are disjoint. At the largest cost of each fixed count, strict first gains give the entire priority order. If every first gain is equal, any maximum-count mask is optimal, so even the full transcript for a strictly ordered source can be legal with these ties. An additive first-loss offset never changes the set of legal answers.

## Address and choice checks

The codec takes all-/7 baselines and signed /8 changes. Sorting the second changes and then the paired first changes canonicalizes simultaneous relabelings. For $g$ sorted digits over $n$ values the $g+1$ gaps, including both ends, form a weak composition of $n-1$. The mean minimum is therefore $(n-1)/(g+1)$. Subtracting the box on $n-1$ values at positive shifts independently recovers the sorted radix using the frozen affine lines. The cumulative floor difference covers at least the floor of each individual mass. Tail subtraction preserves that allocation with repeated digits and a forced final maximum. The singleton test rejects all four spare addresses, including two entire interior blocks. A full bank with three different prices round-trips in **15,559 bits**, or 1,945 bytes padded. The exact minimum remains open by one bit.

For lexicographic priority, cancel common tiles. With largest differing index $j$ and $h$ tiles per side, the smallest $h-1$ companions and the largest $h$ opponents below $j$ are disjoint since $2h\le j$. This realizes the worst comparison. Greedy inclusion is valid exactly when the cheapest completion fits. The criterion matched all 7,776 six-tile gap words tested, and 14,343 queries matched exhaustive optimization. The lower and upper widths agree at **7,964 bits** for public priority and **8,334** for private priority.

On the whole bank the original window count proves **8,340 bits** necessary. Subtracting the minimum first gain leaves at least one zero among $g$ digits, giving the **15,717-bit** sufficient width. The witness argument needs unequal tested gaps for a strict decision. With consecutive prices and first increments $(0,1,2,3)$, both 14 and 23 win. Checking every 74-tile candidate reproduced the tie and the two neighboring strict cases. The revision states this exception and permits skipping task one under a trusted public-priority promise. A [separate extension](windows.md) increases the lower count using earlier cheap partners.

The [calibration question](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) also asks about total work. Polynomial address arithmetic assumes public bounds and exact integer units. General optimization may still enumerate $2^{76}$ masks. The [trained-model serving comparison](../../plans/serving.md) is outside this proof audit.

## Reproduction

Run at the repository root with Python 3.11.15 on one CPU thread.

~~~sh
set -eo pipefail
x=artifacts/tc-followup/interfaces
r=artifacts/tc-followup/reviews/interfaces
shasum -a 256 -c "$r/inputs.sha256"
shasum -a 256 -c "$x/inputs.sha256"
(cd "$x" && shasum -a 256 -c SHA256SUMS)
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/check.py" | cmp - "$x/check.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
python3.11 -B "$r/windows.py" | cmp - "$r/windows.txt"
~~~
