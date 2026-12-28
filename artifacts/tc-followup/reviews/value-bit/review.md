# Exact price without a mask on the fixed bank

**The revised 15,559-bit result holds.** The [revised proof](../../interfaces/value-bit/README.md) and [manifest](../../interfaces/value-bit/SHA256SUMS) have SHA-256 digests `22909e6476821682625150b03ca7a1e3be041ef1206ed93a21d5e3ebe6585cb5` and `9edfb2ddd3a47b4edf2941964d4f766001472dabb36688bba63f5fc2931e421c`. This internal Codex check covers the fixed weights and two public activation banks with 76 tiles, width 896 and 32 columns per task, the stated BF16 envelope and nearest-even quantization, including ties. The reader has no source access and returns infeasibility or the exact optimal first loss for every inclusive rational second-loss ceiling. Both fixed length and a worst-case prefix-free cap give the same width. The [priced mask](../price-challenge/review.md) costs 369 more bits.

## A missing term and its repair

The [first proof](../../interfaces/value-bit-first/README.md) at manifest `7a63c10deb121ffc973355c622f5317905b76489c26e3f8e0094e5b67db7dfb3` omitted a term in the comparison of baseline origins. At fixed gains the low word can change. This changes the true products on **all 52 high rows** in columns 0 through 12, even with their shared drives set to zero. The decoded products there vanish.

The [regression](check.py) takes shift zero and words $D, M/2, M-1-D$ on three tiles. On either task the two endpoints have the same tile gains. The high rows in those early columns contribute $3609348539672506121846784$ and $2839071306151130195558400$ ticks of $2^{-80}$. The first two private weights sum to at most $7/2$. Their private input magnitudes are below $1/2048$ in the first twelve columns and below $1/16$ in the thirteenth. Opposite drive pairs in the four-square construction cancel on these rows. The difference of the nonnegative sums divided by $R$ therefore has magnitude at most
$$
12(7/4096)^2+(7/32)^2.
$$
The revised proof charges this term. Together with all 11 low rows and the special row, the bound is below $0.656445$. The allowance of one still works. Both frozen replays match their saved outputs.

## Checks on the lower count

* **Common choices.** The drive displacements respect codes 0, 4 and 64 at either tie, and stay inside code 63. Address 1 still attains the activation maximum. In the first three high columns each successive anchor or prefix step fits the span already supplied by the smaller steps. The half gap in the final correction column is at most $13/1048576 < D/S$. The weighted rounding error in the other columns fits its reserved slack. The summed special-row prefix weight peaks at 3 for length 511. Including the address-zero displacement gives at most $3/16+7/64$.
* **Private allocation.** Dividing both site counts and step sizes by $2^{71}$, the covered count grows from 64 to $64+512(91/4)$ after the first reserve and $64+512(91/4+728)$ after the second. These widths cover the successive gaps, including the largest free step $184912$. A partial free field leaves less than its step. After full saturation the remainder is at most $M-C-1$. The unique maximum of the normalized vector identifies the common shift and its label, even when other words repeat.
* **Signed means.** Each free field with mean half-range $f$ changes $c\cdot\bar v$ by $2cf$ over a request interval of length $2Saf$. Integrating all 74 ramps by trapezoids gave the positive pair sum in descending slope order and its negative in ascending order. Tied slopes contribute zero to their pair. The forced maximum is saturated at both endpoints, giving the signed difference of the two full heights. On ordinary coordinates a uniform fractional tick recovers an interval of length $L$. Its overlap with $[0,C)$ is at least $C-2D$. The resulting error is below one per endpoint, and truncation of a single free step costs less than one more. This comparison uses means over the chosen words, with no pointwise lower bound on their individual endpoint improvements.
* **Joining intervals.** The independent count rebuilds the square-root alphabet and the early interval using the BF16 gaps. From each origin there are more than $1199R2^{80}$ consecutive sites. At fixed gain the /8 loss has fixed residue by the [public lattice calculation](../price/upper.md). The endpoint path stays inside the boxes at fixed ideal weighted sum. After rounding, the sum of absolute changes per step is below one. Subtracting $58a$ from the private linear coefficient leaves norm below 630. The fixed tile gain bounds the discarded change by $58(2D+2^{77})/S<1$ even when the low word changes. Thus adjacent origins differ by less than $700R$ in loss, so the intervals join. The zero-shift path replay also recovered all four selected words at all 513 points. For endpoint comparisons the revised remaining-entry bound fits the same total allowance of 27.
* **Average.** I built each displacement as a clipped linear ramp in integer shift ticks. On each of 15 pieces, I averaged the quadratic using the first, middle and last positions of the discrete range and evaluated the free ramps at its mean. The free advantage is the sum of two convex absolute-value expressions plus an affine forced term. This justifies the lower estimate. The mean common difference exceeds $7057.383733$ and the free bound exceeds $251.730424$. This gives $8481R2^{80}$ sites on average. The signed endpoint difference suffices even if it is negative for some individual choices. The [integer comparison](check.txt) gives $N^2/(76!\,2^{15558})>1.005351509$.

## Why the count applies to queries

The [public cell calculation](../price-challenge/capacity.py) gives $76$ times the within-source spread below twice the least value for both the positive first gains and positive second prices. A size-$j$ sum differs from $j$ times the list mean by at most $j(76-j)/76$ times the spread. The ranges for successive sizes are disjoint, so every optimum buys the largest affordable count. That count is recovered by rounding the first improvement divided by the mean first gain. The first feasible ceiling identifies the empty losses, and the value above all prices gives the full first loss. Their first-loss difference divided by 76 gives this mean. At the first ceiling for a given count, the cheapest price groups are forced in order, with greatest gains first in the last group.

For example, take prices $(8,8,9)$ and gains $(10,12,11)$. Relative to the empty mask the first ceilings for counts 1, 2 and 3 are $8,16,25$. The improvements are $12,22,33$. Differencing gives $(8,12),(8,10),(9,11)$. The improvement at ceiling 17 is 23, which shows why the inversion uses the first ceiling of each count.

Thus one curve fixes the two baselines and the multiset of paired values. The two activation batches vary independently. Simultaneous permutations account for at most $76!$ labeled tables per curve, including ties. The finite distinguishing query grid allows one common good choice of coins for zero-error protocols with a sure cap. A binary prefix-free code capped at $b$ bits has at most $2^b$ leaves. Free external framing would instead allow $2^{b+1}-1$ strings through length $b$ and falls outside the result.

For sufficiency I used the [audited affine bounds](../interfaces/review.md) and summed the [sorted code](../../interfaces/values.py) masses by differencing two complete sorted boxes. For sorted digits over $n$ levels the number of words is $W=\binom{n+75}{76}$, their total digit sum is $76(n-1)W/2$ and their minima sum to $\binom{n+75}{77}$ by summing positive tails. At positive shifts subtract the corresponding three quantities for $n-1$ levels. The resulting radix matches the code exactly. The two radices multiply to less than $0.610393\cdot2^{15559}$. The [priced-mask inversion](../price-challenge/ties.md) distinguishes all labeled tables, and the same new $N^2$ exceeds $2^{15927}$.

This settles the retained width for these exact queries. The [broader calibration question](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) also concerns work. Setup still evaluates the products and an arbitrary query may enumerate $2^{76}$ masks. No speed measurement or trained-model conclusion follows. A coarser ceiling grid can hide a threshold's exact location, so the inversion needs a new argument there.

## Reproduction

Run at the repository root with Python 3.11.15 and assertions enabled. The [input hashes](inputs.sha256) pin both revisions. The independent arithmetic uses the earlier public bank routines for source coefficients and cells, the sample generator for the source regressions, and the existing codec for its affine laws.

~~~sh
set -eo pipefail
x=artifacts/tc-followup/interfaces/value-bit
r=artifacts/tc-followup/reviews/value-bit
shasum -a 256 -c "$r/inputs.sha256"
for v in "$x-first" "$x"
do
  shasum -a 256 -c "$v/inputs.sha256"
  (cd "$v" && shasum -a 256 -c SHA256SUMS)
  (python3.11 -B "$v/count.py" && python3.11 -B "$v/sample.py") | cmp - "$v/check.txt"
done
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
