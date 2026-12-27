# The repeated rows and the last bit

**The correction holds.** This internal Codex review supports **15,559 bits** for exact first loss alone and **15,928 bits** when an optimal mask is also required. It checks the [revised argument](../../interfaces/value-bit/README.md) at SHA-256 `22909e6476821682625150b03ca7a1e3be041ef1206ed93a21d5e3ebe6585cb5` and [manifest](../../interfaces/value-bit/SHA256SUMS) `9edfb2ddd3a47b4edf2941964d4f766001472dabb36688bba63f5fc2931e421c`. [Inputs](inputs.sha256) · [Recheck](check.py) · [Output](check.txt)

## The omitted squares

The [first version](../../interfaces/value-bit-first/README.md) missed a real change at fixed gains. Take $x=0$, 75 words $D$ and one $M-1-D$. On each task the first interpolation step changes the repeated rows’ squared error in columns 0 through 12, divided by $R=52\cdot76$, by $-1188060381/163208757248$. The endpoint change is $-244125/39845888$. All 76 gains agree across steps 0, 1 and 512. Both codecs round-trip these full-size examples.

At each interval origin those entries decode to zero and any seed drive pairs cancel. The two private weights sum to at most $7/2$. The private inputs have magnitude below $1/2048$ through column 11 and $1/16$ in column 12. Each normalized sum lies in $[0,A_0]$ with $A_0=12(7/4096)^2+(7/32)^2$, so a difference costs at most $A_0$ once. The low rows have centered magnitude below $(7/4+1)/16+1/32<1/4$ since coarse drives are exact midpoints and the four fine products on either side each have magnitude below $1/256$. A 511-entry prefix sums to 3 on the special row, giving displacement at most $3/16+7/64<0.3$. Thus the combined allowance is
$$
A_0+\frac{11\cdot32\cdot76/16+38(64\cdot0.3+0.3^2)}R
=\frac{894831263}{1363148800}<1.
$$
The origin bound applies before filling the early columns. The [four-square seed](../price/lower.md#four-exact-squares-in-columns-0-through-3) and the successive signed fills then supply over $1199R\,2^{80}$ aligned sites per origin. Indeed $Y\in2^{-40}\mathbb Z$ and $Q_8\in2^{-41}\mathbb Z$ fix the residue of the /8 loss modulo $2^{-80}$. At fixed gains the half-gain term cancels. Subtracting $58a$ from the private linear coefficient costs under one by the bounded gain compensation. The total adjacent change divided by $R$ stays below $150+2(27/64)630+1+4+1<700$, so the intervals join even with reversals.

## Counting without collisions

Rounding column 15 last leaves an integral error $|e|<D$. The two reserved steps extend the low digits far enough to cover every free step. Hence each request $r_i-e$ fits. The unique maximum recovers the nominal shift and its label, giving $2HSgL^{g-1}$ vectors. The baseline distinguishes sites within each vector.

I recomputed the 15 pieces with clipped affine coordinates. For $n>1$ consecutive linear samples from $u$ to $v$ inclusive, their mean square is $(u^2+v^2)/2-(v-u)^2(n-2)/(6(n-1))$. I fixed the free allocation order at each piece mean. Reordering by the actual ratios can only improve the continuous endpoint difference by exchanging two fields. The change of request interval costs at most $2600(1-(C-2D)/L)<1$ per endpoint, and rounding one partial field costs below one more. The forced maximum saturates all free fields. The mean contributions are at least 7057.383733 and 251.730424. Deducting 27 for rounding, reserves, private squares, remaining entries and free allocation leaves a certified mean width of 8481 including the early interval. For $N=2HSgL^{g-1}\cdot8481R\,2^{80}$ the independent batches give
$$
N^2>1.005351\cdot76!\,2^{15558},\qquad N^2>1.576430\cdot2^{15927}.
$$

The [public bounds](../price-challenge/capacity.py) give $76\cdot1277318/4<80192465/2$. The left side bounds the deviation of any subset sum from count times the mean. This separates counts in both tasks. The first feasible ceiling and its value give both baselines. The total improvement at a ceiling above all costs gives the mean first gain after division by 76. Rounding improvement divided by this mean recovers count. Successive count thresholds recover prices and first gains in descending gain order within ties. Hence at most $76!$ labeled tables share a curve. With masks the [run-end differences](../price-challenge/ties.md) recover even repeated pair labels.

## Independent upper check

I reproduced the [labeled capacities](../price/upper.md) $U_1,U_2$ from the public cells. Permuting the four private fields as a block across tiles preserves the bank and the baseline. The special row has only common fields. Distinct second gains therefore allow division by $76!$. For repeats, the sorted enclosing vectors number at most
$$
E=\binom{n+75}{76}-\binom{n}{76}
+c\left(\binom{n+74}{75}-\binom{n-1}{75}\right).
$$
Here $n$ is the public alphabet size and each of $c$ positive shifts forces the last digit to its maximum. Charge the whole 138-bit loss grid per repeated vector. Keeping the correspondingly permuted first table costs at most $U_1(\lfloor U_2/76!\rfloor+2^{138}E)<0.610393\cdot2^{15559}$ addresses. The [sorted codec](../../interfaces/values.py) also fits. The paired bound is $U_1U_2<0.957120\cdot2^{15928}$.

This uses the [fixed bank and BF16 envelope](../../interfaces/README.md#contracts), nearest-even ties, inclusive rational ceilings, infeasibility reporting and no query-time source access. A finite distinguishing grid covers zero-error randomization with a sure cap. Length is fixed or worst-case prefix-free. The result leaves strict interior cells, coarse budgets and the [broader total-work question](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) open.

## Replay

Run at repository root with Python 3.11.15 and assertions enabled. Both original transcripts and the new regression matched.

~~~sh
set -eo pipefail
x=artifacts/tc-followup/interfaces
r=artifacts/tc-followup/reviews/value-bit-recheck
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
(python3.11 -B "$x/value-bit/count.py" && python3.11 -B "$x/value-bit/sample.py") | cmp - "$x/value-bit/check.txt"
python3.11 -B "$x/check.py" | cmp - "$x/check.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
