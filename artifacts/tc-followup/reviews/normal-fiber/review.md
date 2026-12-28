# Review of the 76-tile public calibration fiber

**Supported.** For the same public inputs, the two worst-case minimum lengths satisfy

$$
15{,}914 \ \le\ L_{\rm priced}\ \le\ L_{\rm all\ losses}\ \le\ 15{,}929.
$$

The [refinements](../normal-bits/refinements.md) have manifest SHA-256 `076e67004d9994920806b66cd75e381c73a1f1239c80d8266fc32ac3bc77c684`. This is an internal Codex audit of that revision and its [base construction](../../normal-bits/construction.md). The width is 896, allowing eight padding coordinates beyond $584+4(76)$. Weights, W4 choices and both A8 banks including scales are public. The sources are bounded as in the [original envelope](../../normal-bits/README.md). Each task has 32 columns. The objective uses exact sums of squared entry errors and a shared deterministic choice per 64 rows. Count all other input-dependent state in fixed-length or worst-case prefix-free bits.

A priced reader must handle repeated rational ceilings, returning infeasibility or one optimal mask and its exact first loss. An all-loss reader can do this by searching the finite set of masks. Hence the 15-bit interval brackets each minimum separately. Neither endpoint is proved tight on the entire fiber.

## Distinguishing priced answers

The eleven low digits fill $2^{77}$ consecutive ticks of size $2^{-83}$. The 76 high fields extend the interval by overlapping translates. I checked the original digit and gap arguments and reproduced the counts. The new prefix changes one raw drive at a time by $-1/32$ while preserving its code 64. Each change costs $52\cdot 2\cdot512(15/16)/32=1560$ in gain per tile. The extra row can change its baseline even on an odd prefix. Its decoded products both vanish, so rebuilding with the canonical prefix accounts for this change.

For a shift step $s=1560\cdot2^{83}$, a point in cube $a$ and any earlier cube is in cube $a-1$ by the coordinate inequalities. This still holds with distinct coordinates. Thus each new cube contributes the full count minus the count on side $M-s$, using powers for task one and falling factorials for task two. The largest coordinate gives the earliest possible shift, and membership in some cube ensures that this shift also respects the smallest coordinate. This selects a single source rule wherever cubes overlap.

The minimum first gain exceeds $84{,}327{,}428$. Removing the intersection of two switch sets of consecutive sizes leaves at most 63 switches on the smaller side through 128 tiles. Their possible advantage is below $63\cdot1{,}280{,}000$. Thus optimal switch count equals maximum feasible count. Distinct positive second prices force the cheapest prefix at the first budget for each count, including equality. A finite search on the $2^{-88}$ loss grid gives these budgets. Differences of budgets and first losses at successive thresholds and the changed mask label recover both vectors. The two initial losses then reveal both offsets. Ties away from the forced thresholds do not affect this argument.

For example, with two tiles, first words $(0,1)$ and second words $(1,0)$, the first affordable singleton is tile one. At the other singleton's price, tile two wins by $2^{-83}$ and the pair still costs too much. Only the forced thresholds are needed. If both second prices and first gains coincide, either singleton may win at that threshold. Distinct second prices matter. A separate two-tile count with side three, shifts $0,1,2$ and two offset labels gives 19 unrestricted vectors and 14 distinct-coordinate vectors. The [enumeration](audit.py) finds $4\cdot19\cdot14=1064$ priced signatures, 392 ordered priced signatures and 28 ordered mask signatures.

## Independent offsets

For the six columns the positive BF16 path stops strictly before the zero-cell tie. Its largest step is $2^{-12}$ including the jump from zero. The regular target is at most $3853/128$, and the extra row has absolute target at most $32895/1024$. Both decoded products on the affected rows vanish. The per-step absolute loss change is at most $24764577/262144<95$ even at 128 tiles. The path need not be monotone. All changes are multiples of $2^{-80}$, so successive translated four-square intervals of $2^{90}$ ticks overlap.

The four disjoint root columns retain their full range. Coarse centers have spacing $257/4096$ and each fine interval spans $2^{38}$ consecutive root ticks of size $2^{-40}$. Their union covers all required roots below $2^{45}$ ticks. Lagrange's four-square theorem then suffices. The regular starting targets on the six path columns are nonnegative. Even ignoring their positive cross terms and the extra row's final square, the endpoint gives the claimed increase. Including the initial interval gives $5{,}600{,}861{,}611{,}777{,}657{,}325{,}353{,}355{,}444{,}224$ labels per task. The endpoint itself can exceed this guaranteed interval. The [counts](audit.txt) give 15,914 priced bits and, on the ordered subfamily, 7,957 mask-only and 15,545 priced bits. Symmetry gives the factor $1/76!$ when matching two distinct-coordinate orders.

## Upper packet and rounding

I checked the [diagonal index](../../normal-bits/bounds.md) and recomputed its two spans from signed coefficients after combining repeated rows. The activation scale gives a unique BF16 maximum on each fixed column. Distance from the decoded level includes a half-step tie exactly when its code is even. The maximum never exceeds the outer decoded level on these banks. The eight padding positions carry zero weight. The shared and private intervals enclose the full fiber, which need not realize every lattice point.

In $2^{-88}$ loss units, $Y$ and $Q_8$ in $2^{-44}$ product units are divisible by 16 and 8 respectively. The latter uses the exact power-of-two shift of a BF16 maximum and the scale floor. Thus $E_8-\sum Q_8^2$ is divisible by 256. After decoding the signed gain sum $H=E_8-E_7$, take $r=(\sum Q_8^2-H)\bmod256$. If $[l,u]$ bounds $E_7+cH$, the first permissible baseline is
$$
r+256\left\lceil(l-cH-r)/256\right\rceil .
$$
At most $1+\lfloor(u-l)/256\rfloor$ ordinals suffice. Evaluating the weighted sum of squared errors at each interval endpoint and including its interior minimum reproduces $c=25/64,39/64$ and both reported capacities. These coefficients need only be valid, regardless of whether a finer search improves them.

The new replay uses the original sparse tensor builders and cube rank and inverse as fixtures. It independently rounds scales and codes, computes exact losses and intervals, packs both tasks into one mixed-radix integer and decodes it. It checks shell boundaries and three 76-tile source pairs with odd prefixes and maximal four-square labels, the full six-column endpoint, and cell extrema including both signs of midpoint ties. Both baselines and all 152 gains match on every pair. Disjoint rows imply equality for every mask without enumerating $2^{76}$ masks.

For the [calibration criterion](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md), the upper packet incurs zero objective error. Setup still evaluates the target and two decodes in $O(64mk)$ scalar work plus quantization, interval computation and large-integer indexing. A mask needs at most $2g$ additions after decoding. General optimization can require exponential search. This audit makes no timing, checkpoint-frequency or approximate-price claim. An open question is how many points of the enclosing gain cubes can coexist with each baseline residue.

## Reproduction

All three earlier outputs matched byte for byte. Run these checks from the checkout root with Python 3.11.15 and the standard library.

```sh
set -eo pipefail
x=artifacts/tc-followup
r="$x/reviews/normal-bits"
d="$x/reviews/normal-fiber"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/normal-bits/check.py" | cmp - "$x/normal-bits/check.txt"
python3.11 -B "$x/normal-bits/fiber.py" | cmp - "$x/normal-bits/fiber.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
python3.11 -B "$d/audit.py" | cmp - "$d/audit.txt"
```
