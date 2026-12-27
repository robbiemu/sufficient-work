# Arithmetic for the calibration comparison

The [driver](products.py) and [native reductions](products.cpp) implement the products in the [protocol](plan.md), including [single-task calls](controls.md) and the [larger widths](larger.md). There is one activation column per input row. The code borrows immutable, aligned, contiguous float32 storage containing finite BF16 values. Each source cache belongs to the caller. A fresh activation cache prepares each requested group of 32 columns on first use. A weight cache prepares both encodings. The direct and screened paths share the same scale and code rules.

`Engine.run` returns two recipe slots per 64-row tile. Each slot contains one or two pairs of Python integers $(T,E)$ in units $2^{-532}$. For a single task its result is always in position zero. A mask request contracts just its selected recipe per tile and repeats that result in both slots. Exact cells have $E=0$. Bounded cells enclose the true loss in $[\max(0,T-E),T+E]$. The unverified float control uses the same center and returns zero in the error field without an enclosure guarantee.

## Shared arithmetic

Assume IEEE binary32 and binary64, nearest-even rounding and gradual underflow. Use ordinary binary64 matrix products consisting of the stated pairwise products and sums, allowing fused multiply-add and reordered additions. This excludes reduced precision, approximate products and algorithms that replace the dot products by other linear combinations. The driver checks the active rounding mode and conversion of the smallest BF16 subnormal. The caller must keep the environment fixed. The small replay below exercises the installed kernels but cannot certify a BLAS implementation.

The [archived checks](../tc-followup/calibration/repair.py) validate proposed half scales in the source units at both adjacent midpoints, including ties and clamped endpoints. The [compiled encoder](../tc-followup/calibration/repair.cpp) checks the signed code against the exact cell boundaries. Each finite boundary is a half scale times a small half-integer, exactly representable in binary32. The divisors are 7 or 8 for W4 and 127 for A8. An all-zero row uses scale one. The scale integers are in units $2^{-24}$.

For $k\le18944$ the [integer kernel](../tc-followup/calibration/tiles.cpp) uses slabs of at most 8192 inner coordinates, preserving each full row's scale. The leading dimension is at most 8192 rows before stacking two weight options. Every signed partial sum is bounded by $128^2k<2^{31}$, including the addition of slabs. The actual bound $7\cdot127k<2^{25}$ leaves enough room for exact binary64 decoding since each scale has at most 11 significant bits. Multiplying a dot by both scales takes at most 47 significant bits. Larger output maps can be divided on tile boundaries, concatenating the resulting rows before solving.

## Exact original and loss

Use the [two-digit split and repair](../tc-followup/plans/repair.md) with $w=\lfloor(53-\lceil\log_2 k\rceil)/2\rfloor$. For a nonzero row choose $e$ seven below the exponent of its smallest nonzero absolute entry. Write the row as $(H2^h+L)2^e$, truncating toward zero for the leading part. Set $h$ to the excess above $w$ bits in the largest lifted entry, or zero when there is no excess. The short route requires normal nonzero entries and at most $2w$ lifted bits. This gives integer digits of magnitude below $2^w$. The wide-row extension computes the same split over the entire row. Zero rows use exponent $-7$ and zero digits.

Each digit dot and every partial sum is bounded by $k(2^w-1)^2<2^{53}$. Compact multiplication stacks the leading rows and all nonzero trailing rows. The sparse route contracts leading rows and adds the missing terms using integer arithmetic. A nonzero trailing weight digit interacts with both activation digits. A trailing activation digit interacts separately with the leading weight digit. For $m$ rows and $n\in\{32,64\}$ columns use this route when

$$64(2n\,\mathrm{nnz}(L_W)+m\,\mathrm{nnz}(L_X))\le mnk.$$

This selects the implementation and has no bearing on correctness. The compact control always uses the stacked product.

The mixed integer before alignment has magnitude at most $k(2^{2w}-1)^2<2^{111}$ since $w\le24$ and $k<2^{15}$. Products and their partial reconstructions fit signed 128-bit arithmetic. Align the original and decoded results to exponent $e_*=\min(-48,\min e_W+\min e_X)$. Before the reduction, check the full int32 range times the largest scale integers and $2^{-48-e_*}$ against $2^{118}$. At each entry the archived `lift` checks the original against the same strict magnitude bound. Consequently a residual has magnitude below $2^{119}$. A cell of 2048 squares sums to less than $2^{249}$ in the four unsigned 64-bit limbs. Shift the result by $532+2e_*$ for the output ticks.

A failed digit, decoded range or original lift check sends the whole requested product to the [archived arbitrary-width target](../tc-overnight/shared/dyadic.py). It uses Python integers for alignment and loss accumulation. Nonfinite and off-grid inputs are errors. A task that was never requested is never read to validate another.

## Ordinary product and enclosure

Let $u=2^{-53}$ and $\gamma_j=ju/(1-ju)$. Each contribution passing through at most $j$ nearest-rounded operations acquires a relative factor within $\gamma_j$ of one, by multiplying the factors in $[1-u,1+u]$. All nonzero inputs to the original dot lie on the $2^{-133}$ lattice. Its pair products are exact. Rounded sums stay on the $2^{-266}$ lattice because any rounding to a coarser grid preserves that divisibility. The same holds for differences from the decoded entries. Their squares and rounded sums lie on the $2^{-532}$ lattice. No nonzero result here approaches binary64 underflow. Input magnitudes are below $2^{128}$, dots below $2^{272}$ and sums of squares below $2^{560}$. Thus lifting the floating sum to integer ticks is exact.

For a tile and task let $M_W,M_X$ be their maximum absolute input entries in integer units $2^{-133}$. The per-entry error of the ordinary product in units $2^{-266}$ is at most

$$\gamma_k k M_W M_X \le 2^{-52} k^2 M_W M_X \le \delta,\qquad
\delta=\left\lceil 2^{-52} k^2 M_W M_X\right\rceil.$$

Let $U$ be the exact squared distance between that **rounded product** and the exact decoded product in loss ticks. The native reduction produces the lifted center $T$. Each term of $U$ incurs two copies of the residual's relative rounding factor, one for the square and at most 2048 additions. All terms are nonnegative. Hence $|T-U|\le\gamma_{2051}U$ and

$$|T-U|\le\frac{\gamma_{2051}}{1-\gamma_{2051}}T\le 2^{-39}T\le a,\qquad
a=\left\lceil 2^{-39}T\right\rceil.$$

Expanding the change of squared norm and applying Cauchy–Schwarz gives $|D-U|\le 2\delta\sqrt{2048U}+2048\delta^2$ for the true loss $D$. The reported integer radius is

$$E=a+2\delta\left(1+\left\lfloor\sqrt{2048(T+a)}\right\rfloor\right)+2048\delta^2.$$

Cancellation can make $T$ small while $\delta$ remains substantial. Even a zero center can require exact fallback at a tight budget. The caller handles ambiguity.

## Replay and accounting

From the checkout root on a CPU with NumPy, C++17 and 128-bit integers, run

```sh
build=$(mktemp -d)
c++ -std=c++17 -O3 -fno-math-errno -ffp-contract=off -fPIC -shared \
  -Iartifacts/tc-followup/calibration artifacts/pr22-cost/products.cpp -o "$build/products.so"
python3 -B artifacts/pr22-cost/test_products.py "$build/products.so"
```

The [test](test_products.py) uses Python integer dots in units $2^{-266}$ and the archived reference quantizer. It covers 11 constructed cases, 20 varying exponent ranges, invalid inputs, masked and single-task paths, tile boundaries and one repeated row pair at $k=18944$ with the 8192, 8192, 2560 split. The equal-price example in [the controls](controls.md) has exact first costs zero and second costs $(127\cdot73)^2\,2^{514}$ and zero ticks. A zero budget forces recipe one. The higher budget admits recipe zero, which wins the mask tie. For a worker with the staged sources and installed `bins/tiles.so`, pass `--i8mm` to exercise the production integer kernel. The portable check substitutes NumPy int32 multiplication.

The report gives elapsed nanoseconds inside `run`. `packing` includes mask selection. `encoded` includes the kernel's own packing and any inner-coordinate copies. `original` covers the digit layout and matrix product or the ordinary product. `losses` includes sparse repair, reconstruction and reduction when used. `fallback` charges the full retry in addition to any rejected work. Source construction and release belong to the enclosing service clock. The source `nbytes` counts allocated NumPy payload, including unused portions of partly filled caches and excluding borrowed raw data, temporaries and Python object overhead.
