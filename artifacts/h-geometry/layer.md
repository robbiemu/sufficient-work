# Perfectly balanced pairs can lose on both W4A4 outputs

This tests a transfer from [the two-mask criterion](disks.md) to [H2](../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md). The repository's [INT4 activation witness](../../lean/WalshSigns/ExactReplay.lean) separates peak and reconstruction loss. Here the loss is the actual scalar layer-output error after quantizing **both operands**. We allow either member of any optimal pair, and compare with plain Walsh using the [same 90% clip policy](../h1-qwen4/layer-error.md#same-grid-and-cost-rules-for-both-selectors).

Take any power of two $d\ge4$ with one quantization group, normalized Sylvester–Walsh transform and one activation and one weight
$$
 x=(128,128,47,47,0,\ldots),\qquad
 w=(128,128,-47,-47,0,\ldots).
$$
The reference output is $w^\top x=28\,350$. Use the same mask on both operands. On each transformed operand $z$ independently set the step to $(9/70)\|z\|_\infty$, round to nearest integer with ties to even, clip to $[-7,7]$ and multiply back by the step. Quantize zero to zero. We first use exact real arithmetic. Normalized squared error here is squared output error divided by $28\,350^2$.

**Claim.** All peak-minimizing masks for either operand, and every member of every pair minimizing the maximum pointwise sum of squares for either operand, give normalized squared output error above $5.5\%$. The same masks and pairs optimize both operands simultaneously. Plain gives zero error in exact arithmetic.

## Four active entries suffice

Call a mask even or odd by the number of negative signs on its first four entries. Ignore the remaining signs. Divide transformed coordinates by $2/\sqrt d$. The resulting four values repeat $d/4$ times. The factors of $2/\sqrt d$ cancel that repetition in the dot product, including after homogeneous quantization.

Every even pattern on the four entries is a signed row of $W_4$. Modulating a pattern by it just permutes the four outputs and possibly negates them together. All odd patterns likewise give one case up to common permutation and overall sign. The following are representatives.

| Active signs | Activation | Weight | Peak | Quantized dot product |
| --- | --- | --- | ---: | ---: |
| $(1,1,1,1)$ | $(175,0,81,0)$ | $(81,0,175,0)$ | 175 | $56(175\cdot9/70)^2=28\,350$ |
| $(1,1,-1,1)$ | $(128,-47,128,47)$ | $(128,47,128,-47)$ | 128 | $80(128\cdot9/70)^2=5\,308\,416/245$ |

The even codes have magnitudes $7,4,0$, while the odd codes have $7,3$. The signs on both smaller odd contributions to the dot product are negative. The even case benefits from exact cancellation of the two quantization effects.

By Parseval the maximum sum of two squared responses is at least its mean $128^2+47^2=18\,593$ in the displayed units. Any even member alone uses $175^2=30\,625$ at some coordinate. The odd pattern displayed and $(1,-1,1,1)$ interchange large and small magnitudes, achieving equality everywhere on **both** operands. In fact any pair with maximum at most $1.5$ times the optimum must have both members odd. This addresses a stronger goal than the logarithmic HS budget. The latter permits plain here. A single uniformly random mask is even with probability $1/2$, and a candidate list including plain can always attain the smaller error by scoring the actual output on this example.

## A neighborhood with the same ordering

In the exact-real policy perturb $x$ and $w$ independently by vectors with $\ell_1$ norm at most $1/8$. This permits dense perturbations in any signs. Every transformed coordinate in the displayed units changes by at most $1/16$, for every mask. Thus every minimum-peak choice is still odd. The indicated pair has maximum at most $(128+1/16)^2+(47+1/16)^2$, while any even member uses at least $(175-1/16)^2$. This still excludes an even member within a factor $1.5$ of the optimum.

The original codes remain unchanged. For a magnitude $a$ at peak $p$, bound the pre-rounding magnitude between $\max(0,a-1/16)/((p+1/16)9/70)$ and $(a+1/16)/((p-1/16)9/70)$. The endpoint codes agree in each case. The new reference changes by at most $2\cdot128/8+1/64<33$. Each new quantized prediction lies between the two values $c((p\pm1/16)9/70)^2$, using $(c,p)=(56,175)$ or $(80,128)$ for every copy of the four coordinates. Comparing interval endpoints gives normalized squared error below $4\cdot10^{-6}$ for every even mask and above $0.054$ for every odd one, using the perturbed reference. Thus a fixed odd mask selected at the center can also lose on distinct nearby inputs.

## Replaying the grid

Run `python3 -B artifacts/h-geometry/layer.py` with NumPy installed. The script first checks the endpoint bounds with rational numbers. It then uses the project's [Walsh routine](../../scripts/replay_hadamard_signs.py) and [quantizer](../../scripts/replay_hadamard_practical.py) with FP32 groups, FP32 steps and binary64 reconstructed products. It checks all 16 active patterns and all 256 ordered pairs at widths 4 and 512. There are 32 optimal ordered pairs of active patterns. At width 512 the even prediction was about $28\,350.00338$, for normalized squared error $1.425\cdot10^{-14}$. The odd prediction was about $21\,667.00709$, with error $0.05556942$. Both optimal pair members exceed the [archived 3% severe threshold](../h1-qwen4/layer-error.md#same-grid-and-cost-rules-for-both-selectors) on this synthetic input.

This is a failure of a peak or pair guarantee as a sufficient condition for low layer loss. It does not establish a Qwen4 failure frequency, a held-out win, or competitive calibration cost. No new inference or calibration timings were used.
