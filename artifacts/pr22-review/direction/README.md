# Uniform coverage of excellent centered updates

The [second review of PR 22, §1](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8111394490) proposed the guarantee, the five-coordinate family and the adaptive counting proof. [Theorem 2](../../../drafts/sharp-probe-limits-for-gradient-selection.tex) and [its Lean proof](../../../lean/ProbeLimits/Coverage.lean) give the minimum cap of **64**. Require an approval probability of at least $1/10$ on **each** panel with centered cosine above $999/1000$ and at most $1/20$ on each panel below $4/5$. Both updates must be defined.

The [original criterion](../../../records/7328b7a0-341f-4db8-b2e8-e821f0497d46.md) requires certain approval only on perfect sets for the direction decision. Its [minimum](../../../lean/ProbeLimits/Limits.lean) remains **62**. Every witness below has an imperfect set. The new minimum holds with or without the original perfect-set promise and with or without disclosure of the full ranking. Even the scalar ranking scores are common across this family. The formal game adds only the optional full ranking to the original observations.

## Geometry

Use the comment's one-based IDs, $S=\{1,\ldots,16\}$ and $F=(S\setminus\{16\})\cup\{17\}$. The query is $(0,1,1,0,0)$, and the readout selects the first two coordinates. In its row construction take $R=10^{12}$, $A=100$, $e=1/100$ and $\delta=10^{-6}$. Writing $g_i=(x_i,y_i,z_i,b_i\sigma_i,a_i)$, the sum $y_i^2+z_i^2+b_i^2+a_i^2$ lies strictly between 0 and 10002. This proves $R-2\cdot10^{-8}<x_i<R$ by squaring. Each candidate has length exactly $R$, and its public data and ranking scores are independent of its sign. The positive projected scores have rational squares $y_i^2/(x_i^2+y_i^2)$. Comparing all successive pairs gives ID order. Full scores have a common positive denominator and numerator $y_i+z_i$. They exchange only IDs 16 and 17. This gives 15 hits and Kendall $1-2/2016=1007/1008$.

For the first three coordinates of either centered sum, subtract $R$ from each $x_i$ before centering. The coefficients sum to zero and have absolute sum 24. The two third coordinates are $11\delta$ and $12\delta$. The largest absolute second coordinate is bounded by $24\cdot64\cdot10^{-9}$. The norm of each three-coordinate remainder is therefore below $h=15\cdot10^{-6}$. Their inner product has absolute value below $h^2$.

In the full-space update $d_S$ selected by the readout every coefficient of a sign in the fourth coordinate is $1/4$. The swap changes that coefficient by $-1/3$ at ID 16 and $-1$ at ID 17. With $K$ positive signs and $r=(K-32)/2$, the final two coordinates are $(r,e)$ and $(t,D)$, where $t=r-\sigma_{16}/3-\sigma_{17}$ and $D=A+e$. The positive fifth coordinates make both updates defined on every signing.

On $K=32$ the dot product is at least $eD-h^2>0$, and $|t|\le4/3$. The following strict rational comparison proves the desired cosine bound.

$$
(eD-h^2)^2>(999/1000)^2(e^2+h^2)(D^2+16/9+h^2).
$$

On $K=31,33$, we have $|r|=1/2$ and $|t|\le11/6$. The absolute dot product is at most $11/12+eD+h^2<D/50$, while the product of the norms is at least $D/2$. Hence the absolute cosine is below $1/25$. The replay uses tighter enclosures for all twelve sign classes.

## Adaptive rules and attainment

Fix one private tape. The rule terminates on each of the finitely many panels. If the cap is at most 63, pad its actual distinct IDs to 63 using increasing unused IDs, preserving the decision. For each approved balanced signing flip the sole unread sign. All original and padding replies agree because full row $i$ depends only on $\sigma_i$, and all public observations are shared. The new input follows the same adaptive path to the same decision. Rerunning that tape on its image identifies the same unread ID, so the map is injective. This applies to early stopping and repeated probes. The probability space need only make approval measurable on each fixed panel. Integrate the pointwise inequality between the two **finite** sums of approval indicators to obtain

$$
\underset{K=32}{\operatorname{mean}}\Pr(\mathrm{approve})
\le \frac{\binom{64}{31}+\binom{64}{33}}{\binom{64}{32}}\frac1{20}
=\frac{16}{165}<\frac1{10}.
$$

All 64 full replies determine both sets and both centered sums. Approve exactly when the defined cosine is at least $4/5$. This rule has false approval probability zero, approves every excellent or defined perfect panel, and has zero outstanding candidate rows after a refusal at the cap. The threshold is a mathematical real comparison in the paper's oracle.

**Boundary.** The counting bound is sharp on the three sign layers under the restricted promise that one of these signings supplied the panel. Omit a uniformly chosen ID. When 31 or 32 read signs are positive, approve with probability $16/165$. Every balanced input passes the count check. An input of weight 31 or 33 passes it with probability $33/64$, giving exactly $1/20$ approval on each adjacent input. The argument gives a global obstruction for coverage strictly above $16/165$. Global attainability at equality requires additional evidence. The witness uses severe cancellation in exact real coordinates. Frequency on trained workloads, costs of producing an update and accuracy among released panels are separate questions.

## Replay

The [independent replay](direction_coverage.py) uses exact rational arithmetic from the printed construction and Python 3.11.15's standard library. It checks exact ranking comparisons and norm bounds, symbolic sign coefficients, class sizes, the twelve angle inequalities, and the binomial risk bound. On four IDs it exhausts all 576 adaptive, three-distinct-query schedules and all 147,456 binary leaf labelings. It also checks stable padding under early decisions and repeated IDs on four, six and eight rows. On four IDs the six balanced inputs inject into the union of the four weight-one and four weight-three inputs, illustrating the two-layer count.

Run from this directory with assertions enabled and compare with the [saved transcript](direction_coverage.txt).

```sh
python3.11 -B direction_coverage.py | cmp - direction_coverage.txt
```
