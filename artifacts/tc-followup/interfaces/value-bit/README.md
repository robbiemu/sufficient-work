# The last bit for the value-only service

**15,559 bits are necessary and sufficient** on the [fixed normal-scale bank](../../normal-bits/construction.md). The answer at every rational second-loss ceiling is infeasibility or the exact minimum first loss. Use inclusive ceilings, fixed length or a worst-case prefix-free cap, and no source access at query time. The [existing sorted code](../README.md#efficient-upper-index-without-labels) supplies the upper bound. The new lower count exceeds $1.005351\cdot 2^{15558}$. Relative to the [15,928-bit priced mask](../../reviews/price-challenge/review.md), omitting the mask saves exactly **369 bits**.

The key freedom is to change the baseline loss while keeping **each tile's gain** fixed. For example, two equal-weight columns with shifts $(-v,v)$ have the same sum as $(0,0)$ but add $2v^2$ to the sum of squares when their biases agree. We spread out the four biased shifts for a large loss and balance them for a small one. We also choose how each tile divides its private gain between columns. A short interval of independent loss adjustments fills the gaps between the two sources.

## What to count

Keep the weights and both encoded activation banks, 76 tiles, width 896, 32 columns per task and the BF16 envelope of the [price proof](../../reviews/price/lower.md). Let $g=76$, $R=52g$, and let a gain be the /8 loss minus the /7 loss. Count one task's **labeled** gain vector and all-/8 baseline. The [value inversion](../README.md#inverting-a-value-only-service) recovers both baselines and the multiset of paired gains, including ties. In brief, the public spread bound lets the reader infer the optimal count by rounding the loss improvement divided by the mean first gain. At the first ceiling for each count the differences recover the next price and best remaining first gain within that price. Thus two independent task counts of at least $N$ each give at least $N^2/g!$ different curves. The [interface audit](../../reviews/interfaces/review.md) covers the finite query set and zero-error randomization.

Use the [original sparse rows](../../normal-bits/construction.py) and zero-based columns. Write $\sigma=1,-1$ on the respective tasks. In columns 13 through 31, the 52 high rows per tile have decoded difference $Q_7-Q_8=512a_j$. Their true target minus the decoded midpoint is $\sigma(B_j+z_j+v_j)$, with $z$ shared and $v$ private to the row. Use the following parameters.

| Columns | $a_j$ | $B_j$ | Maximum $\lvert z_j\rvert$ |
|---|---:|---:|---:|
| 13, 14 | $1/4096,\ 1/128$ | 0 | $P=15533/512$ |
| 15 | 1 | 0 | $P$ |
| 16 through 19 | $p=63/64$ | $59436/1024$ | $Y=967/64$ |
| 20 through 31 | $q=127/64$ | $59436/1024$ | $V=7/64$ |

Multiply raw displacements by $\sigma$, including the original low private inputs in columns 0 through 12. All private codes stay zero. Let $\bar v_i$ denote the mean over tile $i$'s 52 high rows. A target change $w$ adds $2(Q_7-Q_8)w$ to the gain. In units $2^{-83}$, up to a fixed intercept and the sign $\sigma$, tile $i$'s gain is
$$
 S a\cdot z + r,\qquad S=52\cdot1024\cdot2^{83},\qquad
 r=\ell+ S a\cdot(\bar v_i+347/832),
$$
where the scalar is added to each component. The [11 low digits](../../normal-bits/construction.md#the-first-77-binary-places) supply $0\le\ell<2^{77}$. The four private input coefficients summed over the high rows are $(90,90,76,91)$. Allow each input to be any integer from $-256$ through $256$ divided by 4096. These are BF16 values, including the two zero-code ties. Thus $|v_j|\le27/64$. The count from the least through greatest private gain is
$$
 M=2^{77}+2S(347/832)\sum a_j
   =12{,}353{,}460{,}320{,}426{,}604{,}198{,}960{,}924{,}983{,}296.
$$

## Common displacements and distinct vectors

In columns 13 through 15 vary a signed prefix of the 512 drives by $1/16$ per entry. Even the active codes 4 and 64 accept either tie. The 36 bias inputs here and the weight anchor at address zero take the same alphabet as the private inputs. The resulting terms in $z_j$ have steps $15/256$, $13/524288$ and $7/16384$, with integer coefficients bounded in magnitude by 512, $36\cdot256$ and 256. They span $[-P,P]$ with largest gap at most $13/524288$. Start with the bias inputs, then add the anchor and prefix. Each new step is smaller than the preceding span. In columns 16 through 19 start with equal drives $63/8$, zero extras and change a prefix by signed $1/32$, keeping code 63. In columns 20 through 31 keep the drives fixed. The bias inputs in all 16 columns are fixed. The anchor alone or with the prefix gives maximum gap $7/16384$ through the indicated ranges.

Set $U=P-1/128$, $H=U+4pY+12qV$ and $D=S/65536$. For each integer $-HS\le s<HS$ let $x=s/S$. Choose ideal displacements $t$ with $a\cdot t=x$ inside the table limits, using $U$ in column 15. Round all other columns to nearest attainable values. Set column 15 to absorb their weighted error and round it last. The adjustment including final rounding is below $(\sum a_j-1)/4096+D/S<1/128$. The signed excess $e=S(a\cdot z-x)$ is integral and $|e|<D$.

Count the normalized vectors $s+r_i$ with exactly one $r_i=M-1-D$ and the rest independently in $[D,M-2-D]$. Their maximum recovers $s$. At the rounded common displacements request **actual** private words $r_i-e$. They lie in $[0,M-1]$. This leaves
$$
 2HS\,g L^{g-1}\quad\text{distinct vectors},\qquad L=M-1-2D.
$$

## Two endpoints and the private contribution

For the low endpoint $t^-$ take columns 13 and 14 zero. Start columns 15 through 31 at their negative limits and increase the weighted sum to $x$ by filling 15 first, then 20 through 31 equally, then 16 through 19 equally. For $t^+$ put $d=(a_{13}+a_{14})P$. Take columns 13 and 14 both $-P$ if $x<H-d$, both $P$ otherwise. The remaining target is in $[-H,H]$. Fill 16 through 19 one at a time, then 20 through 31 equally, then 15. For instance at $x=0$ the low endpoint uses four shifts near $-8.364$. The high endpoint uses three at $Y$ and one near $-11.623$.

Write $T(t)=\sum(t_j^2+2B_jt_j)$ and $c(t)=2(B+t)$. Reserve the fourth private input in each of columns 13 and 14. All other private inputs are free. Their mean contribution per column ranges between $\pm f_j$ with $f_{13}=f_{14}=256/832$ and the other $f_j=347/832$. Put $C=2S a\cdot f$. Starting at the minimum, allocate a requested private word to free inputs in descending order of $c_j/a_j$ for the high endpoint and ascending for the low endpoint. Stop at the first partial input, rounding its increment down. Leave all later free inputs at minimum.

The reserve and low digits fill every remainder. Indeed the steps in columns 13 and 14 are $(91/4)2^{71}$ and $728\cdot2^{71}$ ticks. Each fits the current interval starting at $2^{77}$ sites and adds 512 times its step. The resulting $M-C$ sites exceed every free step, at most $2\cdot1016\cdot91\cdot2^{71}$. This proves coverage even at the endpoints.

To average the contribution, temporarily allow continuous inputs and take a uniform request on $[0,C)$. The mean signed free contribution to $c\cdot\bar v_i$ is
$$
 J(c)=\frac{\sum_{j<k} f_j f_k |c_j a_k-c_k a_j|}{a\cdot f},
$$
with sign taken positive for the high endpoint and negative for the low. Each column rises linearly from $-f_j$ to $f_j$ over its assigned interval of length $2Sa_jf_j$. Its mean equals $f_j$ times the length after that interval minus the length before it, divided by $C$. Pairing columns gives the formula.

For an ordinary coordinate add a uniform fraction of one tick to the actual request for this calculation. The resulting interval of length $L$ starts in $[0,2D]$ and $2D<C<L$. Extend the continuous rule by saturation. Its magnitude is below 1300. The mean error from changing intervals is at most $2600(1-(C-2D)/L)<1$ by their overlap. All step boundaries are integral, so rounding costs at most one partial step, below $150(7/4)/4096<1$. The one coordinate forced to the top has every free field full since its actual request is at least $L>C$. Hence the mean free contribution to the high minus low difference, up to a loss of at most 4, is
$$
 F(x)=\frac{(g-1)(J(c^+)+J(c^-))+(c^+-c^-)\cdot f}{g}.
$$

## Why the baseline intervals join

At fixed gains the variable part of the /8 loss is the sum of squared true targets centered at their decoded midpoints. Expanding the squares leaves only the fixed half total gain and a public constant. In particular each high row contributes, up to constants, $T(z)+c(z)\cdot v+\sum v_j^2$ in columns 13 through 31. All baseline differences are multiples of $\tau=2^{-80}$ by the [residue calculation](../../reviews/price/upper.md#conditioning-on-the-tile-gains).

Use the [four-square seed and early interval](../../reviews/price/lower.md#four-exact-squares-in-columns-0-through-3) with common drives initially zero in columns 4 through 12. Keep its stages through column 6, filling in direction $\sigma$ from column 4 onward. In columns 7 through 12 fill all 512 drives **and** all 36 bias inputs, to $1/64$ in magnitude through column 11 and $1/16$ in column 12. These zero-code ties leave gains fixed. The initial regular targets have sign $\sigma$ or vanish. With peak $b$, the added regular magnitude is $m=(512\cdot15/16+36\cdot13/128)b$. The special row starts at zero. The endpoint increases loss by at least $Rm^2$. Each step changes it by at most
$$
 2\Delta\big[R(15/16)(y_0+m)+512b(129/128)^2\big],
$$
where $y_0$ is the earlier bound on the initial magnitude and $\Delta=2^{-14}$ through column 11, then $2^{-12}$. [The integer check](count.py) verifies each step fits the preceding interval. Every choice of the high columns therefore has over $1199R/\tau$ consecutive loss sites.

Interpolate $t^-$ to $t^+$ in 512 equal steps at fixed $x$. Use the same rounding and private compensation throughout. Adjacent rounded common vectors have $\ell_1$ distance below one. In units of loss divided by $R$, the common term changes by less than 150. For the private linear term subtract $58a$ from $c(z)$. The residual has $\ell_1$ norm below 630 by the table. The subtracted part changes by at most $58(2D+2^{77})/S<1$ since the requested tile gains stay fixed. Private squares contribute at most $19(27/64)^2<4$.

All remaining entries together change the normalized difference by less than one. The low digits $\ell$ can change the first two private inputs of the 52 high rows in columns 0 through 12. Before the early adjustments these columns have zero decoded value there, and the equal and opposite seed drives cancel. The first two weights have sum at most $7/2$. Each private magnitude is below $1/2048$ through column 11 and below $1/16$ in column 12. Thus the absolute difference of these nonnegative squared-error sums divided by $R$ is bounded by $A_0=12(7/4096)^2+(7/32)^2$. The 11 low rows have centered magnitudes at most $(7/4+1)/16+1/32<1/4$ from anchor, private inputs and fine drives respectively. Each of at most four active fine products uses factors below $1/16$ on both source and decoded sides. Coarse drives are at their exact midpoints. The special row in columns 13 through 31 has initial magnitude below 32 and changes by at most $3/16+V<0.3$ from that reference. The largest prefix weight is **3**, attained at length 511 as in the [correction](../../reviews/price-challenge/review.md). With the early adjustments at zero, the combined bound is $A_0+(11\cdot32g/16+19\cdot2(64\cdot0.3+0.3^2))/R<1$. Thus neighboring baseline origins differ by less than $150+2(27/64)630+1+4+1<700$ in these units. Their intervals overlap.

For the endpoint difference, replacing both rounded displacements by their ideal values costs less than $2\cdot150(1/128+18/4096)<4$, including private cross terms. The two reserved private fields cost less than $4P(91/832)<14$ since their low-end coefficients vanish. Including private squares, other rows and free allocation, the total allowance is $4+14+4+1+4=27$.

## Final comparison

Average over the integer shifts. On each of 15 pieces the endpoint displacements are affine. For $n$ grid points in a piece the interpolation fractions $j/n$ have mean $(n-1)/(2n)$ and variance $(n^2-1)/(12n^2)$. This sums $T$ exactly. Evaluate each absolute value in $J$ at the piece mean for a lower bound by convexity. [The count](check.txt) gives at least $7057.383$ for the mean of $T(t^+)-T(t^-)$ and $251.730$ for the mean of $F$. The average number of baseline sites is therefore at least $8481R/\tau$, from $1199+7057.383+251.730-27$. The exact integer comparison gives
$$
 N=2HS\,g L^{g-1}\,8481R\,2^{80},\qquad N^2> g!\,2^{15558}.
$$

This counts a subset of the full bank. It uses nearest-even endpoints and does not establish the same result with strict interior cells. The exact number of curves remains unknown. Setup and arbitrary-budget optimization retain the [existing costs](../README.md#costs-and-verification). A natural follow-up is how many bits survive when ceilings are restricted to a coarser grid.

Run from the repository root with Python 3.11 and assertions enabled. The [sample replay](sample.py) uses three tiles and both tasks, checks public codes and exact gains at five shifts including the sign change and last grid point, and repeats with the early columns filled. The full count uses the proof and integer arithmetic.

~~~sh
set -eo pipefail
x=artifacts/tc-followup/interfaces/value-bit
shasum -a 256 -c "$x/inputs.sha256"
(cd "$x" && shasum -a 256 -c SHA256SUMS)
(python3.11 -B "$x/count.py" && python3.11 -B "$x/sample.py") | cmp - "$x/check.txt"
~~~
