# Recovering 15,928 bits from priced optimal masks

Fix the weights and both encoded activation banks from the [normal-scale construction](../../normal-bits/construction.md). Take $g=76$ tiles, $m=4864$, $k=896$ and two batches of 32 columns. Eight padding coordinates have zero weight. Every nonzero source weight is BF16 in absolute value in $[2^{-12},2)$ and every nonzero source activation in $[2^{-14},16)$. The W4 and A8 codes use the registered nearest-even rules. In particular a zero A8 code admits either endpoint of its rounding cell. Several inputs below use these ties.

Let $t=2^{-83}$ be the gain unit and $\tau=2^{-80}$ the loss unit at fixed gain. The tile gain is the all-/8 loss minus the all-/7 loss on that tile. For a row and column, put $D=Q_7-Q_8$, where the two $Q$ values are the public decoded products. Changing the true product by $y$ changes the gain by $2Dy$. The 11 low rows, the 52 repeated high rows and the final special row have the weights in the original construction. The special row occurs in tile zero. The corresponding rows on the other tiles vanish. Column numbers below start at zero.

## Private gain interval

Keep the 11 original low digits. For each of the four private inputs in each high column use zero or any signed BF16 magnitude from $2^{-14}$ through $1/16$, including both endpoints of the zero-code A8 cell. Their greatest adjacent gap remains $2^{-12}$. Let $a$ range in the original order over the 76 positive coefficients $2D w$, with $w$ in $(90,90,76,91)$. Starting with $L=2^{77}$ sites, the next translated intervals overlap or meet whenever $2^{-12}a\le Lt$. They supply $L+(a/8)/t$ consecutive sites. This holds at all 76 stages and gives

$$
M=12{,}353{,}460{,}320{,}426{,}604{,}198{,}960{,}924{,}983{,}296.
$$

The smallest private word uses every negative high endpoint. The two gain intercepts are $C_1=B+R'$ and $C_2=-B+R'$ with the original $B=85{,}766{,}148$ and $R'=R-(1/16-255/4096)\sum a$. In particular $|R'|<640{,}000$. The reverse greedy interval construction fixes one source for each private word $u_i\in[0,M-1]$. All words and site counts in this note are integers.

## Four exact squares in columns 0 through 3

Reset the four formerly square-bearing columns 16 through 19 to the ordinary equal drive $63/8$ and zero extra inputs. This preserves their regular-row products. Their special-row decoded products are zero. We will vary their drives later.

Write $\rho=15/16$ for the regular weight on each of the 512 high-drive addresses. In each of columns 0 through 3 replace a zero drive pair by $(x,-x)$. This leaves the regular product unchanged. The special row has weights $(129/128,-1)$ on the pair, giving a true shift $(257/128)x$. Its decoded product is zero. Use $x=0$ or $x=(128+d)2^{-21}$ for $0\le d\le127$. These choices are strictly inside every one of the four zero-code cells.

Use the first 12 of the 16 extra addresses on this special row for a fine field. The first four weights realize the original effective $2^{-19}$ times the difference $(128+d)2^{-21}-128\,2^{-21}$. The successive opposite-weight pairs have magnitudes $2^{-12},2^{-5},1,1$. Use the same input difference on each pair, with independent $d$. In units $2^{-40}$ the first three digits have rates $1,2^7,2^{14}$. The last two each have rate $2^{19}$. The fine field therefore contains

$$
F=2^{21}+2\cdot127\cdot2^{19}
$$

consecutive sites starting at zero. The greatest gap between successive contributions of one drive pair is $(257/128)2^{-14}$, which is less than $F2^{-40}$. Adding the 256 independent pairs gives every root $r2^{-40}$ for $0\le r<2^{36}$ since $F2^{-40}+256(257/128)255\,2^{-21}>1/16$. The other rows have zero weight on the extra addresses. Lagrange's four-square theorem supplies all $2^{72}$ consecutive loss ticks starting at the zero-root baseline. Each chosen root fits because each square is bounded by the sum. For example, the four roots $68{,}719{,}476{,}735$, $370{,}725$, $402$ and $1{,}329$ give the last tick. [Original four-square source](../../../tc-overnight/shared/theory/loss-information.md#independent-offsets-using-one-more-row)

## Increasing the interval without changing gains

In columns 4 through 12 the common high drives have zero code and start at zero. Only the 52 high rows and the special row can change when varying these drives. Their decoded products are zero in these columns. In each row of the table fill the indicated number of coordinates, one column at a time and one coordinate at a time, through every permitted positive BF16 level up to $x_*$. The column's regular target starts between zero and $y_0$. The special target starts at zero.

| Columns | Filled per column $n$ | $x_*$ | Largest level gap $d$ | Upper bound $y_0$ |
|---|---:|---:|---:|---:|
| 4 | 32 | $255\,2^{-21}$ | $2^{-14}$ | $(7/2)255\,2^{-21}$ |
| 5, 6 | 512 | $255\,2^{-21}$ | $2^{-14}$ | $(7/2)255\,2^{-21}$ |
| 7 through 11 | 512 | $255\,2^{-14}$ | $2^{-14}$ | $(7/2)255\,2^{-19}$ |
| 12 | 512 | $255\,2^{-12}$ | $2^{-12}$ | $(7/2)255\,2^{-12}$ |

One step changes the total loss in absolute value by at most

$$
2d\left[52g\rho(y_0+n\rho x_*)+
              n(129/128)^2 x_*\right].
$$

At the end the increase is at least $52g(n\rho x_*)^2$. The final special square is nonnegative. Every change at fixed gain is a multiple of $\tau$. At each new column the step bound is at most the preceding number of loss sites times $\tau$. Thus the translated intervals cover from the original lower endpoint through the new endpoint even if individual steps decrease. For column 4 the 32-coordinate limit makes the first step bound fit the initial $2^{72}\tau=1/256$. The nine columns leave $A_0=5{,}599{,}656{,}289{,}930{,}538{,}943{,}177{,}551{,}773{,}696$ sites. [Exact inequalities](counts.py)

## Two common drives at a fixed gain

Column 15 has 512 shared entries with A8 code 64 and true value 8. Vary a prefix of $|q|$ entries by $\operatorname{sgn}(q)/16$. Both endpoints still round to 64. Require $-508\le q\le508$ to reserve four entries of total displacement for a later step. In columns 16 through 19 use a signed displacement $\pm1/32$ per prefix entry about $63/8$, strictly inside code 63. Let $b$ be the sum of their four signed prefix lengths. Split $b$ as evenly as possible among the four columns, giving the first few columns one extra unit whenever needed. Every $-2048\le b\le2048$ is available.

These changes add the same gain $Z$ to every tile. The two decoded differences are 512 and 504. Therefore

$$
Z=2\cdot52\rho\left(512q/16+504b/32\right)=\frac{195}{8}k,
\qquad k=128q+63b.
$$

For a given $k$, the feasible $q$ form a progression with step 63, since $q\equiv32k\bmod 63$. Its extreme elements come from intersecting $[-508,508]$ with $[(k-63\cdot2048)/128,(k+63\cdot2048)/128]$. If this intersection has no member of the residue class, skip $k$.

The special row can be kept exactly at its initial target in each of columns 13 through 19. A single same-sign prefix starts on an even pair boundary. At most 255 complete pairs and one positive-weight entry are present before the final complete pair. Its residual weight sum has magnitude below $3$, or at most $2$ for a complete 512 entries. Even for the larger step $1/16$, the special-row displacement has magnitude below $1/4$. It is on the $2^{-40}$ lattice. The original 16 extra coordinates cover every lattice site in $[0,1/4)$ and negating all their inputs gives its reflection. Use them to cancel the displacement. They have zero code and affect only this row. [Original fine digits](../../normal-bits/construction.md#an-independent-offset-on-each-task)

For each fixed $(q,b)$ now vary the inactive drives in columns 13 and 14 and compensate them in column 15. For stages $d=0,1,2,3,4$, take lengths

$$
n_{13}=(0,128,256,384,480)_d,\qquad
n_{14}=(4096d-n_{13})/32 .
$$

Use a common sign $\epsilon=\pm1$. Change $n_{13}$ and $n_{14}$ zero-coded entries by $\epsilon/16$ and use effective prefix $q-\epsilon d$ in column 15. The available counts are 510 and 508 respectively. The three $D$ values are $1/8,4,512$. The identity $n_{13}+32 n_{14}=4096d$ proves gain preservation. The three special-row targets are corrected as above.

For a regular high row, write the all-/8 error in these columns as $D/2+p+s$ where $p$ is the private contribution, $|p|\le7/16$, and $s$ is the shared target displacement. The term $D\,\Delta s$ sums to zero across columns at fixed gain. A consecutive stage therefore changes the loss in absolute value by at most $52g\sum_j 2u_j v_j$, with

$$
u_j=7/16+\rho(480,497,512)_j/16,\qquad
v_j=\rho(128,125,1)_j/16.
$$

This fits $A_0\tau$. The average of the two signed endpoint losses exceeds the starting loss by exactly $52g\sum_{n\in\{480,497,4\}}(\rho n/16)^2$. At least one endpoint reaches that increase. The total number of consecutive sites for each $(q,b)$ is at least

$$
A=A_0+2^{80}\,52g\sum_{n\in\{480,497,4\}}(\rho n/16)^2
=13{,}430{,}784{,}483{,}056{,}822{,}902{,}472{,}568{,}733{,}696.
$$

## Counting the additional loss variation for each common gain

Fix all private words and one $k$. Each step to the next feasible $q$ increases $q$ by 63 and lowers each of the four biased-column lengths by 32. It preserves $Z$. Let $\sigma=1$ on task one and $-1$ on task two. The all-/8 regular-row errors in these four columns have the extra bias $\sigma B_0$ with $B_0=36(13/128)(127/8)=59436/1024$. Column 15 has zero such bias. Write $s_F=\rho q/16$ and $s_j=\rho b_j/32$ for the shared target displacements. After cancellation of the $D\,\Delta s$ terms, the following is a lower bound on the absolute difference of the two endpoint baseline losses. Take $\Delta$ from the smallest to the largest feasible $q$.

$$
W_\sigma(k)=52g\max\!\left(0,\
\left|\Delta(s_F^2)+\sum_{j=1}^4\Delta(s_j^2)+
2\sigma B_0\sum_{j=1}^4\Delta s_j\right|
-\frac78\left(|\Delta s_F|+\sum_{j=1}^4|\Delta s_j|\right)\right).
$$

The subtracted term bounds all unknown private contributions. Consecutive baselines differ by at most

$$
2\cdot52g\big[(30+7/16)\rho(63/16)
                  +4(15+B_0+7/16)\rho\big]<A\tau .
$$

The intervals therefore overlap along the progression. For every private vector this gives $A+W_\sigma(k)/\tau$ consecutive sites starting at the smaller of the two endpoint baselines. Both baselines are determined by the canonical private words, the public construction and the two extreme $q$. The balanced four-way split is fixed for negative $b$ as well. Successive splits differ by the same amount in every coordinate. Thus their summed square difference equals $(b_{\rm last}^2-b_{\rm first}^2)/4$. The integer calculation uses units $2^{-10}$ for each $s$ and $B_0$. [Per-shift counts](counts.py)

At each extreme $k=\pm194048$ there is just one $(q,b)$. Extend each end outward by moving address zero in the last 12 columns, one column at a time, from zero through $\pm l/4096$ for $1\le l\le256$. These are BF16 inputs in the zero-code cell. The 52 regular rows have weight $7/4$ on this address and $D=1016$. The other rows have $D=0$. This gives 3,072 more equal shifts per end, of physical size $184912/4096$. The same $A$ loss sites remain available because these columns are disjoint from all intervals used to construct $A$.

## From the count to the price decoder

For each task the vector of true gains has coordinates $C_\sigma+Z+t u_i$. The possible normalized vectors are a union of translated $g$-dimensional cubes with side length $M$. Sort the attained common shifts $Z/t$ and choose the first containing cube for every vector. Its private words and the physical common shift are then determined. Use all repeated coordinates on task one and require distinct coordinates on task two.

For the appropriate choice of $P(n)=n^g$ or $P(n)=(n)_g=n(n-1)\cdots(n-g+1)$, the first cube contributes $P(M)$ vectors. A later cube at distance $h$ gain ticks from the preceding cube contributes $P(M)-P(M-h)$ vectors. Every intersection with an earlier cube lies in the immediate predecessor, including when distinct coordinates are required. Every gap here is below $M$. Multiply each new vector count by its corresponding number of allowed loss sites. Select one representation for every site, for example the first in a fixed order on the finite source alphabet. The two tasks are independent. The replay counts 380,223 core shifts and 6,144 tail shifts. The product of the two task counts exceeds $1.013822\cdot2^{15927}$. [Integer comparison](output.txt)

All second gains are negative. All first gains exceed 37 within-source first-gain spreads. Indeed their shared displacement is at most $(195/8)194048+3072(184912/4096)$ in absolute value, and the spread is at most $(M-1)t<1{,}278{,}000$. For a set of $j$ switches from /8 to /7 and one of $j-1$, deleting their intersection leaves $h+1$ and $h$ switches with $h\le\min(j-1,76-j)\le37$. The larger set gives a strictly lower first loss. Thus all optimal witnesses have the largest affordable switch count.

Because second-task prices are positive and distinct, the least ceiling permitting $j$ switches forces exactly its $j$ cheapest tiles. A binary search with the mask and infeasibility finds that ceiling on the finite public $2^{-88}$ loss grid. Adjacent forced masks identify the new tile. Differences of their exact first losses and threshold ceilings recover both tile gains. The threshold for zero switches identifies the all-/8 second loss, and its returned price gives the all-/8 first loss. After reconstructing the two canonical private vectors and shifts, subtract each known interval origin to recover the two loss labels. The procedure needs no rule for choosing among other optimal masks.

Consequently all counted label pairs are distinguishable by repeated rational ceilings. This proves a worst-case lower bound of 15,928 bits for fixed-length packets or the worst-case cap of prefix-free packets. Together with the [full-fiber upper bound](upper.md) it gives the exact minimum for priced masks and for exact losses of all masks on these particular public banks.
