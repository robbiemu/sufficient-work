# A normal-scale family with a recoverable price and witness

Write $Q_7,Q_8$ for the two decoded product entries and $Y$ for the exact product. The contribution to the /8 loss minus the /7 loss is
$$
(Q_7-Q_8)(2Y-Q_7-Q_8).
$$
In particular, changing $Y$ by $z$ with the bank fixed changes this gain by $2(Q_7-Q_8)z$. Costs add across tiles. We use $1\le g\le128$, $m=64g$, $k\ge584+4g$ and two 32-column batches. Larger widths are zero-padded. All source scalars in the following description are BF16. The [explicit sparse matrices](construction.py) use four private coordinates per tile, 18 shared low-drive coordinates, 512 shared high-drive coordinates, 16 offset coordinates, 36 bias coordinates and separate weight and activation anchors. Coordinates called private simply have weights supported in a single tile.

## The first 77 binary places

Use 11 rows of each tile and 13 columns of each batch. Each row has its own shared drive coordinates, active only in its designated columns. The weight anchor sets the desired row maximum and multiplies zero. The activation anchor has zero weight. Unspecified entries vanish. On a featured row the effective private weight is $2^w$. For $w\ge-12$ this is the first private weight, with the second zero. For $w=-19$ use the pair $(2^{-12}+2^{-19},-2^{-12})$. The two private inputs in a column are identical. Other rows may have a true private product there, but their change of decode is zero.

A fine weight row at exponent $e$ has maximum $M=(33/32)2^e$. Its drive weights are $2^{e-1}$ and $(17/32)2^e$, summing to $M$. The /7 scale is $1207\cdot2^{e-13}$ and the drive codes are 3 and 4. The /8 scale is $M/8$ and the codes are 4 and 4. Consequently the decoded drive coefficient difference is $2^{e-13}$ since $7\cdot1207=8449$ and $M=8448\cdot2^{e-13}$. A coarse row has maximum $7\cdot2^e$ and drive weight $(15n/16)2^e$ for $n=2$ or $4$. Both codes are $n$, and their difference in decoded weight is $n2^{e-3}$. The source drive weight is their midpoint.

The paired activation drive uses two copies of the fine weight pair. Let $a=238\cdot2^{-12}$. In the first column feed both coordinates of the first pair $a$, leaving the second pair zero. Its column maximum is $a$, its scale $1919\cdot2^{-22}$ and its decoded maximum $a+2^{-22}$ since $127\cdot1919=238\cdot1024+1$. In the second column feed the first pair $127\cdot2^{-12}$ and the second pair $111\cdot2^{-12}$. Its scale is $2^{-12}$ and both drives decode exactly. The effective drive across these two pairs is $a$ in the second column. Take opposite private-input signs in the two columns, positive in the first. This leaves a factor of $2^{-22}$ in the varying gain. An ordinary column with scale $s$ has maximum $127s$ at the activation anchor, and drive $h$ is decoded exactly.

For digit $d_j\in\{0,\ldots,127\}$ the absolute private input is $(128+d_j)2^x$. Every magnitude is strictly below half the activation scale. The last column gives the exponent $t_j$ of the resulting gain increment for increasing $d_j$ by one.

| $j$ | Weight row $(e,n)$ | $w$ | Activation drive $(s,h)$ | $x$ | $t_j$ |
|---:|---|---:|---|---:|---:|
| 0 | fine $-9$ | −19 | paired | −21 | −83 |
| 1 | fine $-9$ | −12 | paired | −21 | −76 |
| 2 | fine $-5$ | −19 | $(2^{-12},2^{-12})$ | −21 | −69 |
| 3 | coarse $(-9,2)$ | −19 | $(2^{-12},2^{-12})$ | −21 | −62 |
| 4 | coarse $(-9,2)$ | −12 | $(2^{-12},2^{-12})$ | −21 | −55 |
| 5 | coarse $(-9,2)$ | −12 | $(2^{-5},2^{-5})$ | −21 | −48 |
| 6 | coarse $(-9,4)$ | −12 | $(2^{-5},2)$ | −21 | −41 |
| 7 | coarse $(-2,4)$ | −12 | $(2^{-5},2)$ | −21 | −34 |
| 8 | coarse $(-2,4)$ | −5 | $(2^{-5},2)$ | −21 | −27 |
| 9 | coarse $(-2,4)$ | 0 | $(2^{-5},2)$ | −19 | −20 |
| 10 | coarse $(-2,4)$ | −2 | $(2^{-3},8)$ | −12 | −13 |

For example the first unit is $2\cdot 2^{-22}\cdot2^{-22}\cdot2^{-19}\cdot2^{-21}=2^{-83}$. Thus these digits alone give $2^{77}$ consecutive gains on that grid, up to a constant. The envelope forces every exact target onto $2^{-40}\mathbb Z$ and every decoded product onto $2^{-44}\mathbb Z$. Once the bank is known the variable gain $2\langle Y,Q_7-Q_8\rangle$ always lies on the $2^{-83}$ grid. This first row and column pair attain a single step of that uniform grid.

## Filling the upper places

The next 52 rows have maximum $7/4$. At 512 shared coordinates every weight is $15/16$, midway between its /7 decode of 1 and its /8 decode of $7/8$. In 48 rows the four private weights are $(7,7,6,7)/4$, and in four rows they are $(6,6,4,7)/4$. The four sums over rows are $(90,90,76,91)$. At the 36 shared bias coordinates all these rows have weight $13/128$, which has W4 code zero at both scales.

The remaining 19 columns have activation scale $1/8$, imposed by the maximum $127/8$. The following entries give the number $n$ of active shared drive coordinates and their decoded value $h$. The first $n$ coordinates are active. The small offset perturbations specified below preserve their exact sum $nh$. The bias inputs are zero in the first three columns and are all $+127/8$ on task one and $-127/8$ on task two in the final 16.

| Columns | Count | $n$ | $h$ |
|---|---:|---:|---:|
| First | 1 | 2 | $1/2$ |
| Second | 1 | 4 | 8 |
| Third | 1 | 512 | 8 |
| Four offset-bearing columns | 4 | 512 | $63/8$ |
| Remaining columns | 12 | 512 | $127/8$ |

In one such column set $D=nh/8$. Each of the 52 rows has $Q_7-Q_8=D$. A private scalar $x$ in field $j$ contributes $a x$ to the tile gain with $a=2D w_j$ and $w_j$ the corresponding row sum. Give each of the four scalars the independent alphabet consisting of zero and every signed BF16 value of magnitude between $2^{-14}$ and $x_* =255\cdot2^{-12}<1/16$. There are 2,561 levels. They all encode to zero and the largest gap between adjacent levels is $2^{-12}$.

Suppose the gains already range over $L$ consecutive integers in $2^{-83}$ units. If every successive shift from the new scalar is at most $L$ units, the translated intervals cover all integers from their least to their greatest endpoint, including their boundaries. The new count is $L+2^{83}(2a x_*)$. All these shifts are integer multiples of $2^{-83}$. For the four scalars of the first column the largest possible step in physical units is $(2/8)\,91\,2^{-12}<2^{-6}=2^{77}2^{-83}$. After this column the covered interval has width above 10. The next four steps are at most $728\cdot2^{-12}<1$. After this second column the width exceeds 350, whereas the largest step in any remaining column is $2\cdot1016\cdot91\cdot2^{-12}<46$. This proves coverage through all 76 additions. Reversing the order and greedily taking the largest permitted shift below the current target gives one public, deterministic representation of every gain.

The resulting alphabet has exactly
$$
M=2^{77}+2^{83}(2x_*)\sum_{c=1}^{19}2D_c(90+90+76+91)
=12{,}305{,}204{,}616{,}640{,}233{,}586{,}667{,}439{,}521{,}792
$$
members in the constructed interval. The gain for code $u\in\{0,\ldots,M-1\}$ on a tile equals
$$
G_1(u)=B+R+2^{-83}u,\qquad G_2(u)=-B+R+2^{-83}u.
$$
Here
$$
B=2\cdot52\cdot (512\cdot1776/64)\cdot36\cdot(13/128)(127/8)
=85{,}766{,}148.
$$
The sum of the 16 terminal drive codes is $4\cdot63+12\cdot127=1776$. The private contribution at its minimum in the 19 columns is $-x_*\sum_c2D_c\cdot347$. This and the 11 low rows determine $R$. To check the low rows, the digit biases give $128\sum_j2^{t_j}<1$. Each coarse drive alone has zero gain. For each paired fine row write $v=2^{e-13}$ and $\epsilon=2^{-22}$. Its drive-only gain is $v(a+\epsilon)(-2M_w\epsilon-v(a+\epsilon))-(va)^2$ with $M_w=(33/32)2^e$. The single fine row gives $-2^{-60}$. Substitution gives $|R|<640{,}000$ and $M2^{-83}<1{,}280{,}000$. Thus all first gains are positive, all second gains are negative, and the least first gain exceeds 63 times the full first-gain spread. The known bias uses normal, exactly decoded A8 inputs on ordinarily rounded W4-zero coordinates. It consumes no hidden information.

## An independent offset on each task

Use the final row of the first tile. The other tiles' final rows are zero. Set the weight anchor to $7/4$. On each of the 256 consecutive pairs of shared high-drive coordinates set weights $(129/128,-1)$. The two magnitudes have the same W4 code under each prescription, 4 for /7 and 5 for /8. Each pair receives equal decoded activation values since each active prefix of length $n$ is even. The extra 16 offset coordinates are activated only in the four offset-bearing columns and decode to zero. Consequently the decoded product of this row vanishes under either mask.

At a selected column, $h=63/8$. Start with all pairs receiving $(h,h)$. The exact target is $256 h/128=63/4$. In up to 256 pairs change the inputs to $(h+\epsilon,h-\epsilon)$ with $\epsilon=1/32$ or $-1/32$, using the same sign in those pairs. The perturbed entries are normal BF16 and strictly within the same A8 cell. No other row changes its exact target because its drive weights agree on the pair. The adjustable shift in this last row is $j(257/4096)$ with $-256\le j\le256$. Its coarse centers range from $-5/16$ to $509/16$, with gap less than $1/4$.

The 16 extra coordinates supply every multiple of $2^{-40}$ in $[0,1/4)$. Split its 38-bit integer into five 7-bit digits and a final 3-bit digit. For the first multiply the effective weight $2^{-19}$ by $(128+d)2^{-21}-128\cdot2^{-21}$. Four coordinates realize this product of differences using weights $(2^{-12}+2^{-19},-2^{-12},-2^{-12}-2^{-19},2^{-12})$. The next four digits use opposite weight pairs of magnitudes $2^{-12},2^{-5},1,1$ and input pairs $((128+d)2^x,128\cdot2^x)$ with $x=-21,-21,-19,-12$. Four more weight-one coordinates each receive $d2^{-7}$ for the last digit. They contribute $d2^{-5}$ together.

All coarse centers are on the $2^{-40}$ lattice. Their intervals overlap through the range $[0,32)$, so the exact target can be $n2^{-40}$ for every $0\le n<2^{45}$. Choose $j$ by rounding down on the coarse grid and clamping to its endpoints. The fine coordinates provide the remainder. The other 28 columns in this row contribute a fixed $2^{-16}+2^{-6}+256+12(127/4)^2$ to its squared loss. By Lagrange's four-square theorem every $0\le V<2^{90}$ is a sum of four squares of nonnegative integers below $2^{45}$. Fix a representation for each $V$. The four selected columns then add $V2^{-80}$ independently of mask and task. The count requires no efficient four-square solver. [Earlier use of the four-square theorem and source](../../tc-overnight/shared/theory/loss-information.md#independent-offsets-using-one-more-row)

## Recovering the information

Choose arbitrary first-task indices $u_{1i}$ and pairwise distinct second-task indices $u_{2i}$. Switching tile $i$ from /8 to /7 reduces first loss by $G_1(u_{1i})$ and increases second loss by $P_i=-G_2(u_{2i})>0$. For a set of $j$ switches and a set of $j-1$ switches, delete their intersection. The remaining sets have sizes $\ell+1,\ell$ with $\ell\le\min(j-1,g-j)\le63$. The extra first gain dominates $\ell$ full spreads, so every larger count gives a strictly better first loss. Consequently the count of every optimal witness is the largest feasible count.

Write $b_0$ for the all-/8 second loss and $b_j$ for $b_0$ plus the $j$ cheapest prices. At $b_j$ the only feasible $j$-switch set is that cheapest prefix. The first ceiling producing at least $j$ switches is therefore $b_j$, even when there are ties elsewhere. These are grid points in a finite public range. A finite binary search using just the witness and infeasibility can recover them. Successive prefixes reveal their added labels, successive ceiling differences give the prices, and successive first-loss differences give the first gains. The two affine formulas give every hidden index. Rebuilding the known input representation from those indices with zero offsets and subtracting the two baselines recovers $V_1,V_2$.

Let $(M)_g=M(M-1)\cdots(M-g+1)$. There are $2^{180}M^g(M)_g$ mutually distinguishable inputs. Storing their index in the public family attains the ceiling of the base-two logarithm. Randomization with zero error and a sure cap cannot beat the count, since coins can be fixed good simultaneously for the finite family and a finite distinguishing query set. The same counting applies to prefix-free packets.

For the ordered subfamily make the first indices distinct and give them the same relative order as the second indices. The cheapest price then has the largest first gain. At every feasible ceiling its longest affordable sorted prefix is the unique optimum. All first indices and the first offset can be discarded for mask-only answers. Distinct second sequences and second offsets remain distinguishable by the forced thresholds. The exact mask-only family count is $2^{90}(M)_g$. A priced answer additionally distinguishes all $\binom{M}{g}$ sorted first sets and $2^{90}$ first offsets, yielding $2^{180}(M)_g\binom{M}{g}$. At 76 tiles the caps are respectively 7,940 and 15,509 bits. On the larger arbitrary-first family the priced cap is 15,879. A mask-only lower bound on the larger family follows from its ordered subset. Its exact mask-only minimum is open.
