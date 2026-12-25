# How much must an exact calibration sketch retain?

The [fixed W4A8 policy](../../plans/shared.md) permits a stronger statement than equality on a few tested budgets. A small table suffices for **every** loss and mask. For arbitrary finite BF16 inputs, a comparable number of bits can be necessary even for the weaker operation of returning the optimal **first loss and one mask**, or reporting infeasibility. The lower bound holds even if the reader has the exact weights, all the W4 choices and the complete decoded **and encoded** activation bank including its scales. It uses extreme inputs, including saturation and subnormals. It describes a worst case.

## Contract

Fix $m$ output rows, inner width $k$, two batches of 32 columns each and groups of at most 64 consecutive rows, $g=\lceil m/64\rceil$. Use exact squared errors, no transforms, W4 /7 or /8 per group and A8 /127 per column, per-row and per-column positive binary16 scales clipped at both ends, ties to even throughout, as in the linked plan. Let bit 0 mean /7 and 1 mean /8. The weights and shapes are fixed across requests, the two activation batches are presented at setup and a single shared mask is used for both products. A request can give **any rational** second-loss ceiling. Include equality. We charge all input-dependent retained state apart from the specified public inputs. The information lower bounds count fixed-length bits or maximum length with self-delimiting, prefix-free encoding. Private coins with zero error and a sure cap cannot improve a finite counting lower bound of this kind.

### Sufficient in advance

Let $E_t$ be the loss on task $t$ at mask 0 and $\delta_{ti}$ the signed **increase** for switching bit $i$ alone to 1. Then every mask $S$ has losses
$$
 D_t(S)=E_t+\sum_{i\in S}\delta_{ti}.
$$
This follows by summing squared entry errors in disjoint output groups. It preserves all ties and both deterministic and randomized objectives. Conversely a reader answering all mask losses knows these numbers by subtraction. This is a loss sketch for known weights. The retained state need not reconstruct the two inputs or emit their actual A8 codes. A deployment that also needs the latter stores them or encodes current traffic.

Set $L=\lceil\log_2 k\rceil$. The following fixed-width payload suffices when shape and format are public.
$$
 2\big[1046+\lceil\log_2(32m)\rceil+2L
       +g(517+2L)\big]\ \text{bits}. \tag{1}
$$
In fact every unquantized product entry $Y$ has magnitude below $k2^{256}$ and is a multiple of $2^{-266}$. Every decoded entry $Q$ is below $k2^{42}$ in magnitude and is a multiple of $2^{-48}$. The unsigned offset in units $2^{-532}$ is below $32m k^2 2^{1046}$. For a **changed** row its largest weight is below $2^{19}$, since otherwise both prescriptions saturate the scale at 65504 and yield identical rows. Thus on changed rows $|Y|<k2^{147}$. The signed difference is a sum of at most $2^{11}$ terms
$$
 (Q_1-Q_0)(Q_1+Q_0-2Y).
$$
Each is below $k^2 2^{192}$ in absolute value and a multiple of $2^{-313}$. This gives the second width including one sign bit. In particular the finest ticks on huge constant losses need never be repeated in every tile.

To use an all-nonnegative solver, assign the two task costs on group $i$ to be $\max(0,-\delta_{ti}),\max(0,\delta_{ti})$ and carry the constant $E_t-\sum_i\max(0,-\delta_{ti})$. This is the task's unconstrained minimum and is nonnegative. Run the [exact staircase or mean solver](../solver.md) and restore the two constants. A stopped search remains unresolved. Loss preservation never requires running that search.

Setup evaluates the target and both alternatives and sums the contributions. It takes $O(64mk)$ scalar operations with word sizes accounted for above, plus the scale checks and packing. It can stream group by group. One mask needs at most $2g$ additions after decoding. A reader with the original inputs can verify the coefficients by recomputing both alternatives in one pass. Hashes authenticate a known archive only relative to trusted pins. They cannot establish the truth of its underlying arithmetic. One-time calibration does not save this work. A complete stored curve can be cheaper when only budget queries matter.

## Necessary even for optimizing

For $1\le g\le128$, $m=64g$ and $k\ge 6g+88$, there is a **fixed weight matrix** with a family of activation pairs on which any such sketch must use at least
$$
 2(1038+488g)+\lceil\log_2(g!)\rceil\quad \text{bits}. \tag{2}
$$
For returning only a mask and infeasibility the lower bound on a subfamily is
$$
 1038+488g+\lceil\log_2(g!)\rceil. \tag{3}
$$
These counts are exact on the respective constructed families. The family descriptions are public for those upper bounds. They do not give the exact minimum over all BF16 inputs. The case $g=76,k=896$ fits the dimensions of a feed-forward expansion.

### A channel with 488 distinguishable binary places per task and tile

Use four public input coordinates $p,l,h,a$ plus six private coordinates per tile. The symbols private and public here only distinguish coordinate blocks. All coordinates of a vector are observed at setup. Let $u=2^{-24}$, $v=2^{15}$ and $\eta=65504/v$. There are 14 low columns with $(p,l,h,a)=(0,-u,0,0)$ and 18 high columns with $(0,0,2^{22},2^{24})$. Other entries specified below preserve the low scale $u$ and the high scale $65504$. The reconstructed drives are $-u$ and $64\cdot65504$. A weight listed as $p$ or a drive means the weight at that coordinate. All unspecified entries are zero.

| Rows in each tile | $p$ | Drive weight | Tile coordinate and weight |
|---|---:|---:|---:|
| one L | $10.5u$ | $l:u$ | $1:2^{-133}$ |
| one M | $10.5u$ | $l:u$ | $2:2^{-25}$ |
| one N | $7v$ | $h:v$ | $3:4$ |
| one P | $7v$ | $h:v$ | $4:1/8$ |
| one Q | $7v$ | $h:v$ | $5:2^{13}$ |
| 48 identical T | $0$ | $h:7v$ | $6:2^{13}$ |

The six tile weights always decode to zero. On L and M the /7 and /8 scales are $2u,u$ respectively. The /7 scale rounds an exact midpoint up to even. The $l$ weight then rounds to the even level 0 for /7, versus 1 for /8. On N through T the scales are $v,7v/8$. The product difference $Q_0-Q_1$ equals $2^{-48}$ for L and M at a low column, $\eta 2^{33}$ for N, P and Q at a high column and seven times the latter for T. On the other columns it vanishes.

For each task and tile choose independent unsigned words $A,B,C,D,F$ of lengths $108,108,144,112,16$ respectively. Write the following numbers down a single coordinate, padding unused columns with zero. Digits are little-endian. The values are all BF16. The two inputs for the different tasks are specified separately.

* For coordinates 1 and 2 split $A,B$ respectively into thirteen 8-bit digits and a final 4-bit digit. At low column $j=0,\ldots,13$ use digit times $2^{-133+8j}$. Each coordinate sum is less than $u/2$. Every entry rounds to zero.
* Coordinate 3 uses the 18 bytes of $C$ in the high columns, with the same multiplier $2^{-133+8j}$. The sum is below $2^{11}$. Every entry rounds to zero.
* Coordinate 4 uses the sixteen 7-bit digits of $D$ in the first 16 high columns. At $j=0,\ldots,14$ use $(128+d_j)2^{16+7j}$. At $j=15$ use $(1/2+d_j)2^{121}$. The varying part sums to $2^{16}D$. All 16 decode to the same saturated positive level, including the smallest $2^{23}$.
* Coordinate 5 uses $F=f_0+128 f_1+2^{14} f_2$, with 7, 7 and 2 bits. In the first three high columns use $(128+f_0)2^{112},(128+f_1)2^{119},(1/2+f_2)2^{126}$. They decode to the same saturated positive level. The varying part sums to $2^{112}F$.
* Coordinate 6 is used only on the first high column. Its value on task one is $128\cdot2^{120}$, and on task two $-(128+r_i)2^{120}$, where the $r_i$ form any permutation of $0,\ldots,g-1$. Its decoded sign and level are fixed for each task.

For a tile define gain as the /8 loss minus the /7 loss. Changing an unquantized target by $z$ adds $2(Q_0-Q_1)z$ to that gain when the codes are unchanged. Consequently the contribution varying with the five words is exactly
$$
 H=2^{-313}(A+2^{108}B)+
       \eta 2^{-97}(C+2^{144}D+2^{256}F).
$$
The first summand lies in $[0,2^{-97})$, strictly shorter than one step of the second. This gives $2^{488}$ distinct values with $0\le H<\eta 2^{175}$. Put $K=48\cdot7\eta 2^{167}$. The two gains are
$$
 G_i=128K+R+H_{1i},\qquad -P_i=-(128+r_i)K+R+H_{2i}. \tag{4}
$$
Here $R$ is fixed, consisting of the common drives, digit biases and the differences of decoded squares. For clarity, $|R|<5K$. The coordinate 5 biases contribute at most $3\cdot256K/(48\cdot7)$ in magnitude by bounding each input by $2^{128}$. The coordinate 4 contribution has at most 16 such inputs and a weight smaller by $2^{16}$. The remaining nonzero target terms from the drives and decoded square terms each have magnitude below $2^{84}$ per entry, and even $4\cdot64\cdot32$ such terms cost less than $K$. Thus $P_i$ are positive in strictly increasing order of $r_i$, since $\eta 2^{175}<K$. More switches from /8 to /7 always beat fewer in first loss. Each gain is greater than $123K$ and the total possible variation across at most 128 switches is below $128\eta 2^{175}<98K$.

### Independent offsets using one more row

Reserve 84 more coordinates and one unused row in tile one. In this row set the weight on $p$ to $2^{127}$ so both weight scales saturate. It multiplies zero. Use four of the high columns in each task. Each of these columns can independently make the new row's target $2^{-266}b$ for any integer $0\le b<2^{519}$, with **zero** decoded product.

For the low 400 bits take 50 byte digits, each on one coordinate. For digit $d$ at $e=-266+8i$, $i=0,\ldots,49$, put weight $2^s$ and input $d 2^{e-s}$, $s=\min(127,e+133)$. Those inputs are BF16 and below 128, so their decoded values vanish. For the remaining 119 bits take 17 digits of 7 bits each. At $e=134+7i$, $i=0,\ldots,16$, put $s=\min(127,e-16)$ and use two coordinates with weights $2^s,-2^s$ and inputs $(128+d)2^{e-s},128\cdot2^{e-s}$. Both positive inputs saturate to the same code. The decoded weights are opposites. The exact residual contribution to the target is $d 2^e$. All unused columns have zero in these coordinates.

By [Lagrange's four-square theorem](https://isa-afp.org/browser_info/current/AFP/SumSquares/outline.pdf#page=3), every nonnegative integer $V<2^{1038}$ is a sum of four squares of integers of magnitude below $2^{519}$. Fix one representation for each, for example the lexicographically first nonnegative one. Hence this row adds any $V 2^{-532}$ to that task's loss independently of the mask. This is an information argument, with no efficiency assumption on finding the four squares.

### Reading all the hidden information from optimal answers

Start with all /8. Let $b_0$ be the second loss there. This is the feasibility threshold. Write $b_j=b_0+\sum_{r_i<j}P_i$. The first budget admitting $j$ switches to /7 is $b_j$. At equality the $j$ cheapest switches are the unique optimizing mask by (4). Thus the mask oracle reveals all $b_j$ as the first ceilings at which at least $j$ switches appear. These are rational grid points in a known bounded range, so even a finite grid search suffices. It reveals the order $r_i$ at the thresholds. Subtraction of consecutive ceilings gives every $P_i$ and hence every second-task word. The remaining offset is recovered from $b_0$ by subtracting the now known loss of the listed rows. If the optimum first loss is returned, analogous consecutive differences give all $G_i$ and the first offset.

These $g!2^{2(1038+488g)}$ inputs have pairwise disjoint sets of valid answer functions, even allowing arbitrary choice among tied masks. Storing the independent words, offsets and a permutation rank suffices on this family. Fix all first-task words and its offset to zero for (3). The gain is then identical for every switch, so always returning the longest feasible sorted prefix attains the bound on that subfamily. Two distinct hidden inputs that must be distinguished cannot share a packet. For zero-error randomized protocols fix coins good on the finite family and finite distinguishing query set. If prefix-free, the prefix inequality gives the same worst-case bound. This proves (2) and (3). Holding only the first-task switch words fixed at zero and freeing its offset yields a same-family separation of exactly 1038 bits. In this intermediate family the first offset changes no optimal masks and the optimum first loss at $b_0$ recovers all its bits.

The two bounds separate what is needed to **choose** from what is needed to **price** an exact optimum. They do not apply to approximate decisions, coarse fixed query grids, arbitrary placement of a free source-dependent real in the reader, or variable weights supplied after setup. Even at fixed weights, an output metric mixing tiles can introduce interaction terms. For the scalar losses $(s_1+s_2)^2$ on bits, the two single-switch increases sum to 2 but the double-switch increase is 4.
