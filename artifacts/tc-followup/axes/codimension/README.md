# Two common input coordinates at unit scale

Internal PR 22 result, pending independent review. In [the conditional ternary model](../../papers/shared.md#1-what-is-shared) both entrywise lower bounds are attainable at the supplied width for the class of oriented images below. There can be **two overlapping extra rows at arbitrary rank**, both product operator norms can equal one and the two extra rows can have unrelated signs. The [example](#two-products-at-384-bits) fails the earlier [unequal-probability test](../two-extra/README.md#unequal-probabilities) for every pivot choice.

The new step is a planar coupling for an entire disk of private columns. Its [proof](angles.md) includes a finite polynomial certificate for opposite signs. A separate [two-group calculation](#a-deterministic-sum-and-a-random-difference) covers a deterministic sum row of length greater than one. General codimension two remains open.

## Contract

Take $A$ of size $m\times k$, $B=[B_1\ B_2]$ of size $k\times n$, $C_i=AB_i$, $\|C_i\|_{\rm op}\le1$. Fix common orthogonal $L$, private orthogonal $R_i$ and a single $G\in GL(k)$ before drawing. The centers
$$
                  X=LAG,\qquad Y_i=G^{-1}B_iR_i^\top
$$
are in $[-1,1]$. The sender sees both inputs and rounds each scalar adjacently to $\{-1,0,1\}$ with its prescribed mean. The same weight draw $U$ serves both products and $\mathbb E[UV_i]=T_i=LC_iR_i^\top$. All $2k(m+n)$ field bits are charged including deterministic values. Real transforms are free. The random choices below belong to one law at fixed centers.

Write $T=[T_1\ T_2]$ and $r=\operatorname{rank}T$. An integer entry of mean $t$ has second moment at least $|t|$. Simultaneous attainment of
$$
              D_i=\mathbb E\|UV_i-T_i\|_F^2
                   \ \ge\ F_i=\|T_i\|_{1,e}-\|C_i\|_F^2
$$
therefore amounts to adjacent rounding of every product entry as well. Here $\|\cdot\|_{1,e}$ is the sum of absolute entries. If a minimizer of the [frame program](../../papers/shared.md#4-every-ceiling-at-the-supplied-width) at a given ceiling qualifies, this gives the exact price there. Selecting minimizing axes remains a separate question.

## A sufficient condition on the image

Partition the output coordinates into four nonempty sets. Sign rows once as desired. Suppose $m=r+2$ and for each column $t$ of $T$ the four group sums are
$$
                    \sum_{j\in G_i}t_j=h_i^\top z,\qquad i=1,\ldots,4,        \tag{1}
$$
where $h_i$ are fixed planar vectors spanning the plane, $\|h_i\|_2\le1$ and $\|z\|_2\le1$ for the private pair $z$ of that column. The pair is uniquely determined by these equations. Choose a single basis for the plane. In the following tests ignore vectors on either coordinate axis.

* At most two remaining vectors always qualify.
* Any number qualify if row and coordinate signs make them nonnegative simultaneously.
* More generally choose a random subset of the remaining indices with inclusion probabilities $\|h_i\|_2$ such that every subset qualifies by one of the preceding two tests. In particular $\sum_i\|h_i\|_2\le2$ on the remaining indices suffices. The polytope $0\le p_i\le1$, $\sum p_i\le2$ has integral vertices by perturbing two fractional entries, or the lone fractional entry.

**A simple arbitrary-width instance.** Take two singleton groups with $h_1=e_1,h_2=e_2$. Thus $z$ is just two coordinates of $t$, so the column norm bound automatically gives $\|z\|\le1$. The two remaining sums can use **any two** rows of norm at most one, even when they both depend on both coordinates. Each remaining group can be as large as desired. Equivalently, after two rows are omitted, each omitted row may also use its own disjoint set of further pivots with coefficients $\pm1$. Unconstrained output coordinates may be appended using ordinary identity slots.

**A choice of gauge without two identity pivots.** At rank two in four coordinates choose an orthonormal column basis of the image as the matrix of rows $h_i^\top$. All groups are singletons. Then $\|z\|=\|t\|\le1$. Turn the longest row onto one axis. If its squared length is at least $2/3$, the remaining three lengths sum to at most $\sqrt{3(2-2/3)}=2$ by the trace. Hence every such orientation attains both bounds. Repeated lines can also be combined in the planar test by using one unit row draw and separate length gates.

## Construction

The [planar lemma](angles.md) supplies one adjacent weight law for two arbitrary unit rows, or for any number in a common quadrant, with the following property. For every finite list of private columns in the unit disk there are simultaneous adjacent private draws with adjacent, unbiased products. The determinant of two ordered labels gives a rounded sine of their angle difference. A separate coupling gives a rounded cosine while preventing a double hit. One can draw the private columns conditionally on the weight labels. For the subset test apply the lemma to the selected unit directions and put the remaining rows at zero. Each conditional private mean is still $z$. An axial row only needs an independent gate of its length and the appropriate signed private label. Each product is zero or a unit of the right sign, and averaging gives exactly $h_i^\top z$.

For each group choose a distinguished coordinate. Use the two planar slots and one private slot per other coordinate, with those private entries equal to their targets. Give each of the latter a deterministic identity row. The distinguished row has $h_i^\top$ in the first two slots and $-1$ in each of its own other slots. This uses $2+m-4=r$ slots and produces exactly (1). Let $w$ be the rounded planar product for this group and column. Its law is the unique adjacent law of the group sum.

To fill the group, round the successive partial sums $s_j$ of its actual target entries to $\lfloor s_j+Q\rfloor$ with a single uniform $Q\in[0,1)$. The successive differences have adjacent support and the correct means, and their sum has exactly the law of $w$. Use this construction **conditional on the sum being $w$**. Write the nondistinguished differences into the private slots. The distinguished output is $w$ minus those differences, as required. The resulting private and product marginals are all correct. The argument uses only one scalar law on the common sum, so no independence of the four rounded sums is needed.

The rank factorization spans both spaces of $T$. For supplied factors of ranks $a=\operatorname{rank}A$ and $b=\operatorname{rank}B$, append $a-r$ orthonormal directions in the remaining oriented weight image paired with zero input, and $b-r$ orthonormal directions in the remaining oriented concatenated input row space paired with zero weight. These fit since $b-r\le k-a$ by rank-nullity on $\operatorname{im}B$. Pad with zeros. All added products vanish. Equality of the product, image and row space gives one invertible gauge by the [rectangular orbit argument](../network-width/README.md#contract-and-orbit). This works on each independent coordinate block as well. With $g$ groups in (1) the same argument uses $m-g+2$ slots whenever this is the joint rank and the planar test passes.

## Two products at 384 bits

Use two singleton coordinates $x,y$ and groups of four called $G,H$. Their sums are $u^\top(x,y)$ and $v^\top(x,y)$ with
$$
           u=(12,5)/13,\qquad v=(4,3)/5\quad\text{or}\quad v=(-3,4)/5 .
$$
The six columns obtained by placing the three words
$$
       (7,-1,1,-7)/10,\quad (-1,-7,7,1)/10,\quad (5,-5,-5,5)/10
$$
in either group with zeros elsewhere are orthonormal. In a further column $b(x,y)$ place the pair first and distribute each group sum equally over its four rows. For both choices of $v$ take

* task one consisting of the six words and $b(7/10,0),b(0,7/10)$,
* task two consisting of the first word in $G$ and the five $b$ columns with pairs $(3,4)/20,(5,-12)/52,(-5,12)/52,(4,3)/20,(-3,4)/20$.

The further columns are orthogonal to the words. The linear embedding $b$ has squared operator norm at most $3/2$, by the two unit row bounds and division across four coordinates. The last two columns of task one thus have squared operator norm at most $147/200$ together. The last five of task two have squared Frobenius norm at most $15/32$. Both full operator norms are one. Rank is eight by the first task. Use the displayed core for supplied factors, so $m=10,k=8,n=14$. The [exact replay](check.py) constructs private laws at the proved weight marginals. The attained losses are

| Second group direction | $D_1$ | $D_2$ |
|---|---:|---:|
| $(4,3)/5$ | $16823/2600$ | $10358053/3380000$ |
| $(-3,4)/5$ | $16823/2600$ | $21914319/6760000$ |

For instance $b(5/52,-12/52)$ needs exact cancellation in $G$. In the second example $b(4/20,3/20)$ needs it in $H$. The normal columns from the groups give a unit two-minor, while the two singleton columns give magnitude $16/65$ or $63/65$. Thus the [totally unimodular image test](../network-width/README.md#a-basis-criterion-in-the-specified-coordinates) fails.

### A sharp obstruction independent of pivot choice

Call an output row active if at least one of its product entries is nonzero. **Every pair of distinct rows must be active together with probability at least $2/5$ at the entrywise bound.** This holds in the specified axes over all gauges and all joint laws. In fact, if the overlap probability for any pair is $q$, then
$$
                      D_1-F_1\ \ge\ (4/5-2q)_+ .                   \tag{2}
$$
Each of the ten rows has an entry of absolute mean $7/10$ in task one. For an integer $Z$ we have $Z^2\ge3|Z|-2\mathbf1_{Z\ne0}$. Apply this to a peak entry in each chosen row and subtract its absolute mean. The two active probabilities sum to at most $1+q$ and all other entries have nonnegative excess. Thus every rule turning on only one of two omitted rows at a time costs at least another $4/5$ in task one, for **every** choice of pivots. This includes [the earlier unequal-probability construction](../two-extra/README.md#unequal-probabilities).

The overlap lower bound is sharp for output rows. In the coupling above use a common uniform variable independent of the unit-direction draws. Activate the two task-one planar columns on $[0,7/10)$ and $[3/10,1)$ respectively, and all five task-two planar columns on $[3/10,11/20)$. The unit directions of the two task-one pairs are coordinate axes, so their active private labels are deterministic. The task-two interval lies inside the overlap. Thus the singleton output rows are simultaneously active with probability exactly $2/5$. The associated identity weight rows themselves are always on.

## A deterministic sum and a random difference

Here is another shape that tolerates a group sum **above one**. In $r$ pivot rows let $X,Y$ be two disjoint group sums, with row signs absorbed. Add the output pair
$$
               s=X+Y,\qquad t=cX-dY,\qquad c,d\ge0,\quad c+d=1.
$$
The first row uses all ones. The second uses the entire first group with coefficient $1$ in state A of probability $c$, or the entire second group with coefficient $-1$ in state B of probability $d$. It suffices to choose adjacent rounded totals $X',Y'$ correlated with this state. Fill each pivot group conditional on its rounded total by the partial-sum procedure above. Only $|s|,|t|\le1$ are needed for the totals argument.

Negate a column to take $s\ge0$. Exchange group names and $c,d$ if necessary to take $t\ge0$, reversing the sign of the second output and exchanging the state names in this description. This relabeling leaves the shared physical state law unchanged. Now $X=t+ds\ge0$.

* If $Y\ge0$, use at most one unit between the two groups. Place mass $t$ of the first unit in A. Place the remaining $X-t=ds$ in B, and the second unit of mass $Y=cs-t$ in A. All fit and give the desired means.
* If $Y<0$ put $Z=-Y=t-cs\le1$. When $X\le1$, round $X,Z$ with the same uniform threshold independently of the state. Their difference is adjacent and the second output is either $X'$ or $Z'$.
* If $X>1$, then $X\le2$. Use $(X',Z')=(2,1),(1,1),(1,0)$ with masses $X-1,1-s,1-Z$. Put the first pair entirely in B. Of the other two masses put $c(1-s),cs$ in A respectively. This fits because $t=Z+cs\le1$. The first output has mean $s$ and the second is binary of mean $Z+cs=t$.

For example distribute $X=21/20$, $Y=-13/20$ equally over two groups of size sixteen with $c=d=1/2$. The added means are $2/5,17/20$. The full squared column length is $3129/3200$. In the state carrying the doubled first total the second output uses the other group, so it stays at one. This calculation also supplies a boundary for a rule that forces each group total to be ternary.

## Verification and limits

The [angle proof](angles.md) uses the [coefficient certificate](mixed.py). The [small replay](check.py) uses a separate rational simplex calculation for the private labels of each actual column. It verifies the same weight distribution for every column, all scalar and product means, adjacent support and the stated losses. The transcript counts per-column atoms before joining columns conditionally. Everything runs with Python 3.11 and the standard library.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/codimension
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~

This gives sufficient conditions at fixed axes, with exact means and an instance-wise encoder. There is no speed claim. For arbitrary codimension two the dependency equations can have many distinct coefficient directions, well beyond the four group sums in (1). Can three or more common pivot coordinates be coupled while preserving the same unit norm guarantee? The [prior multiple-axis review](../../reviews/multiple-axes/review.md) addresses the earlier small-norm and unequal-probability criteria.
