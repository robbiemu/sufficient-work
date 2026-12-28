# Attainment with one more output coordinate than the rank

**The unscaled width-14 instance has an exact all-budget construction.** In the [conditional ternary model](../../../tc-overnight/shared/theory/nuclear-axes.md#model) the [entrywise frame minimum (W1)](../finite-width.md#data-and-precheck) gives the true optimal price at every ceiling whenever joint rank $r$ is at least $m-1$, where $m$ is the number of output rows. There is no extra inner-width or small-norm requirement beyond the original hypotheses. This covers the [two-product example](../two-product-obstruction.md#one-budget-and-two-products) at 980 bits, where compressing the outer axes to rank gives the wrong price. Its endpoint value was [already known](../../reviews/frame-width/review.md#a-sharper-boundary-for-the-example). The new step is attaining **every orientation** of a hyperplane by correlating the two operands. The optimal axes can depend on the budget.

This is a result for [Sao et al., OP4](https://arxiv.org/html/2609.05641v1#S10). The remaining optimization is continuous and may be expensive. In particular this result does not evaluate the 15-dimensional optimum in closed form as a function of the budget. [Plan](../../plans/hyperplane.md) · [Coupling proof](cuts.md) · [Exact construction](law.py) · [Small checks](check.txt)

## Contract and conclusion

Let $A$ have size $m$ by $k$, $B=[B_1\ B_2]$ have $n=n_1+n_2$ columns, $C_i=AB_i$, $C=[C_1\ C_2]$, $r=\operatorname{rank}C$. Assume $\|C_i\|_{\rm op}\le1$ individually. Before sampling fix a common orthogonal output change $L$, separate private orthogonal changes $R_i$, and one invertible inner transformation $G$. Put
$$
 A'=LA,\qquad B_i'=B_iR_i^\top,\qquad
 X=A'G,\qquad Y_i=G^{-1}B_i',\qquad T_i=LC_iR_i^\top.
$$
Require all factor centers in $[-1,1]$ and round to adjacent points of $\{-1,0,1\}$ with each scalar's correct mean. No clipping or saturation. One sender may jointly choose the draws $U,V_1,V_2$ using the two inputs. Each product has correct mean $\mathbb E[UV_i]=T_i$ and the same $U$ is used twice. Charge $2k(m+n)$ bits, including all fixed fields. Real transforms are supplied free. No rounding law needs to be sent. Minimize $D_1$ at $D_2\le b$, with $D_i=\mathbb E\|UV_i-T_i\|_F^2$.

Set $F_i=\|T_i\|_{1,e}-\|C_i\|_F^2$, using the sum of absolute entries, and $N_i=\|C_i\|_*-\|C_i\|_F^2$. In this model $D_i\ge F_i\ge N_i$. Indeed, every integer product entry $Z$ satisfies $\mathbb EZ^2\ge|\mathbb EZ|$. The single-entry decomposition bounds the nuclear norm. Thus $b<N_2$ is infeasible. Otherwise, when $m\le r+1$,
$$
          \boxed{\quad D_1^*(b)=\min_{L,R_1,R_2}\{F_1:F_2\le b\}.\quad}       \tag{1}
$$
The compact minimum exists by continuity. Aligning task two on its singular axes proves feasibility. For algebraic inputs one exact specification is the orthogonality equations, entrywise absolute values, a feasible point and the assertion that no feasible point has a strictly smaller first value. Real quantifier elimination is a finite method. The [frame reduction](../finite-width.md#why-these-widths-suffice-for-the-converse) shortens this search when applicable.

## Why a single extra row suffices

Fix **any** outer axes. Write $T=[T_1\ T_2]$. For full row rank use $X_0=I_m,Y_0=T$. Otherwise for $m=r+1$ choose a normal to $\operatorname{im}T$ and omit a coordinate of maximum absolute normal component. After a row permutation,
$$
                   T=X_0Y_0,\qquad X_0=\begin{bmatrix}I_r\\ x^\top\end{bmatrix},
                   \qquad |x_i|\le1 .
$$
Here $x_i$ is the negative ratio of the corresponding normal component to the omitted one. $Y_0$ consists of the retained rows of $T$. Every column $y$ of $Y_0$ belongs to one of the two task blocks. Its **full** column has squared length $\|y\|^2+(x^\top y)^2\le1$ by that task's operator bound.

Apply the [one-row coupling](cuts.md) to $x$ and *all* these columns. The pivot rows of the weight are deterministic identity rows. Every pivot output therefore rounds adjacently by construction. The omitted row has the same property by the coupling. Every target entry is in $[-1,1]$, so the expected square is precisely its absolute mean throughout. This gives $D_i=F_i$ together at the chosen axes. The zero-rank case uses no core.

For completeness the core can always be realized by a common gauge on the supplied pair. Write $a=\operatorname{rank}A$, $c=\operatorname{rank}B$. The rank factorization spans the image and row spaces of $T$. Append $a-r$ orthonormal complement columns in $\operatorname{im} A'$ with zero input and $c-r$ orthonormal complement rows in $\operatorname{row} B'$ with zero weight. These fit since $c-r=\dim(\operatorname{im} B'\cap\ker A')\le k-a$. Round the complements adjacently. Their products vanish identically. Pad unused slots with zeros. Now $XY=T$, $\operatorname{im} X=\operatorname{im} A'$ and $\operatorname{row}Y=\operatorname{row}B'$. The [rectangular orbit argument](../network-width/README.md#contract-and-orbit) provides $G$. This also explains why extra null columns, dependent inputs and unequal block sizes cause no problem. No uncharged additional latent channels are introduced.

## Two extensions and one failure of a shortcut

* The same proof works when, after a row permutation, the column space of a specified $T$ lies in coordinates grouped into disjoint blocks, and equals a direct sum of full spaces and hyperplanes there, with optional zero rows. Use one law per block and combine. Each column restricted to a block still has squared length at most one. It suffices for a minimizing orientation at a single budget to have this property.
* Transposing the **whole** oriented pair also works if $n\le r+1$ and $\|C\|_{\rm op}\le1$. The latter bound ensures the required column lengths on $T^\top$ in all orientations. It is enough that the actual rows have length at most one for a given orientation. Transpose the resulting factors back, then split private columns. This procedure neither turns the two private blocks together nor gives independent laws to instances sharing a weight.
* Two omitted coordinates can constrain the same pivot choices. Fix the pivots of $X_0$ to two identity rows and take the extra rows $(1,1),(1,-1)$. A column of $Y_0$ equal to $(1/4,1/4)$ has full squared length $3/8$. The difference must stay zero and the sum must never be two. Hence both pivot labels must vanish, impossible with the prescribed means. Use $(1/4,-1/4)$ as a second column to obtain rank two. This rules out this pivot rule, even with arbitrary joint draws. [Changing the center factorization](../network-width/README.md#when-both-operands-are-random) gives other possibilities. The full case of arbitrary codimension remains open here.

## A small price for independence

Take $m=3$, $k=2$, one column per task and use the displayed centers with
$$
 x=(1/7,7/17),\qquad y_1=(49,-17)^\top/53,\qquad y_2=(1,2)^\top/3 .
$$
The final output means are $0,115/357$. The squared column lengths are below one. At cost 20 bits the [nine-atom law](check.txt) attains the entrywise losses
$$
                  (808/2809,\ 9386/14161).
$$
The two shared active bits occur together with probability $15/119$. Forcing **only these two bits** independent would put this probability at $1/17$. The first term of the last row of the first product must then contribute a one with probability at least $1/7+49/53-1=25/371$. At most $1/17$ can be canceled by the other term. The output is ternary of mean zero, so its expected square is at least $2(25/371-1/17)=108/6307$. This is entirely additional error in these fixed centers.

Equality under this restriction is possible. Select both private magnitudes whenever both shared bits occur. Select the active private magnitude on each of the one-bit states with unconditional mass $25/371-1/17$ there. Fill the remaining marginal of each private magnitude when its own shared bit is inactive. These choices attain the bound. For the second task choose one private coordinate with probabilities $1/3,2/3$ independently of the weight. That task still attains its entrywise bound.

Even for the proposed dependent law, dropping the length condition can fail just above one. For $0<a<1/2$ use $x=(a,1/2)$, $y=(1,-2a)$. The extra mean is zero and the squared column length is $1+4a^2$. The first coordinate of $y$ is fixed. The specified law has positive probability of activating the first shared bit alone, since the hit function in (2) of [the proof](cuts.md) is strictly increasing at finite arguments. In that state the extra output cannot vanish. This is a boundary for this law.

## The width-14 instance

Use $A$ spanning the joint image with 14 columns and choose $B_i$ to produce the [original targets](../two-product-obstruction.md#one-budget-and-two-products), or indeed use any supplied factors of these products at any admissible width. Their joint rank is 14 in 15 rows. The squared operator norms are $1/4+5/128^2$ and $100/16^2$, by the incidence Gram and the diagonal entries. Thus (1) applies at their **original scale**, for all $b\ge495/256$. At equality the exact price remains $10875/4096$ by the [endpoint argument](../simplex-price.md#two-consequences-for-shared-ternary-rounding). No smaller inner width is possible by rank. This closes the attainment gap in the [previous sufficient conditions](../network-width/README.md#examples-and-boundary). It leaves finding efficient minimizing axes at intermediate ceilings as a separate problem.

The [test](check.py) also turns one top output axis into a bottom axis with cosine $4/5$ and sine $3/5$. The new normal has unequal nonzero magnitudes, outside the totally unimodular hyperplane test. There are five nonzero coefficients in the omitted row. The resulting core law takes twelve atoms for twenty input columns. The remaining nine identity pivots can be rounded separately. This is an example of orientation-wise attainment, without a claim that these are the optimizing axes.

## Exact computation and limits

The no-hit probabilities specify at most $2^r$ shared states. For one private column the [flow proof](cuts.md#flow-test-for-one-column) uses $O(r2^r)$ edges. The [reference code](law.py) obtains state masses by subset inversion then solves each bounded circulation by shortest augmenting paths. Within a state, arrange the active selection intervals consecutively modulo its mass, separately on the two sides. Both sides have the same total length, so their covering counts agree at every point using half-open intervals. Place any missing marginal in states with the bit off. Across all columns use a common variable within this state. The union of the interval endpoints gives at most $1+2rn$ atoms per state, including the break at zero. The special balancing bit need not be sent or used as a breakpoint for the transmitted labels.

The code takes rational data with Python integers or fractions. It uses rational linear combinations of square roots and never multiplies two general masses. Rational perfect-square ratios identify roots in the same square class. Distinct positive rational square classes give linearly independent radicals over the rationals. To see this, adjoin square roots of the finitely many relevant primes successively. At each earlier stage independent sign changes separate the square-free monomials. A square root of a new prime, if already in that field, must be a simultaneous sign eigenvector since each sign change preserves its square. It would be a rational multiple of just one earlier monomial, impossible by prime parity. Thus each new root doubles the basis and admits its own sign change. This justifies exact zero detection within one constructed law. Nonzero signs separate by refining rational enclosures. Root representatives are local to one construction.

The [replay](check.txt) checks all scalar and product means, support and prices on the paired example, 965 compatible quarter-grid columns across 25 rows, additional signed and clamped rows and the rotated core. It checks the stated failures separately. The suite is a small calculation alongside an analytic proof. It does not solve the continuous frame program numerically. Screening ranks, norm bounds, obtaining axes and gauge lifts, computing and sampling the joint law and checking the resulting products are real costs. These may be prohibitive. Neither faster inference nor a general guarantee with priced axes, clipping or biased conditional products follows.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/hyperplane
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
~~~
