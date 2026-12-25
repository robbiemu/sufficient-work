# Exactly how many bits can first fail to achieve simultaneous zero?

For one vector output and a second product with full inner rank, the **shape** changes the least rate at which nonattainment is possible. For inner dimension $k\ge2$, a joint sender, and $m,n\ge k$, the first integer bit rate with this failure is
$$
                    b_0=3+\mathbf1_{m=k}+\mathbf1_{n=k}.
$$
Here the first product has $m$ rows and **one** column and the second has $m$ rows and $n$ columns. The class includes $n=k$, where the decoder is just **one inner column short** of the [wide construction](bit-allocation.md#joint-access). Each equality case in the formula matters.

| $m$ rows | $n$ columns on product 2 | Least bits | Draws in the first example |
|---|---|---:|---:|
| $>k$ | $>k$ | 3 | 4 |
| $=k$ | $>k$ | 4 | 8 |
| $>k$ | $=k$ | 4 | 8 |
| $=k$ | $=k$ | 5 | 20 |

**Meaning of failure.** With finite public real books chosen before the sample and the indicated rate, zero errors on both outputs can be approached but cannot be attained. Below $b_0$ this is impossible for any finite law with nonzero first products and rank-$k$ second products. This lower-rate theorem is about **simultaneous zero**. It makes no statement about an infimum with a positive value of either loss.

At every integer $b\ge b_0$ a strictly positive finite source below exhibits the failure. Its first infimum, attainment and infeasibility are given at **all** second budgets. These examples also work with separate senders. The universal claim below threshold uses joint access. The law may depend on $b$.

## Decoder and rate

True products are $F=XY_1$, $S=XY_2$ of sizes $m\times1$ and $m\times n$, with middle dimension $k$. Encode by selecting an $m\times k$ matrix $U$, a $k$-vector $v$ and a $k\times n$ matrix $W$ from three fixed public books with $r,h,q$ entries. Return $Uv,UW$. Optimize over **every** allocation $rhq\le2^b$, including singleton fields. This charges the whole Cartesian product, even when some triples are unused. Charging a lookup index into an arbitrary subset of triples would change the answer. Entries are arbitrary finite reals. There is no decoder side information, postprocessing, random change of books or per-sample basis correction. A joint sender can see all three inputs and randomize. Separate senders see one input each and may share independent coins. Errors $D_1,D_2$ are mean squared Frobenius errors.

The integer-bit thresholds and budget results hold when field lengths are rounded up separately. The lower bounds allow packed fields. The reductions combine field lengths without increasing their sum, and the original construction and three-first-word upgrade fit $b$ and $b+1$ bits respectively. A separate count below concerns Cartesian capacity before fieldwise rounding.

## Why fewer bits cannot fail

Suppose a sequence approaches zero on a fixed finite source. Ignore zero-probability states. One can fix the split and a deterministic assignment by passing to a subsequence. Indeed for each state a message with total error no more than its conditional mean exists. For local rules one can instead realize the random tables with no larger total loss. Each used product converges to its prescribed target.

Connect used matrix and second indices by an edge for each used pair. In a connected component, normalize $k$ rows of one matrix to the identity by a common invertible change of inner coordinates. Choose the rows by a nonsingular minor of a limiting incident product, working sufficiently far along the sequence. Its adjacent second words converge to rank-$k$ limits by reading the corresponding rows. Their other neighboring matrices converge to rank-$k$ limits by inverting a fixed nonsingular column minor. Continue along a spanning tree. In this component's coordinates each first word used there converges to a finite nonzero vector by inversion of a left minor. The limits give every product in the component.

* One component gives a single consistent exact solution. This includes $r=1$ or $q=1$. If $h=1$, even several components can use the same first word. Independently take the one limiting nonzero vector of each component to $e_1$ by a change of basis.
* If $r=2$ and the graph has two components, each has one matrix. There are at most $rh$ first targets and $q$ second targets. For $m=k$ put the identity in the shared field, store the first targets in $rh$ private slots and the second targets in $q$ private slots. A joint sender can select them.
* If $q=2$ and the graph has two components, each has one second word. For $n=k$ its limiting word is invertible. Absorb it into each incident matrix, set the second book to the identity, and store the resulting first coefficients in $hq$ private slots, taking a separate list for each component. The rate is unchanged.

When no field is a singleton the capacity is at least eight. If only $m=k$ holds, avoiding the reductions requires $r\ge3$, hence capacity at least twelve. If only $n=k$ holds it requires $q\ge3$, with the same bound. With both equalities it requires at least $3\cdot2\cdot3=18$. This proves the claimed integer-bit lower thresholds.

## Positive sources at every remaining rate

Use a number $d$ of high second modes, the associated set $\Lambda$, and $p$ matrix groups as follows.

| Case | $d$ | $\Lambda$ | $p$ |
|---|---:|---|---:|
| $n>k$ | 1 | $\{1\}$ | $2^{b-2}$ |
| $n=k$ | 3 | $\{1,3,5\}$ | $2^{b-3}$ |

There are $N=2+2d(p-1)$ equally likely draws. We have $p\ge2$, with $p\ge4$ when $m=k$. Define $g$ to be the all-ones $m$-vector, $a=(1,2)$, $s=(1,3)$ and $f_j=a_j e_1+s_j e_2$ in $k$ dimensions. Put $u_i=i/(4p)$ for $1\le i<p$. The table gives the first coordinates of $c,x_i,y$ and the location $l_j$ of a coordinate used for each $3\le j\le k$. Fill unspecified coordinates of $c$ with zeros and those of $x_i,y$ with ones.

| Case | $c$ | $x_i$ | $y$ | $l_j$ |
|---|---|---|---|---:|
| $m=k$ | $(-1,1)$ | $(1,1+u_i)$ | $(1,2)$ | $j$ |
| $m>k$ | $(-1,0,1)$ | $(1,1,2+u_i)$ | $(1,2,1)$ | $j+1$ |

Let $Z$ have columns $g+e_{l_j}$. Define $H_i$ to have columns $x_i,y$ followed by $x_i+e_{l_j}$. Both $[g,2g+c,Z]$ and $H_i$ have full column rank by subtracting their first column from their later columns. Let $R$ be $I_k$ followed by $n-k$ copies of $e_1$. Put
$$
 t=(4,3,0,\ldots,0,1,\ldots,1)^\top,\qquad
 w=(-3/5,4/5,0,\ldots,0)^\top
$$
in dimension $n$, with $t$ having zeros on $3,\ldots,k$ and ones on the extra columns. Let $J$ have rows $e_j^\top$ of length $n$ for $3\le j\le k$. Use empty blocks when $k=2$. Write $S_0=gt^\top+ZJ$.

| Draw | $F$ | $S$ |
|---|---|---|
| $L_j$, $j=1,2$ | $a_jg$ | $S_\delta=S_0+\delta c w^\top$ |
| $H_{ij\lambda}$, $j=1,2$, $\lambda\in\Lambda$ | $H_i f_j$ | $\lambda H_i R$ |

At any sufficiently small positive rational $\delta$ these are products of strictly positive inputs. Preliminary low inputs are
$$
 X=[g,2g+c,Z],\qquad Y_1=a_j e_1,\qquad
 Y_2=\begin{bmatrix} t^\top-2\delta w^\top\\\delta w^\top\\J\end{bmatrix}.
$$
High inputs are $(H_i,f_j,\lambda R)$. Right-multiply $X$ by $E^{-1}$ and left-multiply both other inputs by $E=I+\mathbf1\mathbf1^\top/(10k)$. Here $E^{-1}=I-\mathbf1\mathbf1^\top/(11k)$. Every entry of each $X$ remains positive since the original entries are between 1 and 3. Multiplying $Y_2$ by $E$ adds a positive column mean divided by ten to each entry and eliminates the small negative entry when $\delta<1/(100k)$. Each separate sender can distinguish its required labels.

### Fixing the size before optimization

Here is a finite recipe for $\delta$. All checks use only the rational source at $\delta=0$. Use $\mu$ no larger than 1, the positive distances between distinct first targets and between distinct second targets, and the smallest **positive** singular values in the list below. A positive rational lower bound suffices. Take $0<\delta<\min\{1/(100k),\mu/10\}$. Write $[S,F]$ for horizontal concatenation. Vertically stacking two such pairs uses the indicated order in both blocks.

1. Include $S_0$, every high $S$, each $[H_i f_1,H_i f_2]$, and the vertical stack of $[S_0,g]$ and $[S_0,2g]$. Their ranks are $k-1,k,2,k$, respectively. The last rank follows because matching $g$ and $2g$ with a common coefficient is impossible.
2. Stack $[S,F]$ on any two **different** high types $(j,\lambda)$, or on a high and a low. Each has rank $k+1$. For a common right coefficient $z$, $Rz$ would have to equal $f_j/\lambda$ on the high. These six or two values are distinct. For a low, using $z$ supported on the first $k$ coordinates gives $S_0z=(7/\lambda)g$ or $(17/\lambda)g$. These differ from either low first target. If $n>k$, already the two second matrices stacked have rank $k+1$ since an extra column copies the first column only on the high. Include these second-only stacks in that case.
3. Stack $[S_{\rm high},a_jg]$ and $[S'_{\rm high},F'_{\rm high}]$ for every choice, even one using the same high twice. The second block would force the top first column to be a positive multiple of $H_i f_{j'}$, which is never on the line of $g$. The rank is $k+1$.
4. When $m>k$, concatenate two high second matrices from different $i$ horizontally and concatenate a high second matrix with either low first column. Each rank is at least $k+1$. After discarding coordinates beyond the first three, the high planes $\operatorname{span}(x_i,y)$ are distinct and none contains $g$.

For clarity, the rank checks use perturbation in Frobenius norm. Decreasing the rank of a matrix costs at least its least positive singular value, by testing a unit vector in its row space killed by the approximation. This requires no assumption on singular values of the decoder itself. The positive singular values of $S_\delta$ are those of $S_0$ and $\sqrt2\delta$, since $c$ is orthogonal to the old column space and $w$ to the old row space. The stacked low matrix in item 1 with $S_\delta$ in both blocks likewise gains one new singular value $2\delta$. The new left direction $(c,c)$ is orthogonal also to the stacked first column, and its right direction is $(w,0)$. Thus the actual second products all have rank $k$.

## The all-budget frontier

For $B_*=4\delta^2/N$ we have

| Budget on $D_2$ | Infimum of $D_1$ | Attainment |
|---|---:|---|
| negative | infeasible | |
| $0\le B<B_*$ | $0$ | impossible |
| $B\ge B_*$ | $0$ | possible |

Take $(r,h,q)=(p,2,d+1)$. Keep $H_i$, first book $(f_1,f_2)$ and second words $\lambda R$. For the lows use
$$
  U_0=[g,\epsilon c,Z],\qquad
  W_0=\begin{bmatrix}t^\top\\(\delta/\epsilon) w^\top\\J\end{bmatrix}.
$$
For $\epsilon>0$ these give $D_2=0$ and $D_1=20\epsilon^2/N$. At $B_*$ simply replace the second column and corresponding private row by zeros. These are signed decoder words for strictly positive source data. The next bit permits exact zero. Use three first words $e_1,2e_1,e_2$, the original preliminary low words, and replace each high matrix by $H_i P$ and private matrix by $\lambda P^{-1}R$ where $P$ has first two columns $f_1,f_2$ and other columns $e_j$. This uses $3p(d+1)$ triples.

### Forcing the allocation

First consider a deterministic assignment. Write $L,E'$ for its **sums** of first and second squared errors. Assume
$$
                          L+E'<4\delta^2. \tag{1}
$$
All distinct first targets must use distinct first cells $(U,v)$ and distinct second targets distinct second cells $(U,W)$. There are $2p$ and $d(p-1)+1$ such targets respectively. This follows by separation, since any individual error in norm is below $2\delta$. Here and below a cell means a pair of indices, even if book entries coincide.

Two distinct high types cannot use the same $(v,W)$, because their stacked predictions would have rank at most $k$, contradicting item 2. The same exclusion holds for a low and a high. The two lows cannot use the same $(v,W)$ either, by the new singular value $2\delta$ and (1). In items 2–4 every implicated perturbation away from nominal at $\delta=0$ has norm less than $10\delta$. Even counting a high draw twice and adding a low correction costs at most $2\sqrt2\delta+\sqrt2\delta$. We obtain
$$
           rh\ge2p,\qquad rq\ge d(p-1)+1,\qquad
           hq\ge 2(d+1),\qquad rhq\le2p(d+1).
$$
In particular $r\le p$ and $h\ge2$.

* If $m>k$, item 4 requires separate matrix indices for different high groups $i$ and a further index for the lows. Hence $r=p$. Each high group uses all $d$ distinct modes on one matrix. For $d=3$, $q\ge3$ and $hq\le8$ force $h=2,q=4$ by the displayed bounds. For $d=1$, the second-only stacks in item 2 separate low and high private matrices, so $q\ge2$, $h=2$ and $q=2$.
* If $m=k$ and $n>k$, the same second-only stacks force $q\ge2$, hence $q=2$ by $rh\ge2p$. All highs use one private matrix, hence $r\ge p-1$ by their distinct second targets. As $p\ge4$, $h\le2p/(p-1)<3$. Thus $h=2,r=p$.
* If $m=n=k$, then $p\ge4$. For $p\ge8$, $h\le8p/(3p-2)<3$. For $p=4$, $h\le3$ and $h=3$ would require $rq=10$ with both $r,q\ge3$, impossible. Thus $h=2$, forcing $r=p,q=4$.

In each case all $rh=2p$ first cells are occupied, exactly one per distinct first target. Thus every first target uses the same matrix and first word over its different second modes.

### Forcing the assignment

No row can contain a low first target and a high first target. This was already forced for $m>k$. In general, $2(d+1)$ private pairs must serve the $2d$ different high types and both lows. There is exactly one pair per type, so each first word occurs with a high second target for at least $(d+1)-2=d-1$ indices of $W$. Suppose a row containing a low with word $v$ also serves a high first target. The high target needs $d$ different $W$ indices on this row. For $d=3$ these include some $W$ for which $(v,W)$ occurs on a high elsewhere since $d+(d-1)>d+1$. For $d=1$ the high $W$ is unique and both high types use it with different first words. The overlap holds then as well.

The low first prediction and that row's high second prediction now form $U[W,v]$. Stack it with the high prediction using $(v,W)$ elsewhere. Their rank is at most $k$, contradicting item 3. The two lows therefore occupy one row together.

Each entirely high row serves two first targets from the same group. For $d=1$ both use the unique high private matrix, so two different second targets would be impossible. For $d=3$, two distinct groups would require six second words. In particular, on at least one row the high first targets form one of the independent pairs in item 1.

If $L=0$, both first words must therefore be independent. On the low row $U$ maps them to dependent vectors, so has rank less than $k$. Both low second predictions incur squared error at least $2\delta^2$, contradicting (1). A stochastic encoder with zero first error can be replaced for this exclusion by choosing a least-cost used second prediction on each draw. This proves the budget table.

## What bounding the entries buys

For a fixed member of the family impose $[-A,A]$ on every book entry. There is a minimum at any feasible budget by compactness. Uniformly over $0\le B<B_*$ as $A$ grows, the minimum is
$$
     \Theta\!\left(\frac{(2\delta-\sqrt{NB})^2}{N A^4}\right).
$$
Constants can depend on the source. At and above $B_*$ the minimum is eventually zero. A [specific four-draw example](rectangular-rate.md) gives the leading constant as well.

Write $\rho=\delta-\sqrt{NB}/2$, $\eta=8\rho/A^2$, $\sigma=7/5$. Replace the low words by
$$
 U_0=[g-\sigma\eta c,\eta c,Z],\qquad
 W_0=\begin{bmatrix}
    t^\top\\ \sigma t^\top+(\rho/\eta)w^\top\\ J
 \end{bmatrix}.
$$
This gives $D_2=B$, $D_1=2\eta^2/(5N)$. Multiply all matrix words by $A/4$ and both private books by $4/A$. All entries fit for $A\ge16$, since the growing part has magnitude at most $A^2/8$ before the change.

For the converse there is a source-dependent constant $K$ such that any deterministic assignment at $A\ge1$ satisfies
$$
                         2\delta\le\sqrt{E'}+K A^2\sqrt L. \tag{2}
$$
Outside (1) this follows with $K=1$. Under (1) the high row found above has predicted first pair of smallest singular value at least $\mu-2\delta$. Let $V$ collect the two first words in low order. The norm of any shared word is at most $\sqrt{mk}A$, so the smaller singular value of $V$ is at least $(\mu-2\delta)/(\sqrt{mk}A)$. The low row sends $V(-2,1)^\top$ to a vector of norm at most $\sqrt{5L}$. Hence its matrix $U_0$ is within operator norm $O(A\sqrt L)$ of a matrix of rank below $k$, by zeroing the action on this one unit vector. Each $W$ has Frobenius norm at most $\sqrt{kn}A$. Each of the two low second predictions is therefore within Frobenius norm $O(A^2\sqrt L)$ of rank below $k$. The two true low products have distance at least $\sqrt2\delta$ each from this rank class. Applying the triangle inequality to their stacked residuals proves (2). For stochastic encoding take expectations over deterministic assignments and use concavity of the square root. This proves the lower bound without estimating conditional probabilities for vanishing budget gaps.

## A sharper storage count for the one-column shortage

Suppose $m>k$ and $n=k$, so $d=3$. At the displayed law, allowing any positive integer alphabet sizes, the **minimum Cartesian capacity** for exact zero is
$$
       \min\{12p,10(p+1)\}\quad\text{joint},\qquad
       12p\quad\text{separate}.
$$
Capacity $8p$ is necessary and sufficient to **approach** zero because the low and high column spaces force $r\ge p$ and the eight private types require $hq\ge8$ for sufficiently small errors. The latter two requirements still hold at exact zero without the original rate bound.

The three-first-word code gives $12p$. Alternatively use one extra matrix and one extra second word. Use $H_i,f_j,\lambda R$ as before on highs. For each low choose an invertible $k\times k$ matrix $W_j$ sending $S_\delta^\dagger F_j$ to $f_j$ where the dagger denotes a left inverse on the column space. The vectors are nonzero. Then take $U_j=S_\delta W_j^{-1}$. This uses $(p+1,2,5)$. The two low matrix inputs are identical, so their different indices require joint access.

Conversely a code of capacity below $12p$ has $p\le r<3p/2$. Some high group must use only one matrix word. Otherwise the distinct column spaces would require at least $2(p-1)+1\ge3p/2$ shared words. On that group $h\ge2$ and $q\ge3$. The three private matrices are fixed multiples $W,3W,5W$ of a common invertible matrix by left inversion. They occur with both of that group's first words. None of the six resulting pairs can occur on a low.

* If $h=2$ then $q\in\{4,5\}$. A common low shared matrix is impossible because it must be injective and the two first words are independent. A common low $W$ is impossible because it would fix $U$ by right inversion. The lows need two further private matrices and two separate shared matrices. Thus $q=5$ and $r\ge p+1$. Separate encoding cannot use this option, including with independent shared coins, since simultaneous zero allows deterministic realization.
* If $h\ge3$ then $h=q=3$. The lows both use the remaining first word. For $\lambda W$ the first coefficient at that word is $W^{-1}v/\lambda$. The two exact low coefficients must differ by a factor of two. No ratio of $1,3,5$ equals two.

This proves the counts. In particular $p=8$ gives joint capacity 90 and separate capacity 96. They round to the same integer total bit count when packed. Separate rounding of $(p+1,2,5)$ takes $b+2$ bits even here. The $(p,3,4)$ option needs $b+1$ in either convention.

## Checking and accounting

See the [exact-arithmetic fixtures](check_shape_rate.py) and [recorded output](check_shape_rate.txt). Run `python3.11 -B check_shape_rate.py` in this directory. The examples check the rank conditions, the choice of $\delta$, local inputs, splits, anchors and errors. The universal arguments are the proofs above. The finite recipe can use one nonsingular minor of the prescribed rank $j$ in each matrix $M$. Its absolute determinant divided by $\max(1,\|M\|_F)^{j-1}$ lower-bounds the $j$th singular value since compression by row and column selection cannot increase any singular value. Another rational upper bound on $\|M\|_F$ suffices.

The recipe has $O(N^2)$ checks on matrices with at most $2m$ rows and $2n+2$ columns, each polynomial in the dimensions by elimination. Constructing and checking the products is linear in the number of draws at fixed dimensions. The initial books contain $pmk+2k+(d+1)kn$ real entries, ignoring implicit structure. Real arithmetic bounds exclude bit complexity, including the possible cost of very small $\delta$. There is no inference timing or prevalence claim for these designed laws. The result does not determine general nonzero optima, widths below the second product rank, or the sharp threshold for two multicolumn products.
