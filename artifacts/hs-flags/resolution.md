# How many tests must share a hidden point?

When can several measurements of each coefficient still be answered without reading the supplied table? The [short lists](slices.md) and [sparse correction](lift.md) suggest studying this as a function of the length loss allowed to the witness. Here are matching orders on the **same coefficient encoding**. It applies to any feasible moving slice, including the ones in the sufficient condition for HS.

Use $W_N=(100\ln(4N))^c$ with $c\ge1$ fixed, $2N$ the supplied width, and $T$ as in [the lift](lift.md#interface-to-the-prior-proof), of order $\sqrt{W_N}$. Allow $\lfloor N^{1-\epsilon}\rfloor$ arbitrary errors per call, including $\lfloor N^{3/4}\rfloor$ for $\epsilon=1/4$. The following statements hold at sufficiently large widths.

* For a **fixed list** of up to $c_0 T$ affine tests per scalar, there is a deterministic near-linear answer requiring **no private reads**. It works without knowing a single feasible point. The constant $c_0>0$ depends only on $c$.
* With at most $CT$ tests per scalar, a particular public list suffices for every refinement step in the HS implication. It uses multiple gains at one threshold. On a family with an arbitrary private table these calls are equivalent to exact row sums in charged near-linear work. There is no universal response rule without reads at this size.
* If the tests can be chosen in $b$ batches **inside one call** with one witness throughout, the transition between the two regimes occurs at a total number of tests per scalar of order
$$
                        b\big(T^{1/b}-1\big).                       \tag{1}
$$
With unrestricted internal adaptivity this becomes $\Theta(\log T)$. The original flag problem has $b=1$. The interactive comparison uses a new interface.

The cost here counts different affine tests per scalar. A test may have many copies. This differs from both [adaptive batches of matrix entries](rounds.md) and [separate noisy batches on fixed row sums](intervals.md). A new call can use a completely different witness. Combining the answers of disjoint short lists as though there were one witness would be incorrect.

## Common layout

Take a dyadic base width $n$, $\ell=\lceil\ln(4n)\rceil$, $W_*=(300\ell)^c$, $T=\operatorname{pow2ceil}(16\sqrt{W_*})$. Use the lengths $n_j$ and synthesis
$$
               \Psi(u)=u_0+L B_0 u_1+\cdots+L^p B_0\cdots B_{p-1}u_p
$$
of the [power-saving lift](lift.md#the-sparse-correction-lemma), with $L=16T$. Keep its public construction and promises. For arbitrary starting slices use [the public layout](slices.md#public-layout-and-charge). Thus for a public center $b_0$ and $r>0$ some coefficients $u^*$ boxed by one satisfy
$$
                b_0+r\Psi(u^*)\in\mathcal F ,
 \qquad \mathcal F=\{y\in\mathcal K:z^\top y=h_0\},\quad h_0>0.
$$
The solver gets the wiring and parameters, with raw signs available at unit probe cost.

Replace **every** coefficient by two boxed variables
$$
          u_{j,i}=(p_{j,i}^++p_{j,i}^-)/2 .
$$
Use the average **only inside** the scaled equations
$$
            y=t b_0+r\Psi(u),\qquad
            y\in\mathcal K,\qquad z^\top y=t h_0 .                   \tag{2}
$$
There is no main register or peak constraint on $y$. Each extra item at a scalar $p=p_{j,i}^{\pm}$ is
$$
                    a p+d t,\qquad |a|+|d|\le1,                    \tag{3}
$$
with public dyadic coefficients of $O(\log n)$ bits. Allow polylogarithmically many anchor-only measurements $d t$, $|d|\le1$, with whole length-$n$ copies. An item measuring the average of a pair directly is outside (3). It could remove the extra freedom.

For each level and item put $n/n_j$ copies of each requested measurement in a length-$n$ register, padding absent measurements by zeros. Use fixed budgets and zero padding to keep dimensions independent of answers. Include the scalars themselves, an optional free length-$n$ register and all measurement registers in the count $D_1$ of main registers other than anchors. Set
$$
        P=\lceil128 W_*(1+D_1)\rceil,\qquad S=Pn .
$$
Use $P$ copies of $t\mathbf1_n$. Use the [scaled compiler](slices.md#avoiding-flags-on-intermediate-scales) dividing by the full capacity $2n$ at once per scaling step. It provides eight physical copies per main entry. At $t=1$ take both members equal to $u^*$ on each pair. Every measurement is boxed. The promise holds. Every qualifying witness, even one using all the other registers, satisfies
$$
       Pn/W_*\le \|X\|_2^2\le 12(Pnt^2+D_1 n)+1,
                     \qquad 1/T\le |t|\le1.                         \tag{4}
$$
Here $N=\widetilde O(n)$, $N\ge n$, so $W_N\le W_*$ eventually. Use any dyadic threshold $\tau\le1/(1024T^2)$ of inverse-polylogarithmic size with an $O(\log n)$-bit dyadic description. In particular the original $\tau=R^{-6}$ works.

Each pair adds one independent difference to the earlier dimension. To restore the equations, keep the half-differences, correct the averages just as in the original lift, and restore the measurements from the main variables. The norm of each new local operation and the total gain are polynomial. This preserves the inverse-polynomial gap promise, with dimension known and at least $n$ from the differences alone. This check imposes no box on a correction for the singular gap. The free register can be omitted. Every physical sign still costs at most one original read and near-linear work covers setup. Internal computations after the scaling chains can be kept below threshold and have total squared norm at most one. The chains themselves beyond the main variables have squared norm $O(P+D_1)$, so reporting all those bits clear incurs at most $O((P+D_1)/\tau^2)$ errors.

For a static call use the usual bits on the entire compiled half-block. For an interactive call fix (2), the layout capacities and all parameters first. In a batch specify the next items (3) and anchor items and receive their flags. Require at the end that **one** assignment of the final layout justifies all replies and any remaining flags, with one total error budget. All admissible items keep the promise. A responder need never commit to a particular assignment before the end.

## Short lists can be answered publicly

Choose a fixed dyadic integer $J=32\cdot 2^{\lceil c\rceil}$ and set $t_0=J/T$. Eventually $1\ge 4t_0$ and $t_0\ge1/\sqrt{W_N}$, since $T\le32\sqrt{W_*}$ and $W_*/W_N\le4^c$. Take $t=t_0$. For each pair independently take
$$
               p^\pm=t_0 u^*_{j,i}\pm x,\quad |x|\le1/2 .
$$
The algorithm decides $x$ without knowing $u^*$. This suffices for (2) and the length by the anchor copies alone. Both variables are boxed.

At a question (3) consider the **public** value $\pm a x+d t_0$. The error of using this value is at most $|a|t_0$. The answer comparing its magnitude to $3\tau/2$ therefore works simultaneously for every possible $u^*_{j,i}$ if we avoid intervals of radius $t_0$ about the two roots
$$
                    \pm a x+d t_0=\pm3\tau/2
$$
with the left sign fixed. For $a=0$ just answer exactly. Treat each variable's own flag as one more question. All copies receive the same answer.

Start with the interval $[-1/2,1/2]$ of length one. In a batch of $q_i$ questions on the **pair**, remove these at most $2q_i$ closed intervals and retain a longest component. All public answers in the batch are constant there. Its length obeys
$$
       L_{\rm new}+2t_0\ge (L_{\rm old}+2t_0)/(1+2q_i)
$$
when the right side exceeds $2t_0$, by total removed length. Hence some common choice remains if
$$
                 \prod_{i=1}^b(1+2q_i)<1+1/(2t_0).                 \tag{5}
$$
This includes questions chosen in response to previous answers elsewhere. A tie can be resolved by the leftmost component and the midpoint suffices for any in-batch calculation. All variables' own flags can be handled in the first batch. Clear free, zero and internal positions, and report anchor flags directly. This spends within the error budget by the chain bound. Sorting the endpoints takes near-linear work across the entire system.

For $m$ extra items per scalar in total, $\sum_i q_i\le2(m+1)$, so the product is at most $(1+4(m+1)/b)^b$. Let $\alpha=1/(4J)$. If $4(m+1)\le\alpha b(T^{1/b}-1)$ this is at most $1+\alpha(T-1)$ by convexity, proving (5). This gives the lower side of (1) uniformly since $b(T^{1/b}-1)\ge\ln T$. It assumes only that the slice promise holds. Any number of new calls with that promise can repeat the argument.

## A measurement schedule at the same order of cost

Put $l=\log_2(16T)$, $b'=\min(b,l)$ and
$$
             R_j=2T\,2^{-\lfloor jl/b'\rfloor}\quad (0\le j\le b').
$$
Thus $R_{b'}=1/8$. For **any** common witness write $v=p/t$, with $|v|\le T$. We seek estimates of error at most $1/8$ except on an unknown sparse set.

In the first batch ask for $\tau h t$ for $h=1,2,4,\ldots,2T$. Take majority on a full length-$n$ block at each value. The first set occurs at some $h\ge2$ since the first is forced clear and the last forced set. All these majorities are valid because $N^{1-\epsilon}=o(n)$. The first set and preceding clear imply
$$
                           1<h|t|<4 .
$$
In particular $v\in[-h,h]$.

At stage $j$ use a grid of centers $\lambda$ of spacing $R_j/16$ clipped to $[-h,h]$. At the first stage include the whole interval. At later stages intersect with the interval of radius $R_{j-1}$ about the previous estimate. Include the endpoints. Use
$$
                   \frac{8\tau h}{R_j}(p-\lambda t).                \tag{6}
$$
The sum of absolute coefficients is at most $8\tau(2T)(1+2T)8\le1$. A nearest grid point to a value in the interval is forced clear since the magnitude there is below $8\tau\cdot4/32=\tau$. Any clear answer on an uncorrupted measurement implies $|v-\lambda|<R_j/4$. Keep any clear center, with zero fallback. Estimates stay inside $[-h,h]$ even on errors.

The first batch cannot use the selected $h$ in advance. Include the first-stage grids for **all** dyadic $h>R_1$ in the calibration list. At any stage with $h\le R_j$ use zero instead of a grid. The first list length across choices is $O(\sum_{h>R_1}h/R_1)=O(R_0/R_1)$. Each later stage costs $O(R_{j-1}/R_j)$ items per scalar. Centers, including clipped endpoints, are dyadic on the current mesh since $R_j<h$ when using a grid. Thus the total is $O(b'2^{l/b'})=O(b(T^{1/b}-1))$. For $b\le l$ use $2^{l/b}\le16T^{1/b}$ and $T^{1/b}$ bounded away from one for large $T$. For larger $b$ use $l=O(\ln T)$. All exponents and indices fit the original short descriptions. In a static call this is just one fixed menu with calibration read afterwards.

Take a majority for each item as in [the lift](lift.md#a-changing-witness-at-a-shrinking-radius). If **either** member of a pair has a forced majority reversed at any item, charge at least $n/(2n_j)$ bit errors at that level, here indexing the synthesis levels by $j$. For all other pairs each stage succeeds by induction, regardless of the gray answers. Average the two final estimates and clamp to $[-T,T]$. This estimates $u_{j,i}/t$ to within $1/8$ on the good pairs and $2T$ on the rest. The estimates lie on a fixed dyadic mesh with denominator at most 256. The same $h_j$ bound and empty last bad set as in the lift apply, as every bad pair pays separately.

Let $\widehat u$ be the resulting coefficient vector. The [same sparse correction](lift.md#the-sparse-correction-lemma) yields
$$
       \Psi(u/t-\widehat u)\in\tfrac12\mathcal B,\qquad
                     \mathcal B=\Psi\big(\prod_j[-1,1]^{n_j}\big).
$$
Indeed the three terms per level now cost at most $1/8+1/16+1/8$. Update $b_0\gets b_0+r\Psi(\widehat u)$ and $r\gets r/2$. The original promise survives by the point $y/t$ in (2). The layout, length, final loss, precision, gap and total near-linear charge are unchanged up to logarithmic factors. This replaces every refinement call, including on the [scored instances](slices.md#a-full-grid-obstruction-inside-the-scored-construction). It does **not** replace the first call finding a signed subtotal.

### Where the two sides meet

Use the [four-block family](slices.md#full-grids-with-tangent-leverage-one-quarter) with $n=4d$ and
$$
  \mathcal F=\{(g,g,g,g)+(\mathbf1,-\mathbf1,A\mathbf1/d,-A\mathbf1/d)/2:g\in\mathbb R^d\}.
$$
The initial promise holds at center zero and radius one for every private table $A$. Run the schedule, updating until $2drG<1/2$, where $G=\sum_{j=0}^p L^j$. Then round $d(b_{0,3}-b_{0,4})$ to recover every raw sum. This requires no other access to $A$. Conversely if exact sums are cheap, the [weighted averaging solver](slices.md#from-exact-sums-to-every-promised-moving-call) constructs feasible main data at $t=1/2$ even given an external promised center. Set the two copies of a coefficient equal and answer every test of them, with the same data throughout an interactive call. This proves the charged equivalence. The solver can use the publicly known occurrence of $A$ in the compiled table.

For example Walsh and Walsh with a negated constant row have sums differing by $2d$ there. A procedure using no private observations on **all** the larger menus of this experiment would return identical centers on both tables. Starting from the same public initial promise, each update is valid on both by induction. The final rounding contradicts the two answers. This needs only that the responder work universally on the histories it produces.

For a small scalar illustration at $T=16$, take $t=-1/8$, $p=3/8$ and calibration breaking all gray ties toward clear. The first set is at $h=16$. With one batch the center $-3$ is forced clear in (6). The two signs did not require separate orientation. If instead $t=1/32$ and $|u^*|\le1$, choosing $x=1/4$ makes both $p^\pm$ visibly separated from zero even though their average can be zero. This last example illustrates the masking calculation separately from (4).

Run `python3 -B artifacts/hs-flags/resolution_check.py`. For 5,964 scalar cases with $T=4,16,64$, this tracks every uncorrupted clear choice on the calibrated grids at the sampled inputs, including all possible initial calibration outcomes. Up to seven different final estimates remained on this sample, all accurate. A separate boundary check at $T=8,t=17/32,p=1/32,h=2,b=1$ gives eight possible clear centers $4/128,\ldots,11/128$, all within $15/544$. In a separate check with $t_0=1/256$, 17 adaptive three-batch histories satisfied (5). The retained answers worked for each of 33 possible coefficient values tested per history. This is a check of the scalar geometry only.
