# Testing every short linear combination without knowing its rows

The [two-output obstruction](erasure.md) uses a nearly cancelling difference of two physical tests at **different** rows. Each test separately has ordinary size. Their difference has very small norm and points almost along the proposed direction. Clipping the two outputs can therefore cost a macroscopic part of the direction. We can exclude this mechanism for **every fixed number of tests**, including combinations with arbitrarily small nonzero norm. We use a few extra bank vectors constructed without seeing the table. A common set of extra vectors handles all choices of the physical rows.

## A public preprocessing theorem

Let the live set have size $k$ and let $A$ have $d$ rows of arbitrary signs there. For a list $f_1,\ldots,f_m$ of public real vectors of length $k$ consider the tests
$$
                   A[i,:]\odot f_j .
$$
Allow also unmodulated vectors on the list as tests, using a formal all-positive row. Include all $k$ coordinate tests. Fix a positive integer $r$. Let $0<\xi<1/2$. There is a deterministic construction of at most
$$
            (1+m)^r \operatorname{poly}_r(1/\xi,\log(2k))
$$
extra bank vectors of peak at most $1/\sqrt k$ and hence norm at most one. The work in the [charged model](../kh-sprint-2026-12-19/h1/scan.md#statement) is bounded by $k$ times an expression of this order, including construction of all the vectors. One needs no entries of $A$. Denote this bank by $\mathcal G$ and put
$$
     B(v)=\max_{g\in\mathcal G,\ i}
                  |\langle v,A[i,:]\odot g\rangle|,
$$
including the formal row. For any $v\in\mathbb R^k$, and the span $U$ of **any** at most $r$ original tests,
$$
 \|\operatorname{proj}_U v\|_2
       \le C_r\left(\xi^{-1/2}B(v)
                 +\max_{|D|\le 3\xi k+r}\|v_D\|_2\right).          \tag{1}
$$
The constant depends only on $r$. Extra tests can be repeated or identical, and an empty bank maximum is zero. The same estimate controls the minimum Euclidean change to make **all those original tests zero together**. There is no conclusion yet about the effect of this change on the other tests.

## Freezing the choices of sign patterns

Take each tuple of $1\le h\le r$ bank vectors, allowing repetitions. Relabel it $f_1,\ldots,f_h$ locally. At position $j$ let $D_j$ be diagonal with entries $f_i(j)$. In a bounded parameter box $[-1,1]^h\times[0,1]$, on variables $(c,t)$, consider the hyperplanes
$$
                             \sigma^\top D_j c=t,
              \qquad \sigma\in\{\pm1\}^h,\quad 1\le j\le k .        \tag{2}
$$
We can cover the box by a list of closed simplices of full dimension such that on **each** simplex at most $\xi k$ positions have an associated hyperplane taking strict opposite sides at two vertices. The number of simplices is polynomial in $1/\xi,\log(2k)$ for fixed $r$. A deterministic construction with the stated cost is given below.

For a simplex discard all such crossing positions. At a retained $j$ take
$$
             S_j=\{\sigma:\ |\sigma^\top D_j c|\le t
                              \text{ on the entire simplex}\},
$$
testing only at the vertices. Let $P_j$ be the orthogonal projection onto the span of $S_j$ in $\mathbb R^h$, or zero for the empty set and on discarded positions. Each position has its own $P_j$. For each $i\le h$ form the $k$ by $h$ matrix $C$ with
$
                     Cc=((P_j D_j c)_i)_{j=1}^k .
$
Greedily take a row of largest residual norm $\Delta_l$ after orthogonal projection off the preceding pivots. If that norm is zero, stop. Let $u_l$ be the unit residual. Include $C u_l/(\sqrt k\,\Delta_l)$ in $\mathcal G$. Each has peak at most $1/\sqrt k$. There are at most $h$ pivots. The computation costs $O_r(k)$ per simplex in exact real arithmetic.

For any $c$ let $d_l=\langle c,u_l\rangle$. The equation at the pivot row has coefficients bounded by $\Delta_j$ on earlier $d_j$, coefficient $\Delta_l$ on $d_l$, and zero on later ones. Thus $\Delta_l|d_l|\le\|Cc\|_\infty+\sum_{j<l}\Delta_j|d_j|$. The $u_l$ span the row space. Consequently $Cc$ is a combination of these auxiliary vectors with sum of absolute coefficients at most $(2^h-1)\sqrt k\|Cc\|_\infty$. No bound on the conditioning of the pivots or on $c$ is used.

### Effect on a unit vector in the span

Write such a vector $w$ as the sum of at most $r$ tests with real coefficients. Let $I$ be the at most $r$ positions of any coordinate tests. Elsewhere $w_j=\sigma_j^\top D_j c$ for the actual signs of the chosen rows. With only coordinate tests the second term of (1) suffices. Otherwise take the tuple of non-coordinate tests. Put $t=2/\sqrt{\max(1,\xi k)}$. Scale $(c,t)$ by a positive common factor into the parameter box and take any covering simplex there. The comparisons can be unscaled since the equations are homogeneous.

For every $j$ put $a_j=P_j D_j c$. Then $\|a_j\|\le C'_r t$. Indeed a basis of sign vectors from $S_j$ gives inner products with $a_j$ of magnitude at most $t$. The inverse on their span has bounded norm because there are only finitely many such bases in fixed dimension. On a retained position off $I$ with $|w_j|<t$ the actual sign is in $S_j$. Both inequalities are strict at the chosen point and neither bounding hyperplane crosses. Therefore $w'_j=\sigma_j^\top a_j$ equals $w_j$ there.

The possible disagreements are on a set $D$ of size at most $r+\xi k+1/t^2$, and for $\xi k<1$ there are no positions with $|w_j|\ge t$. Thus $|D|\le r+2\xi k$ and $\|w'_D\|_2\le \sqrt h C'_r t\sqrt{|D|}=O_r(1)$. It follows that $|\langle v,w-w'\rangle|\le O_r(1)\|v_D\|_2$. Each of the $h$ vectors with entries $(a_j)_i$ has norm at most $C'_r t\sqrt k=O_r(1/\sqrt\xi)$. Its peak is at most $C'_r t$, so the pivot expansion costs $O_r(1/\sqrt\xi)$ in absolute coefficients. Restore the selected signs to get $|\langle v,w'\rangle|\le O_r(1)B(v)/\sqrt\xi$. Taking the supremum over unit $w$ proves (1).

## Building the cover in the claimed time

Put $D_0=h+1$ and $N=k2^h$. A range of the hyperplanes (2) consists of those **strictly separating two parameter points**. Pad to the next power of two $N'$ by dummy planes missing the box. Retain a small multiset approximating the **padded** fraction in every such range to error
$$
                 \varepsilon=\xi/(4\cdot 2^h(D_0+1)^2).
$$
Keep the dummies through sampling. They contribute zero and can be ignored in the final arrangement. A missed range has size at most $N'\varepsilon\le2N\varepsilon$.

Here are elementary construction details. On a list of $s$ planes one can enumerate all sign patterns on the box, including zero signs, and all induced ranges in $\operatorname{poly}_{r}(s+2)$ arithmetic operations. For strict regions insert the planes in order and try each side of each surviving region, testing feasibility by eliminating one variable at a time. Pair lower and upper bounds, marking a resulting inequality strict if either parent is strict, and retain conditions independent of the variable. Each elimination at most squares the number of bounds up to a constant. The number of open regions is polynomial since inserting one plane splits at most the number of regions of the preceding arrangement restricted to the plane, giving the usual binomial recurrence by dimension. For non-strict patterns also enumerate the intersections of up to $D_0$ independent boundary equations among the planes and box facets, mark implied equalities there and run the strict construction in that affine space. Every pattern is covered by choosing a basis of its tight equations. Take all pairs of patterns and keep indices with opposite nonzero signs. Repeated and identically constant restrictions cause no difficulty.

Build a balanced binary tree over the padded list. Pass lists of length at most $s_0$ unchanged, with $s_0$ a power of two. On merging two lists of size $s_0$ take one member of each consecutive pair. For a range $F$ the new fraction minus the old one equals
$$
        \frac1{2s_0}\sum_{a=1}^{s_0}\epsilon_a
                         (1_F(i_{2a-1})-1_F(i_{2a})).
$$
Set $u=\varepsilon/(1+\lceil\log_2 N\rceil)$. As in the [paired choice](bias.md#passing-the-saved-tests), choose each sign minimizing the sum over all induced ranges and both signs of the exponential of $\pm u$ times the running sum before division. With $R$ induced ranges the final sum of exponentials is at most $2R\exp(s_0u^2/2)$ by averaging the two choices one step at a time. Therefore an error at most $u$ is possible on every range whenever $\ln(2R)<s_0u^2$. Choose $s_0$ polynomial in $1/u$ using the polynomial bound on $R$, or double and try again if necessary. Every level adds at most $u$ error, since the two child populations have equal original sizes. The work is at most $k\operatorname{poly}_r(1/\xi,\log(2k))$.

Form the closures of the full-dimensional cells of the retained arrangement in the box, computing vertices by intersections of $D_0$ independent boundaries. Take **all** full-dimensional simplices on vertices of each such cell. They cover the box. Indeed the cells are bounded, each point of a cell is a convex combination of its vertices by successively extending a line to the boundary, and one can remove affine dependences and then extend to an affine basis. No retained hyperplane strictly separates two vertices of one such simplex. At most $2N\varepsilon$ original planes therefore do so per vertex pair. A union bound over the pairs proves the required discard guarantee. All enumerations after sampling have size polynomial in $1/\xi,\log(2k)$ for fixed $r$.

## Use on a scored trial

Here is a consequence for the [changing-point construction](moments.md). Assume its inverse-log flag hypothesis, including the products it pays for. Fix any constants $0<\gamma\le1$, $B>0$ and positive integer $r$. For sufficiently large dyadic $d$ suppose $k\ge d^\gamma$ after the two [screens](../hs-cube/equations.md#data-for-a-trial), with $m$ at most a fixed power of $\log(2d)$. One can obtain its **unscaled** long scored direction $v$ with the additional guarantee
$$
      \|\operatorname{proj}_U v\|_2\le \sqrt k/(\ln(4d))^B          \tag{3}
$$
simultaneously for every span of at most $r$ of the **rounded components** $A[p,J]\odot V_i$, offsets $U_i$ and coordinate tests. Use $2r$ in the construction to include combinations of $r$ rounded affine tests. For a single component ($r=1$) the proof also permits $m\le d$. Work is $\widetilde O(md)$. The powers in the flag hypothesis and the cost can depend on the fixed constants.

Use the public list of the $2m$ rounded vectors and $\xi=(\ln(4d))^{-4(B+3)}$. Keep the score and the screens unchanged. Append to the linear storage map $T$ of the [dense trial](../hs-actions/dense.md#scored-motion-with-no-wide-output-test) both $A(g\odot v)$ and the single offset $g^\top v$ for each $g\in\mathcal G$, rounding $g$ toward zero on the grid of mesh $d^{-30}$ first. The rounding costs $O(k\log d)$ per vector by bisection. Each added row has norm at most one. Each pair of added maps has squared operator norm at most $d/k+1$ by the peak bound and orthogonality. Thus the enlarged map has squared norm at most $3m'd/k$ with $m'=m+|\mathcal G|=\widetilde O(m)$. Choose the trial width $M=d\,2^{\lceil\log_2(2m')\rceil}$ before choosing any trial parameters. Use the same parallel modulations and one sum per offset, with zero scoring weights on all the extra rows. The proof uses $m'$ polynomially bounded in $d$ and $M\ge2m'd$ for storage and the operator bound. If $m'>d$ the same circuit still works (or read the whole table at this cost). All powers of the register sizes, gap and gains remain fixed. No additional information about $A$ enters the extra bank.

Take a fixed even $p>\max(4,4/\gamma)$. Use the [moment extraction](moments.md#keeping-the-score) with length-loss power $c_0$, and choose $b$ after bounding $n/M$ where $n$ is the compiled side. Write $h=\lfloor M/k\rfloor$. On the actual readout before final division, the bounds from that proof give
$$
 \|v\|^2\ge\theta k/1000,\qquad
 \frac{v^\top L v}{\|v\|^2}\le2\mu-\Delta/2+O(M^{-8}),\qquad
 \|v\|_2=O(\sqrt k).
$$
Here $\theta^{-1}$ is polylogarithmic, $\mu=\nu/2$ and $\Delta\ge\mu$. The $h$ repeated inputs give $\|v\|_p=O(k^{1/p})$ by the triangle inequality since $n^{1/p}/(\ell^b h^{1/p})=O(k^{1/p})$ for sufficiently large fixed $b$. This uses the $M^{-10}$ Euclidean approximation by an exact tuple, on both the repetitions and the readout. The stored outputs give $B(v)=O(1+n^{1/p})$, including an additional error at most $d^{-30}\sqrt k\|v\|$ to undo the rounding of the extra vectors. Hence the first term of (1) is $\widetilde O((md)^{1/p})=o(\sqrt k/(\ln(4d))^B)$. The second is $O(\sqrt k\,\xi^{1/2-1/p})$ by Hölder. This proves (3). We apply the span statement to the original **rounded** tests. Small rounding errors on individual rows need not preserve their spans.

### Two examples and a stopping rule

For $f_1=1+\epsilon D$, $f_2=1-\epsilon D$ with $D$ a nonconstant sign word and $0<\epsilon<1$, the coefficient pair $(1,-1)$ gives $2\epsilon D$. Choose $2\epsilon<t<2$. On a cell retaining these strict choices, $S_j$ consists of $\pm(1,1)$ and the projected pair is $(\epsilon D_j,\epsilon D_j)$. The pivots represent the difference at its own scale. Modulating by the **same** actual row preserves the cancellation. A known sign tag on the second vector can be absorbed by changing its local sign pattern even when the two actual row labels differ.

In the [two erasure examples](erasure.md) the normalized half-difference of a pair, or normalized sum of the $1/\rho$ coset rows, is $\phi_j/\|\phi_j\|$. Its response on the bad direction is $\sqrt d/8$ or $\sqrt{\rho d}/8$. Thus (3) excludes **all** those starts at once, with no knowledge of the labels, for fixed $\rho$ and sufficiently large $r$.

Here is a direct algorithmic alternative when $\|L\|$ is at most a fixed power of $\ln(4d)$, including at the initial state. Choose $B$ sufficiently large compared with this power and the fixed bounds for $1/\theta,1/\nu$. These latter powers depend on the length loss, not on the number of added logarithmic factors in $M$. Start with an empty span $U$ and repeatedly test
$$
                         v'=v-\operatorname{proj}_U v .
$$
Compute all original component responses and coordinates to absolute error at most $d^{-10}$ using the paid products. For instance, round $v'$ to mesh $d^{-20}$ first and clear the denominators with the rounded $V_i$. A selected row can be read in full. Compute each projection from the **original** $v$ by exact-real orthogonalization, which costs $O_r(k)$ including comparisons with zero. If a measured magnitude exceeds two, adjoin that test. It lies outside $U$. Stop on finding a violation after $r$ additions, or earlier if every test passes.

Throughout these checks $\|v'-v\|\le\sqrt k/(\ln(4d))^B$ by (3). Hence the length still has at least half its original lower bound in norm, and the quotient changes by at most $4\|L\|\|v'-v\|/\|v\|=o(\mu)$ by normalizing the two directions. On success each original rounded component has magnitude at most three. Divide by 16, restore the grid margins, and use $k_0/k\le2$ as in the dense extraction. This gives a scored motion of squared length $\Omega(\theta k_0)$ with both exact caps. Otherwise the output is $r+1$ linearly independent original rounded components or coordinate tests, each of whose normalized Gram–Schmidt residuals has absolute response greater than one on $v$. Indeed the unnormalized residual has norm at most one and its response is the tested response on $v'$.

This alternative does not bound how many independent violations occur. The construction is too expensive for growing $r$, the score perturbation argument has no such guarantee at large operator norm, and acquisition of the flags is open. Excluding the two examples is progress on local correction only.
