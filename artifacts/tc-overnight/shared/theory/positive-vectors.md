# Positive vector targets can have an unattained zero infimum

Even with **one bit in each field**, four equally likely draws suffice. Each source entry is strictly positive. Every shared source matrix is nonsingular and the two output vectors on every draw are linearly independent. A sequence of codes with strictly positive entries achieves **zero second error** and first error tending to zero. At that budget even a joint stochastic encoder with arbitrary real decoder entries cannot achieve zero first error.

Here is the one-bit example, with columns denoting the two products.

| Draw | First output | Second output |
| --- | --- | --- |
| $L_1$ | $(1,1)$ | $(2,4)$ |
| $L_2$ | $(2,2)$ | $(2,4)$ |
| $H_1$ | $(4,7)$ | $(3,6)$ |
| $H_2$ | $(11,20)$ | $(3,6)$ |

The first outputs on $L_1,L_2$ lie on a line. If one weight word handles both, their two private words must be independent to give the $H$ outputs elsewhere. The weight word therefore maps the entire plane into that line, missing the transverse component of the second output. A weight matrix close to singular and a large private word avoid this cost in the limit. The proof below also rules out escaping by **reassigning the draws**.

| Encoder | First infimum for every $B\ge0$ | Budgets where attained |
| --- | ---: | --- |
| Separate, including shared coins at the encoders | $0$ | $B\ge1$ |
| Joint, including stochastic | $0$ | $B\ge1565/7252$ |

Below the respective cutoff, with every real book entry capped in absolute value at $A$, the optimal first loss times $A^4$ tends to $9(1-\sqrt B)^2/10$. At the cutoff exact first output is possible for all sufficiently large caps.

## Contract

Use the [shared-word model](source-rank.md) with $m=k=2$ and $n_1=n_2=1$. A finite source gives $X,Y_1,Y_2$ with $X$ a square matrix and $Y_t$ columns. The targets are $C_t=XY_t$. A code sends three indices selecting a matrix $U_i$ and two vectors $v_j,w_l$ from fixed real books of sizes $p,h,q$. The receiver returns $U_i v_j,U_i w_l$. Charge the sum of the three rounded-up binary logarithms per draw. Books are public, with free precision. There is no sample-dependent transform, clipping, other side information, decoder randomness or remapping.

Let $D_t$ be mean squared Euclidean error. Minimize $D_1$ subject to $D_2\le B$. Local encoders see their respective inputs only and may use private coins or common coins independent of the inputs. Joint encoders see all inputs. In either class deterministic maps are allowed. All assertions about optimal constants use unrestricted real entries subject only to the indicated cap.

## A law for every $p,h,q\ge2$

Put $g=(1,1)^\top$, $z=(1,2)^\top$, $e_1=(1,0)^\top$, $e_2=(0,1)^\top$, and $c=z-3g/2=(-1,1)^\top/2$. The small rational shifts below separate the high draws. Write $L=10h^2$ and choose
$$
 a_j=1+(j-1)/L,\quad b_j=(1+a_j)/2\quad(1\le j<h),
 \qquad a_h=2,\quad b_h=3,
$$
$$
 t_1=0,\qquad t_i=\frac{1+i/(100pL)}{10^5 L^3}\quad(2\le i<p),
 \qquad \mathcal L=\{1+l/(q-1):1\le l<q\}.
$$
Write $f_j=(a_j,b_j)^\top$, $S_0=[g\ z]$, $S_i=[g+t_i e_1\ \ 3z]$ for $1\le i<p$. Put
$$
 E=\begin{pmatrix}1&1/20\\1/20&1\end{pmatrix}.
$$
There are $N=h(p+q-2)$ equiprobable draws. In the table take every $1\le j\le h$, $\ell\in\mathcal L$ for low draws and $1\le i<p$ for high draws.

| Draw | $X$ | $Y_1$ | $Y_2$ | $C_1$ | $C_2$ |
| --- | --- | --- | --- | --- | --- |
| Low | $S_0 E^{-1}$ | $E a_j e_1$ | $E\ell e_2$ | $a_j g$ | $\ell z$ |
| High | $S_i E^{-1}$ | $E f_j$ | $E e_2$ | $S_i f_j$ | $3z$ |

Every source entry lies in $[1/20,7]$ and every target entry in $[1,20]$. Direct multiplication gives $\det X\ge1$ and $\det[C_1\ C_2]\ge1$, so the latter matrix has smallest singular value at least $1/40$ uniformly in the rates. Dividing the sources and books by seven scales the losses by $7^{-4}$ and puts the sources in the unit cube.

In coordinates on the basis $g,z$, the low first labels are $(a_j,0)$ and the high labels are
$$
 ((1+2t_i)a_j,\ 3b_j-t_i a_j).
$$
The second coordinates of these high labels are positive and pairwise distinct. So are the high slopes. Indeed at zero shift consecutive lower $b_j$ differ by $1/(2L)$ and the lower ratios $b_j/a_j$ differ by at least $1/(8L)$. The last $b_h$ and ratio are separated further. A shift changes a second coordinate by at most $2t_i$ and a slope by at most $10t_i$, with $t_i<1/(100L)$. For fixed $j$ each decreases strictly in $t_i$. Thus the first targets have exactly $ph$ distinct labels.

## The budget law

Set $s=\langle a,b\rangle/\|a\|^2$, $r=b-sa$, and
$$
 \Phi(\theta)=\frac{h}{2N}\sum_{\ell\in\mathcal L}(\ell-\theta)_+^2,\qquad
 \theta_B=\min\{\theta\ge0:\Phi(\theta)\le B\},\qquad B_0=\Phi(0).
$$
Negative budgets are infeasible. For every $B\ge0$ the uncapped infimum is zero. It is attained exactly for $B$ at or above the following cutoff.

| Class | Cutoff |
| --- | --- |
| Local | $B_0$ |
| Joint with $h\ge3$ | $B_0$ |
| Joint with $h=2$ | $\min(B_0,B_{\rm mix})$ |

Here $B_{\rm mix}>0$ is the finite least-squares calculation below for $h=2$. In particular a full first-private field of at least two bits gives the same cutoff in both classes on this law.

Let $F_A(B)$ be the minimum under the entry cap, taking $+\infty$ if infeasible. Compactness gives existence whenever feasible. The joint kernels form a product of simplices. Local rules with common coins are the convex hull of the finitely many deterministic local tables since all random choices can be drawn in advance. For every fixed $B$ below the respective cutoff with $B\ge0$,
$$
 \boxed{\displaystyle
 \lim_{A\to\infty} A^4 F_A(B)=\frac{9(q-1)}{2N}\,\|r\|^2\theta_B^2.} \tag{1}
$$
Above or at the cutoff $F_A(B)$ is eventually zero. The coefficient is positive below it because $a,b$ are independent and $\theta_B>0$. The same limit holds along nonnegative budgets converging to any $B$ strictly below the cutoff by monotonicity and continuity of the coefficient. This includes budgets tending to zero.

## Two approaching codes

All constructions are local here. Send the weight index given by $X$, the same $j$ on both types of first input, and the second index specified by $\ell$ or by the high input. Use preliminary matrices $Q_i=S_i$ for $i>0$ and preliminary vectors $v_j=f_j$, $w_{\rm high}=e_2$. Given an invertible $D$, the actual books are $Q_i D,D^{-1}v_j,D^{-1}w_l$.

**Strictly positive books.** For $A\ge16$ take
$$
 \epsilon=12/A^2,\quad Q_0=[g\ \epsilon z],\quad
 w_\ell=(\ell/\epsilon)e_2,\quad
 D=\frac A6\begin{pmatrix}1&-\epsilon/2\\0&1\end{pmatrix}.
$$
Every actual entry is strictly positive and at most $A$. For instance the new low second matrix column is $(A/6)\epsilon(z-g/2)$, and the largest private second coordinate is $12/(A\epsilon)=A$. The decoded matrices are nonsingular. Both high outputs and every second output are exact. The first loss is $5(q-1)\epsilon^2\|b\|^2/N$. Thus the approaching sequence itself needs no zero entries.

**Sharp constant for real books.** Put $\theta=\theta_B$, $\lambda=3\theta/(A-4)^2$ and take
$$
 Q_0=[g-\lambda s c\ \ \lambda c],\qquad
 w_\ell=(3\ell/2,\ 3s\ell/2+\min(\ell,\theta)/\lambda)^\top,
 \qquad D=\begin{pmatrix}1&-1\\(A-4)/6&(A-4)/6\end{pmatrix}.
$$
Take the quotient to be zero when $\theta=0$. For $A\ge16$ these books fit. Indeed $1/2<s\le3/2$ and $D^{-1}(x,y)^\top$ has entries $3y/(A-4)\pm x/2$. The divergent term costs at most $A-4$ in each, and the remaining private entries cost at most $3/2+(27/2)/(A-4)$. The high matrix entries are bounded by $\max(1+t_i+(A-4)/2,1+A-4)$, the low ones by $1+\lambda(s+(A-4)/6)/2$.

The first low error vector is $\lambda r_j c$. The low second prediction is $3\ell g/2+\min(\ell,\theta)c$. Thus $D_2=\Phi(\theta)$ and
$$
 D_1=\frac{9(q-1)\|r\|^2\theta^2}{2N(A-4)^4}.
$$
This gives (1) from above, and zero first loss at $B\ge B_0$.

## What changing assignments can do

Along any sequence with $D_1\to0$, each first label must have a prediction within $o(1)$. The $ph$ distinct labels exhaust the $p$ by $h$ table of predictions. Each label has a unique close cell eventually, and in each draw that cell is used with probability $1-o(1)$ by the fixed positive separation. Pass to a subsequence with a fixed assignment of labels to cells. For second loss at bounded budget we may take a nearest second word at each draw's designated row. Its predictions are bounded, and this deterministic table has second loss at most $D_2/(1-o(1))$. These are lower-bound witnesses. No uniform lower bound on nonzero randomization probabilities is needed.

Call an assignment **pure** if the $h$ low labels occupy a single row. Local encoders necessarily have this form in the limit. Each low draw has the same $X$, hence the same marginal law of the row, which must concentrate at its designated row. For a **mixed** assignment every row contains a high label, and each row matrix of first targets has rank two by the distinct slopes.

Stack the row matrices of a mixed assignment vertically. Its rank must be at most two, since every approximating stack is a product through the same two-dimensional private book. Conversely such a stack factors exactly. Take any two independent columns of a reference row, set their private words to the two unit vectors, and read the corresponding columns in every row as its matrix. The remaining private vectors are determined from the reference row. Each row matrix is invertible. This normalization also holds continuously along any converging sequence of first predictions with that limit. Indeed the selected reference pair is eventually independent, and the selected columns in every limiting row are independent by common rank two and row rank two. The normalized second words used by the nearest choices are bounded by invertibility. Passing to a subsequence gives an exact first code with second loss at most $B$.

Define $B_{\rm mix}$ by taking all such mixed assignments of rank two and all $q^N$ second assignments. For each, solve ordinary least squares in the two coordinates of each used second word. Take the least mean squared loss over these finite choices, or infinity for no choices. This requires at most $(ph)!\,q^N$ cases with polynomial arithmetic per case. At $h=2$ every mixed assignment qualifies. For exact first predictions randomization cannot improve this minimum, by the nearest choice at the forced rows.

**Why the mixed cutoff is positive.** If the low labels are split, at least two rows contain both types. Each of those rows must predict the same set of $q$ second vectors for zero loss, namely $\ell z$ for every $\ell\in\mathcal L$ and $3z$. Thus both rows use all second slots. The invertible map from one row to the other sends this set onto itself and fixes $z$ by the largest multiplier. In the $g,z$ basis the map acts as $(x,y)\mapsto(u x,y+v x)$ with $u>0$ since all first labels have positive $x$. Both rows have minimum slope zero, forcing $v=0$. Thus a high first label in one row maps to a high label with the same second coordinate in the other. All such coordinates are distinct. Repeating a label is impossible.

### Why $h\ge3$ excludes every mixed assignment of rank two

If any row contains two low labels, that pair of slots is collinear in every row by invertibility. Only low labels can do this. The ratio of the two amplitudes would repeat on disjoint ordered pairs. This is impossible. For the lower amplitudes, equality of ratios gives
$(L+i)(L+j)=(L+k)(L+l)$ with offsets between zero and $h-2$. As $L>h^2$, the sums and products of the offsets must agree, fixing the unordered pairs in this cross-product. Ratios involving $a_h=2$ are separated from lower-only ratios and determine their other operand.

Each row containing a low label therefore contains exactly one. Consider the two rows with low amplitudes 1 and 2. Their vectors of second physical coordinates of first targets are independent. If proportional, the minima would force ratio two, impossible for the remaining entries drawn from $4a_j+3$ for $j<h$ and $20$ for $j=h$. These two vectors span the common row space.

At least one of these rows uses a positive shift on a high label, since they use $2(h-1)>h$ high labels between them and only $h$ have zero shift. In that row take first physical coordinate minus second physical coordinate. It is zero at the low slot and $-3b_j+t_i a_j$ at high slots. The vector with the shift terms dropped also belongs to the common row space. To see this, test all three-column minors against the preceding two spanning vectors. The unshifted determinant is a multiple of $1/(2L^3)$ by the denominators. Restoring the shift changes it by at most
$$
 6\cdot20^2\cdot4/(10^5 L^3)<1/(2L^3).
$$
The restored determinant vanishes, so the unshifted one vanishes as well.

The unshifted vector and the shift terms now both belong to the line in that row space vanishing at the low slot. Thus the ratios $t_i a_j/b_j$ must all coincide across its at least two high slots. One is positive. For distinct positive shifts at fixed $j$ the ratios differ. Across different $j$ the larger $b_j/a_j$ divided by the smaller is at least $1+1/(12L)$, whereas positive shifts have ratio at most $1+1/(100L)$. This proves the impossibility.

## Pure assignments and the cap converse

Order the first slots by their low labels. At least one high row has a vector $x$ of second physical coordinates of its first targets satisfying
$$
 \operatorname{dist}(x,\operatorname{span}a)\ \ge\ 6\|r\|. \tag{2}
$$
Indeed the high rows together contain $p-1$ copies of each number $a_j+6b_j$. If a $20$ is in slot $j<h$, using only slots $j,h$ gives distance at least
$(40-20a_j)/\sqrt{4+a_j^2}>7$, since $a_j\le1.1$. Here $\|r\|^2\le\|b-a\|^2\le401/400$. Otherwise each final slot holds $20$. On the lower slots $r_j=1/2+(1/2-s)a_j$ decreases, while $a_j+6b_j$ increases. By rearrangement the sum of inner products with $r$ over all high rows is minimized by the original ordering in every row. Thus some row has $\langle r,x\rangle\ge\langle r,a+6b\rangle=6\|r\|^2$. This proves (2), independently of high-row permutations.

Write $V$ for the two by $h$ first private book, $U_0$ for the low row word and $U_i$ for a high word satisfying (2) in the limit. Write $n=(-1,1)^\top$. Along the sequence,
$$
 a'=g^\top U_0 V/2\to a,\qquad x'=e_2^\top U_i V\to x,\qquad y'=n^\top U_0 V\to0 .
$$
By (2) the first two vectors are eventually independent. They span the row space of $V$, so $y'=\alpha a'+\beta x'$ with $\alpha,\beta\to0$. Cancelling the full-row-rank matrix $V$ gives
$$
 n^\top U_0=\alpha g^\top U_0/2+\beta e_2^\top U_i . \tag{3}
$$
For exact first outputs $\alpha=\beta=0$. Every low second prediction then lies on the line through $g$, costing at least $B_0$ in total. This proves the pure cutoff. Combined with the mixed analysis it proves the unbounded budget law.

Now take cap minimizers below the applicable cutoff as $A\to\infty$. The construction gives $D_1=O(A^{-4})$. On a subsequence realizing the lower limit, the preceding arguments force a pure assignment. Each designated low first cell has $q-1$ draws. Its transverse squared error is at least the square of the corresponding entry of $y'$ divided by two. Hence
$$
 D_1\ \ge\ (1-o(1))\frac{q-1}{2N}\|y'\|^2
 \ \ge\ (1-o(1))\frac{q-1}{2N}\beta^2
       \operatorname{dist}(x',\operatorname{span}a')^2 .
$$
In particular $2A^2|\beta|$ stays bounded. Pass to a limit $\rho$. For a nearest low second word $w$, the vector $U_0w$ stays bounded. The missing prediction in the chosen high row obeys $|e_2^\top U_iw|\le2A^2$ by the entry cap. By (3), $|n^\top U_0 w|\le\rho+o(1)$. Since $n^\top z=1$ and $\|n\|^2=2$, the second budget requires $\Phi(\rho)\le B$. Thus $\rho\ge\theta_B$. Using (2) in the first-loss inequality gives the lower bound in (1).

## Four draws and an extra word

For $p=h=q=2$, $a=(1,2)$, $b=(1,3)$, $\mathcal L=\{2\}$ and $\|r\|^2=1/5$. Thus $\theta_B=2(1-\sqrt B)_+$. With $L_1$ fixed in the top left by relabeling, the four mixed tables give the following minima over the 16 second assignments each.

| Top row in slot order | Bottom row in slot order | Least $D_2$ with $D_1=0$ |
| --- | --- | ---: |
| $L_1,H_1$ | $L_2,H_2$ | $5/4$ |
| $L_1,H_1$ | $H_2,L_2$ | $101/292$ |
| $L_1,H_2$ | $L_2,H_1$ | $2909/2768$ |
| $L_1,H_2$ | $H_1,L_2$ | $1565/7252$ |

For the last table use the two first targets of each row as its matrix columns and the first words $e_1,e_2$. Use second word $(1410,270)^\top/1813$ on $L_1,H_1$ and $(2510,1445)^\top/5439$ on $L_2,H_2$. At $B=0$ and $A=16$ the approaching real code above gives $D_1=1/23040$ and the strictly positive one gives $225/8192$.

### Approaching the joint cutoff

The one-bit joint cutoff $C=1565/7252$ has a jump in the fixed-budget limit. The transition can also be calculated. Write $K(B)=9(1-\sqrt B)^2/10$ for $0\le B\le1$. For every fixed $\tau\ge0$,
$$
 \lim_{A\to\infty} A^4 F_A(C-\tau/A^2)
   =\min\{K(C),\tau^2/H^2\},\qquad H^2=\frac{4455805000}{5959274797}.
$$

For pure assignments the previous argument gives the lower bound $K(C)$ and the local construction reaches it in the limit. For a mixed table write $P_i$ for its two by two matrices of first predictions and $P_i^*$ for their targets. Close to a mixed exact table the $P_i$ are invertible. Absorb the first private basis into the row matrices so the first words are $e_1,e_2$. This normalization is used for a lower bound with the cap relaxed.

For any fixed deterministic second assignment let $G(P)$ be the minimum mean second error by least squares. Its used words depend smoothly on $P$ by the invertible normal matrices. The enumeration above gives only the last table and its displayed assignment at $C$, up to relabeling. For it write $W_d$ for the optimal second word of draw $d$ at $P^*$. The derivative through the optimal words vanishes by the normal equations. The gradient in slot $j$ of first-prediction row $i$ is
$$
 G'_{ij}=\frac12\sum_{d\text{ in row }i}(P_i^*W_d-C_{2d})(W_d)_j .
$$
Substitution gives $4\sum_{ij}\|G'_{ij}\|^2=H^2$.

For $D_1=O(A^{-4})$, the probability of missing the designated first cell at any draw is $O(A^{-4})$. Hence $\Delta=P-P^*=O(A^{-2})$ and $D_1\ge(1-O(A^{-4}))\|\Delta\|_F^2/4$, summing over the two matrices. Taking the nearest second choices as before gives $G(P)\le C-\tau/A^2+O(A^{-4})$. Finiteness and continuity force an assignment optimal at $P^*$ along any fixed mixed subsequence. Taylor expansion and Cauchy–Schwarz give
$$
 \tau/A^2\le H\sqrt{D_1}+O(A^{-4}).
$$
For equality in the limit take $\Delta=-4(\tau+1/A)G'/(H^2A^2)$ and keep the displayed second words fixed. The second loss is $C-(\tau+1/A)/A^2+O(A^{-4})$, hence feasible eventually. All these words stay bounded and the first loss is $(\tau+1/A)^2/(H^2A^4)$. This proves the transition including stochastic joint encoding.

### Changing the rate on the fixed law

For local encoding below $B_0$ a total of $2h-1$ first words is necessary and sufficient for exact first output, even if the other fields expand. Fix deterministic local choices first. A singular low matrix giving exact first output costs at least $B_0$. An invertible one needs $h$ distinct collinear private words. Each high row needs $h$ pairwise nonparallel first words, sharing at most one of these. The same lower bound holds with coins by fixing entire tables of random decisions. For sufficiency take $Q_0=[g-z\ \ z]$, the original $S_i$ on high rows, $f_j$ as high words and $a_j(1,1)^\top$ as low words. They share the first word. Use $\ell e_2$ or $e_2$ on the second inputs. Both outputs are exact. One additional first word thus suffices for the four draws.

## Where closure returns

* At inner width one the [strict positivity proof](attainment.md#a-boundary-at-strict-positivity) extends to vector and matrix products entry by entry. Use one scalar vertex for every weight entry and every private entry, retaining all the scalar edges in each observed block. Absolute values improve or preserve each squared loss. The same component normalization preserves positive limits and moves zero limits strictly toward every positive target. The limiting kernel stays fixed. Under that proof's finite-source and compact book-independent encoder hypotheses a minimum exists at every feasible budget.
* With one weight word every support is complete after dropping unused slots, so the [rank precheck](source-rank.md#a-support-precheck-for-attainment) gives existence under the same compactness hypotheses.
* On a finite source with the same compact kernel hypotheses, at width two with square weight matrices and linearly independent paired target columns on every draw, **one word in either private field** forces simultaneous zero error to be attainable whenever both errors can tend to zero. Pass to a limiting kernel and keep positive limiting events. Say the single word is $w$. In any row $i$ its output tends to a fixed nonzero $s_i$. For two rows sharing a first slot $j$, the transition $U_iU_{i'}^{-1}$ is the product of $[U_i v_j\ U_i w]$ and the inverse of $[U_{i'}v_j\ U_{i'}w]$. Both factors converge to invertible limits. In each component linked by shared slots choose a root row $r$. Normalizing the row matrices by $U_r^{-1}$ on the right gives finite invertible limits by paths. The associated $U_r v_j$ converge by using any incident row, and $U_r w\to s_r$. Change basis separately in each component to use the same private word $e_2$ in place of $s_r$. First slots are disjoint between components. This gives exact finite books. Interchanging tasks proves the other case. This last argument concerns simultaneous zero, leaving positive optimal losses open.

Thus for linearly independent paired columns in this two-dimensional model, **some** finite law can have $(0,0)$ in the closure of the attainable losses while omitting it precisely when all three fields have positive bit counts. Each rate has its own law. These are examples under a fixed product decoder. No frequency in trained models or general solution to [Open Problem 4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) is inferred. For the classical scalar partial-completion distinction see [Hadwin, Harrison and Ward (2006) as discussed in the earlier report](../../reports/attainment.md#earlier-result-and-what-the-argument-adds). The earlier [scale graph](scale-graph.md) treats scalar words. Here (3) bounds a transverse component using a missing vector prediction. How does the number of required private words change at larger inner width?

Run `python3.11 -B positive_vectors.py` here and compare the [exact transcript](positive_vectors.txt). The [script](positive_vectors.py) checks rational fixtures, the four mixed tables, larger finite assignment tests and small instances of (2). The general statements and limits rely on the proofs.
