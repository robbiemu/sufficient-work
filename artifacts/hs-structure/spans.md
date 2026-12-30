# How far a fixed span can reach in two cubes

The [motion request](../hs-transcripts/motion.md#paying-for-a-list) allows a fractional vector. Even with no effective quadratic constraint, the two cubes alone can force any vector from a prescribed span to be short. This includes spans with starting vectors on **both** sides of the transform. The coefficients can be chosen after seeing the entire table.

Let $W$ be any normalized sign Hadamard of order $n$. Before choosing its row and column signs, fix real subspaces $X,Y\subseteq\mathbb R^n$ of dimensions at most $r$, where $1\le r\le n$.

**Fixed-span bound.** Some $U=D_1 W D_2$ with diagonal signs satisfies
$$
 z\in X+U^\top Y,\qquad \|z\|_\infty,\ \|Uz\|_\infty\le1
 \quad\Longrightarrow\quad
 \|z\|_2^2\le 7r\sqrt n+60r^3.                                      \tag{1}
$$
At $r=1$ the power of $n$ is sharp. The indicator of any $\lfloor\sqrt n\rfloor$ positions works on every table by the triangle inequality. We give a [larger example](#how-much-can-a-fixed-span-guarantee) matching the $r\sqrt n$ term within a logarithm.

For [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), this limits the **space of answers**. It puts no limit on the information obtained from products. Indeed [one product](#leaving-the-span) suffices to escape on the Walsh examples below. The [list result](../hs-transcripts/list.md) concerns lists produced from observations. The [atom obstruction](../hs-transcripts/motion.md#a-boundary-for-the-square-projection) concerns pricing the rows of one projection. Here even a continuum of choices in the stated space fails, without any requirement on row representations.

## Two elementary facts

Enlarge each space to dimension $r$. There is a real $r\times n$ matrix $S$ whose columns have Euclidean norm at most one such that
$$
                       \|x\|_1\le\sqrt r\,\|Sx\|_2\qquad(x\in X).       \tag{2}
$$
Here is the $\ell_1$ case of [Lewis position](https://doi.org/10.4064/sm-63-2-207-212). Among $n\times r$ matrices $L$ with columns in $X$ and sum of row norms at most $r$, maximize $\det(L^\top L)$. The set is compact, a positive value is attainable and the sum at the maximum is $r$. Write $b_j^\top$ for row $j$. Right multiply by $I+t aa^\top$ and rescale to restore the row sum of norms. The derivative of the log determinant at zero is
$$
             2\|a\|_2^2-2\sum_{b_j\ne0}\frac{(b_j^\top a)^2}{\|b_j\|_2}=0.
$$
Thus $S$ with columns $b_j/\|b_j\|_2$ or zero has $SL=I$. Cauchy–Schwarz with weights $\|b_j\|_2$ gives (2) on $x=La$.

For a uniform sign vector $\alpha$ of length $r$ and any $\|s\|_2\le1$, there is an odd function $f$ on the sign cube with values in $[-1,1]$ satisfying
$$
                      \mathbb E[\alpha f(\alpha)]=s/\sqrt3.           \tag{3}
$$
Indeed, the compact convex set of such expectations has support in direction $a$ equal to $\mathbb E|a^\top\alpha|$, by taking the sign with value zero at zero. For a unit $a$ the second moment of $a^\top\alpha$ is one and the fourth is at most three by expansion. Hölder bounds the first absolute moment below by $1/\sqrt3$. Separation gives (3).

## Measuring the two spaces by selected rows and columns

Write $A=\sqrt n W$, and let $B,D$ be orthonormal column bases of $X,Y$. Pick $r$ independent uniform row indices $p_i$ with replacement and independent fair signs $\tau_i$. Set
$$
 P=(p_1,\ldots,p_r),\qquad \alpha_j=(\tau_i A_{p_i j})_{i=1}^r .
$$
The $\alpha_j$ are pairwise independent uniform words. At each $i$, two different positions have zero means from $\tau_i$ and zero correlation from column orthogonality. Two fair signs with zero correlation are independent. This is where flatness and orthogonality enter together.

Take $f_j$ from (3) for $s=S_{:,j}$. Draw the column signs $v_j$ of $D_2$ with means $f_j(\alpha_j)$ using independent auxiliary draws. Then the pairs $(\alpha_j,v_j)$ are pairwise independent, $\mathbb E[vv^\top]=I$ by oddness, and $\mathbb E[\alpha_j v_j]=S_{:,j}/\sqrt3$. Define
$$
             E_X=\left(\operatorname{diag}(\tau)(W D_2)_{P,:}
                           - S/\sqrt{3n}\right)B .
$$
The expectation is zero. In each row, the centered scalar coefficients of the rows of $B$ have zero pairwise covariances and variance at most $1/n$. Thus $\mathbb E\|E_X\|_F^2\le r^2/n$.

Independently apply the same construction to $W^\top,Y$ with its own matrix in (2), obtaining column indices $Q$ of $W$, row signs $u$ of $D_1$ and error $E_Y$. Again $\mathbb E[uu^\top]=I$. Two further estimates are
$$
 \mathbb E\|D_{P,:}\|_F^2=\mathbb E\|B_{Q,:}\|_F^2=r^2/n,\qquad
 \mathbb E\|D^\top U B\|_F^2=r^2/n .
$$
For the last, on each pair of unit basis columns $b,d$, independence of $u,v$ and their second moments give $\mathbb E(d^\top U b)^2=\sum_{ij}d_i^2 W_{ij}^2 b_j^2=1/n$.

Fix an outcome with the sum of these five squared Frobenius norms at most $5r^2/n$. We can take $n\ge20r^2$, since otherwise (1) follows from $\|z\|_2^2\le n$. Thus $\|D^\top U B\|_{\rm op}\le1/2$. For $z=x+U^\top y$ in the two cubes put $h=\|z\|_2$. Expansion of the square gives
$$
                  \|x\|_2^2+\|y\|_2^2\le2h^2 .
$$
The selected rows, including possible repetitions, see $(Uz)_{P}$ of norm at most $\sqrt r$. By (2), the definition of $E_X$ and $Ux=Uz-y$,
$$
 \|x\|_1\le\sqrt{3rn}\left(\sqrt r+\|E_X\|_F\|x\|_2+
                                             \|D_{P,:}\|_F\|y\|_2\right).
$$
Row signs preserve that restricted norm. The transposed inequality similarly bounds $\|y\|_1$. Summing and using Cauchy–Schwarz on the four error terms gives
$$
 h^2=\langle x,z\rangle+\langle y,Uz\rangle
       \le\|x\|_1+\|y\|_1\le2\sqrt3\,r\sqrt n+2\sqrt{15}\,r^{3/2}h .
$$
Absorb the last term using $2ab\le a^2+b^2$ to obtain (1).

## Two arbitrary halves and linear iterations

Use $H=G\otimes U$ of order $d=gn$ with $G$ any normalized sign Hadamard of even order $g$. Take halves $J=J_0\times[n]$ and $R=R_0\times[n]$ for any two halves of the gadget coordinates. The [isolated test](halves.md) sets $k=d/2$, $T=H_{R,J}$ and $Z=2T^\top T-I$. It seeks an input $v$ supported on $J$, with $\|v\|_\infty,\sqrt2\|Hv\|_\infty\le1$, squared length at least $k/\mathrm{polylog}(d)$ and $v_J^\top Z v_J\le2\nu\|v\|_2^2$. The following obstruction allows even the weaker output bound $\|Hv\|_\infty\le1$.

Allow $t$ starting vectors, on either side, fixed given $G,W,J,R$ before the diagonal signs of $U$ are chosen. Allow any number of forward and transpose products, arbitrary linear combinations with adaptive scalar coefficients, and arbitrary maps $M\otimes I_n$ on either side. This includes both coordinate restrictions, their complements and polynomial filters of any degree. A product changes sides. A direct copy between sides, a new coordinate mask within a slice, or an entrywise nonlinear operation need not respect this rule.

Let $X,Y$ be the spans of the length-$n$ slices of the respective starts, with dimensions at most $r=\min(n,gt)$. Choose the signs as in (1). Every input slice stays in $X+U^\top Y$ and every output slice in $UX+Y$, by induction using $U^\top U=I$. If $v$ meets the boxes, then $\|Uv_i\|_\infty\le\sqrt g$ for every slice $v_i$, by applying $G^\top\otimes I_n$ to $Hv$. Scaling each slice by $1/\sqrt g$ and summing (1) gives
$$
             \|v\|_2^2\le g^2(7r\sqrt n+60r^3).                       \tag{4}
$$
At $G=W_2$ with $J_0=R_0=\{0\}$, $Z=0$. Here $W_s$ denotes normalized Walsh of order $s$. For polylogarithmic $t$ the bound is $\widetilde O(\sqrt d)$ even though every direction passes the quadratic.

### A mixed spectrum and large absolute row sums

Take $q=4^a$ for $a\ge1$, $n=q^6$, $G=W_8\otimes W_q$. Use binary labels $(p,c)$ for rows and $(j,b)$ for columns. Split $b$ into equal strings and put $\sigma(b)=b_L\cdot b_R$ over the binary field. With $S_0=\{0,e_1,e_2,e_3\}$ use
$$
        R_0=S_0\times[q],\qquad
        J_0=\{(j,b):j\in S_0+\sigma(b)e_1\}.
$$
Multiplying $G_{R_0,J_0}$ on the left by $I_4\otimes W_q$ separates it into copies of $(W_8)_{S_0,S_0}$ with row sign changes. In raw units this last square is the all-ones matrix minus $2\operatorname{diag}(0,1,1,1)$. It has eigenvalue $-2$ twice and the remaining block has diagonal entries one and off-diagonal entries $\sqrt3$. Thus $T$ has singular values $(\sqrt3\pm1)/\sqrt8$ and $1/\sqrt2$, all strictly inside $(0,1)$.

In $C_0=G P_{J_0} G^\top$, the entry from $(p,c)$ to $(p+e_1,c')$ is
$$
                \frac1{4q}\sum_b(-1)^{(c+c')\cdot b+\sigma(b)}.
$$
It has magnitude $1/(4\sqrt q)$ by summing over $b_R$ first. Hence every absolute row sum of $H P_J H^\top=C_0\otimes I_n$ is at least $\sqrt q/4$, outside the [small row sum case](../hs-transcripts/source.md#a-restricted-flat-input-with-arbitrary-weights). Yet (4) divided by $k$ is $O(t/q+t^3/q^2)$, polynomially small for polylogarithmic $t$.

### Leaving the span

Take $W=W_n$ with $n$ a power of four. The identity $\chi_s(b)=(-1)^{b_L\cdot b_R}$ gives $W_s\chi_s=\chi_s$ at each such order $s$. One transpose product at the all-zero row recovers the column signs of $U$ up to a common sign, by taking one slice and multiplying by $\sqrt d$. Multiply those recovered signs coordinatewise by $\chi_n$ to obtain $w$. Both $w$ and $Uw$ consist of signs. At order four the all-ones word has unnormalized Walsh coefficients $(4,0,0,0)$, while $(1,1,1,-1)$ gives $(2,2,2,-2)$.

In the order-two gadget put $w$ in the first input slice. In the mixed gadget put $v=(e_0\otimes\chi_q)\otimes w$. The first index $0$ belongs to both $S_0$ and $S_0+e_1$. The mixed output has constant magnitude $1/\sqrt8$, squared length $qn=k/4$ and exactly half its energy on $R$. Both examples meet the request, using $O(d\log d)$ other work or less. The diagonal change by $\chi_n$ within a slice is precisely a way to leave the fixed span.

## How much can a fixed span guarantee?

For $n\ge2^{14}$ and $1\le r\le\sqrt n$, fix any $W$ as in (1). There is one $r$-dimensional space $X$ such that **every** $U=D_1 W D_2$ admits a vector $z\in X$ in the two cubes with
$$
                 \|z\|_2^2\ge\frac{r\sqrt n}{2304\ln(64nr)}.           \tag{5}
$$
This matches (1) within a logarithm for $r\le n^{1/4}$. At $r=\lfloor\sqrt n\rfloor$ it gives inverse-logarithmic density. We prove existence of a common space, then give a deterministic algorithm with a supplied array of spanning vectors. The cost of discovering a suitable array uniformly is open here.

Put $m=\lfloor r\sqrt n\rfloor$. Let $B$ now be $n\times r$, with independent fair entries $\pm1/\sqrt m$ in the first $m$ rows and zeros elsewhere. Write $t=\lceil r/2\rceil$. We can fix $B$ so that
$$
 \|B^\top B-I\|_F^2<r/16,\qquad
 \langle(UB)_{P,:},D\rangle_F\le8t n^{-1/4}                          \tag{6}
$$
for every allowed $U$, every ordered list $P$ of $t$ distinct rows, and every $t\times r$ matrix $D$ of operator norm at most one. Indeed the first squared norm has expectation $r(r-1)/m\le2r/\sqrt n$, so the first failure probability is at most $1/4$.

For the second part absorb row signs into $D$. At fixed column signs, $P,D$, the scalar in (6) is a sum of independent signs with squared coefficient sum at most
$$
            \frac1m\|U_{P,[m]}^\top D\|_F^2
                 \le\frac1m\|U_{P,[m]}\|_F^2=t/n .
$$
Cover the operator unit ball in its own norm by a half-net inside the ball of size at most $5^{tr}$, by packing disjoint quarter-balls. If the supremum of the linear functional exceeds the threshold, some net point exceeds half the threshold, by approximating a maximizer. Its one-sided tail is at most $\exp(-8t\sqrt n)$ by the sign moment bound. There are at most $2^m n^t 5^{tr}$ choices to check, with log at most $5t\sqrt n$ since $r\le2t$, $\ln n\le\sqrt n$ and $r\le\sqrt n$. The union bound proves (6). Take $X$ containing the column space of this $B$, enlarging it if necessary.

### Extracting a vector with bounded products

Given such a $B$, obtain $T=UB$ by $r$ products on ternary vectors followed by rescaling. Process the rows of $T$ in order. Maintain an orthonormal list in $\mathbb R^r$, initially empty. If a row's estimated squared distance to the span of the list exceeds $81/\sqrt n$, append the normalized orthogonal residual of that row. Use absolute estimation errors at most $1/\sqrt n$. Each addition has inner product greater than $8 n^{-1/4}$ with its row. There cannot be $t$ additions, since the appended vectors as rows of $D$ would contradict (6).

Let $Q$ have orthonormal columns spanning the remaining space, of dimension $\ell\ge r/2$. Every row of $TQ$ has norm at most $10 n^{-1/4}$ by the tests and monotonicity of distances. Rows of $BQ$ have norm at most $\sqrt{r/m}\le2n^{-1/4}$. The first bound in (6) gives
$$
          \|BQ\|_F^2/\ell\ge1-\sqrt{r/(16\ell)}>0.6
$$
by taking the trace against $QQ^\top$. Compute approximations $M,N$ of $BQ,TQ$ to entrywise error $n^{-6}$. Thus $\|M\|_F^2/\ell>1/2$, $\|M\|_F^2<2r$, and all row norms in both arrays are at most $11 n^{-1/4}$.

For fair signs $\epsilon$ of length $\ell$ let $a=\epsilon/\sqrt\ell$, $L=\ln(64nr)$, $\delta=11n^{-1/4}/\sqrt\ell$ and $\lambda=\sqrt{2L}/\delta$. Maximize the conditional expectation one sign at a time of
$$
       \|Ma\|_2^2-2r\sum_{b,\sigma=\pm1}\exp(\sigma\lambda b^\top a-2L),
$$
where $b^\top$ runs over all rows of $M,N$ and both signs are used for each row. The expected penalty is at most $8nr e^{-L}=1/8$, by the sign moment bound. The final objective exceeds $3/8$. Every rounded projection is below $\delta\sqrt{2L}$ in magnitude, since one violation would cost $2r$. Therefore $\|BQa\|_2^2>1/4$ and both actual peaks are at most $12n^{-1/4}\sqrt{2L/\ell}$. Divide $BQa$ by this last bound to get (5).

The algorithm can also test an arbitrary supplied sign array $B$ of this shape on an arbitrary actual $U$. Check the Gram condition and stop on a $t$th addition. If neither test fails, the extraction works. This observation only uses (6) to guarantee success on the stated family. No uniform family covering all sign Hadamards is established.

### Arithmetic for a supplied array

Direct orthogonalization and matrix multiplication take $O(nr^2)$ other operations. One can use $\widetilde O(nr)$ in the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement) with long registers. In either case, the conditional expectations use $O(nr)$ operations by maintaining signed row prefixes, remaining sums of squares and remaining products of coshes. The orthonormalizations for the appended vectors and a complementary basis cost $O(r^3)\le O(nr)$ using exact arithmetic.

For clarity, an $h\times r$ integer array times an $r\times b$ integer array with entries bounded by $n^{O(1)}$ costs $\widetilde O(hr+rb+hb)$ by the encoding principle in the [power-sum subroutine](../kh-sprint-2026-12-19/h1/powers.md#single-register-polynomial-evaluation-and-recovery). Use a radix more than four times a bound on all absolute dot products, also at least four. For each inner index, encode the first column at powers $ib$ and the second row at powers $j$, with zero-based indices. Sum the products of the codes. The digits at $ib+j$ are the required signed dot products. Recover them in decreasing order by comparisons against half-integer multiples of the corresponding power, subtracting each recovered term. The lower powers together contribute less than half a unit. Radix powers are built by multiplication. Registers use $O(hb\log n)$ bits. The same construction works for other shapes, in particular for $B^\top B$ after removing the common scale.

For distance tests, recursively bisect the ordered row interval. After processing a left child, compute all inner products of right-child rows with the vectors appended in that left child, accumulating the sum of their squares for each row. At a leaf subtract its accumulated sum from its exact squared norm. Every earlier vector contributes exactly once. For an interval of length $s$ the number of appended vectors before stopping is at most $\min(s,r)$, so these rectangular products cost $\widetilde O(sr)$ per interval. The exact residual for an accepted row is computed separately from the exact list. Use the same multiplication method for $M,N$. Remove the known common scales of $T,B$ and round the unit-vector entries for these batch products to denominator $n^{10}$ by comparisons. All physical row norms of $T,B$ are at most $\sqrt r$, so each dot product error is at most $rn^{-10}$. The error in a sum of at most $r$ squares is then below $1/\sqrt n$. This suffices at the stated margins. Only the actual $r$ table products are charged as products throughout.
