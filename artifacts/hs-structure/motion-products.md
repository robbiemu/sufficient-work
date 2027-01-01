# What long fractional moves reveal about exact row sums

There is a direct way to compute exact integer products by asking for the action on **some** long fractional direction on each requested support. The direction may be chosen adversarially and the reported product can have additive error. This connects the two questions in [this round](../../records/f7f2ff04-d770-4f10-913e-695d0d24f6ff.md).

There are two results with different costs.

1. **Charged computation.** A rounding algorithm uses only the fractional directions and their approximate images on the original matrix. It never asks for a specified direction or an accurate real product. The images are necessary inputs to this algorithm.
2. **Scalar probes.** Even if only the directions are returned, an unrestricted algorithm for large enough live sets in the cube would force cheap exact products. This implication needs no quadratic comparison or leakage bound. We allow short lists with a success depending on the unknown completion.

The second result uses the [independent blocks](../h-geometry/amplification.md) and [localization for lists](../hs-transcripts/list.md) from the earlier work. The [partial integer argument](../hs-transcripts/partial-energy.md#extracting-products-in-probes) requires discrete values to detect variation and then to remove the unknown coefficients. Here there is no separation between possible products of a fractional direction. Instead we force *small oscillation*, then steer the input coordinates to endpoints. A final example explains a limitation for halves alone.

## Rounding with an arbitrary source of motion

Let $A$ be a raw order-$t$ sign matrix. Orthogonality is unnecessary here. On any requested nonempty $S\subseteq[t]$ suppose we obtain a real $v$ with
$$
 \operatorname{supp}v\subseteq S,\qquad
 \|v\|_\infty\le1,\qquad \|v\|^2\ge\rho |S|,\qquad 0<\rho\le1.
                                                                    \tag{1}
$$
It suffices to serve sets whose size is a power of two. The answers can depend on the whole history.

Write
$$
   L=2\lceil\log_2(16t)\rceil,\qquad
   T=\lceil 256 L \ln(4t)/\rho\rceil .
$$
On any initial support $U$, the following $T$-call procedure constructs a signed indicator $s$ of $U$ and coefficients $|c_i|\le 1/2$ with
$$
               \left\|s-\sum_i c_i v_i\right\|_1\le 1/16.             \tag{2}
$$
Extra work is $O(tT L)$ including finding the sets and updating all coordinates, in the exact-real model.

Start at zero on $U$, always staying in $[-1,1]^U$. Write $r_j=1-|x_j|$ and $\Phi=\sum_{j\in U}\sqrt{r_j}$. While $\Phi>1/4$, group the coordinates by
$$
        b/2<r_j\le b,\qquad b=1,1/2,\ldots,2^{1-L}.
$$
The omitted coordinates contribute at most $t\,2^{-L/2}\le1/16$. Choose a group with greatest contribution and take any subset $S$ of it of the largest power-of-two size that fits. Get (1) and take the better of $x\pm(b/2)v$ for $\Phi$. Both moves are feasible.

For $0\le a\le r_j$ and $r_j>0$ the mean of the two new square roots for a displacement $\pm a$ is at most
$$
 \frac{\sqrt{r_j+a}+\sqrt{r_j-a}}2
       \le\sqrt{r_j}\left(1-\frac{a^2}{8r_j^2}\right).
$$
The first bound uses $1-|x_j\pm a|\le r_j\mp \operatorname{sgn}(x_j)a$, choosing either sign at zero. For the second, square the left side and use $\sqrt{1-z}\le1-z/2$ twice.

With $a=b|v_j|/2$ the mean drop is at least $\sqrt{r_j}v_j^2/32$. Thus the drop over $S$ is at least $\rho/(64\sqrt2)$ times the contribution of the whole chosen group, using its size and the common band. This is at least $\rho\Phi/(256L)$. Starting with $\Phi\le t$ gives termination in at most $T$ calls. Round to nearest endpoints and keep zeros off $U$. The total rounding distance is $\sum r_j\le\Phi^2\le1/16$. The signed step sizes give (2).

**Images with absolute error.** Suppose each call also returns $b_i$ with
$$
                     \|b_i-Av_i\|_\infty\le1/(4T).
$$
Then $\sum_i c_i b_i$ differs from $As$ by at most $1/16+1/8<1/2$ in every coordinate. Rounding to the nearest integer by comparisons gives the **exact** $As$. Only inverse-polylogarithmic absolute accuracy in raw units is needed for inverse-polylogarithmic $\rho$. A normalized transform needs the corresponding additional factor $1/\sqrt t$ in the tolerance.

For integer input $z$ with $|z_j|\le B$, $B\ge1$, take $U$ to be the odd positions. Replace $z$ by $(z-s)/2$ using the recovered pair $(s,As)$, taking the zero pair on empty support. Repeat $k=\lceil\log_2(2tB+1)\rceil$ times. As in [sign removal](../h-geometry/amplification.md#removing-the-selectors-signs), the sum of the exact signed products with successive weights $2^i$, $0\le i<k$, determines the desired product modulo $2^k$, hence in $[-tB,tB]$. At polynomial $B$ the cost is $O(Tk)$ calls and $O(tTLk)$ other work.

**For the near-linear claims that follow, assume $1/\rho$ is polylogarithmic in $2t$.** Some restriction is essential. At $\rho=1/t$ a unit coordinate in the requested set and one column read serve every call in $O(t)$ probes. On unrestricted sign matrices even computing the row sums needs $t^2$ probes, since any unread cell can change the output.

Consequently for any family of supplied sign matrices, a deterministic $\widetilde O(t)$ procedure for these moves **with images** on every dyadic-size support is equivalent in charged work to $\widetilde O(t)$ exact bounded-integer products, if no further conditions are imposed on the moves. The reverse direction just takes $v=1_S$. The forward computation makes $O(Tk)$ calls on one matrix. The errors can be adversarial and no condition on the peak of $Av$ is needed.

**Without images.** If instead $\|Av_i\|_\infty\le B_0\sqrt{|S_i|}$, then (2) gives
$$
                    \|As\|_\infty\le (T/2) B_0\sqrt{|U|}+1/16 .
$$
Hence even fractional moves on subrequests give a full loose signing on every support, in the same model up to logarithms. The next argument handles a list of competing directions and avoids very small supports at the large order.

## Amplifying long directions without their images

Fix $0<\theta\le1$ and $0<\gamma<1/2$. At dyadic order $d$ consider the following requirement on every support $J$ of power-of-two size with
$$
                          d^{1-\theta}\le |J|\le d/2 .
$$
Using deterministic scalar probes of a supplied sign Hadamard $M$, return at most $K$ real vectors. On each table one of them must meet
$$
 \operatorname{supp}v\subseteq J,\quad\|v\|_\infty\le1,\quad
 \|v\|^2\ge\alpha|J|,\qquad \|Mv\|_\infty\le d^{1-\gamma}.             \tag{3}
$$
Take $K,1/\alpha\ge1$ polylogarithmic in $d$. The good option can vary over completions. The cube's bound $\|Mv\|_\infty\le\sqrt d$ suffices, with room to spare.

**Consequence.** If (3) costs $\widetilde O(d)$ probes for all sufficiently large dyadic orders, exact row sums and all polynomial integer products cost $\widetilde O(t)$ deterministic probes at dyadic order $t$. The computation between probes in this implication can be prohibitive.

Take $t$ sufficiently large. Choose a dyadic $d$ polynomial in $t$ with $d^\theta\ge t$ and $d^\gamma\ge t^4$. For any power-of-two size $1\le |S|\le t/2$, put $N=d/t$ and $J=[N]\times S$. This size qualifies. Set
$$
               M_{(a,y),(b,j)}=W_N[a,b]A_b[y,j]
$$
for raw Walsh $W_N$ and $N$ independent arbitrary sign Hadamards of order $t$. Each probe reads one sign in one block and this is Hadamard by orthogonality first within blocks and then across them.

Let $q$ be the optimal worst-case depth on one private table to obtain (1) with $\rho=\alpha/2$ on $S$, together with an estimate of its raw image to absolute coordinate error $1/t$. Each block answers to maximize its remaining optimal depth, which can fall by at most one per probe. The surviving completions still form a Cartesian product. A block of positive remaining depth has the following property for **every** direction meeting (1) there. Some coordinate of its product has width greater than $2/t$ across completions, since otherwise interval midpoints suffice.

Suppose fewer than $\alpha N/4$ blocks have reached zero depth. Discard options violating any of the first three tests of (3). Every remaining option has at least $\alpha N/2$ blocks with squared norm at least $\alpha|S|/2$ since each contributes at most $|S|$. Thus at least $\alpha N/4$ qualifying blocks still have positive depth.

Partition blocks into $h$ cells by their first $\log_2 h$ bits, with $h$ the least power of two at least $16 K/\alpha$. For each option at least $\alpha h/8$ cells contain at least $\alpha N/(8h)$ qualifying positive-depth blocks, by the cell capacity $N/h$. Give each option a distinct such cell. In that cell at some inner row the sum of coordinate widths is greater than
$$
                     \frac{\alpha N}{4 h t^2}> 2d^{1-\gamma}.
$$
The last inequality holds at large orders by $d^\gamma\ge t^4$. Widths add exactly by independence. Choose a completion in this cell forcing absolute sum above $d^{1-\gamma}$. No choice elsewhere can fix it. Indeed the sum over a cell of inner products at a fixed inner output is the signed average of the physical outputs over Walsh frequencies supported on the fixed bits. This follows by character orthogonality. Simultaneously forcing all the assigned failures contradicts the list guarantee.

Consequently the large tree spent at least $\alpha N q/4$ probes, giving $q=\widetilde O(t)$ uniformly on the requested supports. The full support at order $t$ can be served by joining the moves on its disjoint halves. This gives error $2/t$, which is below $1/(4T)$ for large $t$. Now (2) and sign removal give the conclusion. The small-order trees can be chosen by exhaustive search. For example one can test each putative leaf by a finite system of real inequalities for the direction and common approximate image. One never needs to infer an unobserved exact fractional product from a gap in its values.

**One prescribed prefix per order even suffices for this obstruction.** For $d=2^k$, $k$ sufficiently large, prescribe the first $2^{k-j(k)}$ positions where
$$
        j(k)=\min\big(\lfloor\theta k\rfloor,\;1+k-2^{\lfloor\log_2 k\rfloor}\big).
$$
For $t=2^n$ let $k_0$ be the least power of two at least $\max(2,1/\theta,4/\gamma)n$. For $|S|=2^{n-j}$ with $1\le j\le n$, take $k=k_0+j-1$. Then $j(k)=j$ and a public column permutation gives exactly the repeated support in the proof. All orders used remain polynomial in $t$ and one can use a common inverse-polylogarithmic lower bound on $\alpha$. This varies the prescribed density across orders. It does not justify taking density $1/2$ at every order.

## A boundary for asking only for halves

The distinction between halves and subrequests already matters on a fixed promise. Take $d=16t$ for dyadic $t$ and raw Walsh factors. Use four-valued labels $a,b,u,v$ and
$$
 A_{(a,u,i),(b,v,j)}=W_4[u,b]W_4[a,v]D_{ab}[i,j]
$$
where all $D_{ab}=W_t$ except $D_{00}$, an arbitrary private sign Hadamard of order $t$. Different $a$ give orthogonal rows by summing on $v$. For equal $a$, sum first on $j$ to force equal $i$, then on $b$ to force equal $u$. Only the rectangle $a=b=0$ can vary.

Given **any** half $J$ there are at least $d/4$ of its input positions with $b\ne0$. Choose the $\ell=\lfloor d/(16p)\rfloor$ positions for the [integer moment construction](two-stage.md#one-exact-weighted-energy-and-loose-peaks) inside that public part, using its $p=\lceil\log_2(4d(1+d^2))\rceil$ and taking one position when $\ell=0$. Run it on the known all-Walsh completion with weights on any given half $R$. Its image is the actual image since all used columns are public. This needs no private probes and meets the two boxes and the exact energy comparison, with $\Omega(d/\log d)$ tight inputs and $\widetilde O(d)$ other work. The same holds in the transposed orientation by avoiding $a=0$.

Yet the outputs at $a=0$ of $A\mathbf1$ recover $4D_{00}\mathbf1$ after subtracting the public terms. Any certificate for this product must read every private column index $j$ somewhere in the private rectangle, as flipping that column of $D_{00}$ changes the answer. Thus even all half requests in both orientations can leave a whole private product untouched. This example limits an inference on a fixed promise. It gives no super-near-linear lower bound and does not rule out an unrestricted reduction using other matrices.

**A small check on rounding.** At $t=4$ take $U=[4]$. An oracle can always return a singleton of its choice with value one, meeting (1) for $\rho=1/4$. It can avoid position four on every half. On comparable-distance subrequests the largest band eventually moves past the first three toward the neglected coordinate. On a singleton at zero the two choices $\pm1/2$ drop its contribution from one to $1/\sqrt2$. The endpoint rounding recovers a full signing even with such selective moves. Prohibiting smaller requests would invalidate this argument.
