# What adaptive weighted solves can miss

The [fixed-action reduction](fixed.md#more-than-products) gives cheap, accurate linear solves under its flag hypothesis. Can one use them to refine a coarse approximation to one long boxed vector? The [projector path](../hs-actions/path.md) answers this question for repeated applications of a single orthogonal projector. Its two packets on each edge have disjoint public locations. Reweighting just one packet breaks the orthogonality that hides the next edge.

Here the two signals share locations. On each new edge we match their quadratic forms for **all blocks of the current request** and keep their interactions with past solutions zero. This permits adaptive dense weights, coupled systems and fresh coarse observations of a common point. The kernels are half-blocks of genuine sign Hadamards. The result concerns access through the specified operations only.

## Experiment and bound

Fix positive integers $a,b,q$. For $M=2^{8u}$ sufficiently large put
$$
            Q=(\log_2 M)^q,\qquad g=M^{1/8}.
$$
The public data include the order $2n$, the selected halves of rows and columns, the kernel dimension $K$, a vector $p$ and a set $D_0$. Here $n=M\operatorname{polylog}(M)$. Write $C$ for the chosen square block of a normalized sign Hadamard and $V=\ker C$. There is one hidden $x_*\in V$ with
$$
 \|x_*\|_\infty=1,\qquad x_*|_{D_0}=\mathbf 1,\qquad
 |D_0|\ge M,\qquad \|x_*-p\|_\infty\le 2/g .
$$
In particular the signed subtotal on $D_0$ is known. Use at most $Q$ adaptive calls in total, with unlimited computation between calls.

1. For $1\le r\le Q$, let $P$ project orthogonally onto $V^r$. Choose any real matrix $W$ on the ambient $rn$ coordinates and vector $f$ with $\|W\|_{\rm op},\|f\|_2\le n^b$. Request the solution of
   $$
                    x\in V^r,\qquad P(Wx-f)=0 .                     \tag{1}
   $$
   If $PW|_{V^r}$ has least singular value at least $n^{-b}$, the reply must be within $n^{-a}$ in Euclidean norm. Otherwise it may be arbitrary. No condition estimate is returned.
2. Choose any $R\ge1$, offset $d$ and $R$-row matrix $L$ with $\|L\|_F\le Q\sqrt R$. Receive $d+Lx_*$ to Euclidean error at most $M^{-1/9}\sqrt R$.

The caller chooses all query data from public information and preceding replies. Errors are adversarial. The second reply gives [magnitude flags](lift.md#what-would-suffice) on these measurements with any fixed inverse-log fraction of errors and inverse-polylogarithmic threshold $\tau$. Threshold the reply at $3\tau/2$. At most $4M^{-2/9}R/\tau^2$ entries can force the opposite bit. The same $x_*$ works throughout.

For every deterministic strategy there are two instances with identical public data and legal common replies. Both satisfy the [dense promises](../hs-actions/dense.md#a-sufficient-problem) at $s=M/4$, with $K\ge s$ and all positive singular values at least $n^{-50}$. Any common answer of peak at most one and residual $\|Cy\|_2\le n^{-100}$ on both satisfies
$$
                     \|y\|_2\le M^{3/8}\operatorname{polylog}(M).      \tag{2}
$$
This misses $\sqrt{s}$ divided by any fixed log power. There is no requirement to preserve the subtotal or to recover $x_*$. The residual exponent is independent of the accuracy requested in (1).

For $r=1$, symmetric positive definite $W$ and $f=Wz$, (1) gives a weighted least-squares solve under its stated bounds. One can also impose the known subtotal $c^\top x=|D_0|$, $c=1_{D_0}$. Combine the solves for $f,c$ by adding a multiple of the second answer to the first. The denominator for that multiple is at least $\|\operatorname{proj}_V c\|^2/\|W\|_{\rm op}\ge |D_0|^2/(n\|W\|_{\rm op})$ by $x_*$. Any fixed inverse-polynomial accuracy here can be obtained by budgeting a sufficiently accurate pair of promised solves. Equation (1) permits nonsymmetric $W$ as well.

## The path before rounding

Use three length-$M$ registers. The first is $t_1\mathbf1_M$. Write $D=\operatorname{pow2ceil}(Q+1)$ and $m=M/D$. In the second use $Q+1$ packets of length $m$, setting packet $i$ to
$$
              (t_i+t_{i+1})b_i+(t_i-t_{i+1})s_i .                 \tag{3}
$$
Unused entries vanish. The last register supplies a subspace of dimension $M/4$ specified below. The $Q+2$ parameters $t_i$ are free. Write $u_j$ for the column at $t_j$. The designated point has all $t_i=1$ and last register zero.

There is a fixed public placement $J$ of these three registers in $n$ coordinates. It uses copies, halvings and zeros, with $J^\top J=\beta I$, $1\le\beta\le\operatorname{polylog}(M)$. Its construction below uses only public size bounds. Take $p=J(\mathbf1_M,0,0)$ and $D_0$ the unscaled copies of the first register. First work on the ideal placed subspace, then transfer the replies to the actual kernels.

### Matching one edge

Use the first half of the packet, or the second half when specified. Divide it into
$$
 S=\sqrt M/\operatorname{pow2ceil}(Q)^6,\qquad
                         h=m/(2S)
$$
groups and positions per group, respectively. These are integers eventually. Suppose we have $O(Q^4)$ homogeneous linear tests on the packet and a list of at most $Q^2+1$ real matrices $A$, including $I$. We construct $b_i,s_i$ annihilating the linear tests and satisfying
$$
             (b_i-s_i)^\top A(b_i+s_i)=
             (b_i+s_i)^\top A(b_i-s_i)=0                         \tag{4}
$$
for every matrix on the list.

Choose vectors $z_l$ successively, supported in group $l$, annihilating the tests and satisfying $z_l^\top A z_j=z_j^\top A z_l=0$ for all earlier groups $j$ and listed $A$. These are linear conditions on each new group. Their count $O(Q^4+SQ^2)$ is less than $h/2$. We can arrange that
$$
      \|z_l\|_\infty=1,\qquad \|z_l\|_2^2\ge h/(32\ln M) .
$$
In fact let $T$ project onto the remaining space in the group. For independent fair signs $\epsilon$ there, $\mathbb E\|T\epsilon\|^2\ge h/2$ and $\|T\epsilon\|^2\le h$. With probability at least $1/3$ the squared norm is at least $h/4$. The probability of peak above $\sqrt{8\ln M}$ is at most $2h/M^4$ by the sign tail bound on each row. Condition on both good events and divide by the peak. The conditional law given the preceding groups has mean zero by symmetry and second moment matrix at most $16I$ on this group, since the conditioning probability exceeds $1/4$ and the peak before division is at least $1/2$.

Set $b_i=g^{-1}\sum_l z_l$. Write $v_l=(z_l^\top A z_l)_A$. Express the average of the $v_l$ as a convex combination $\sum_l p_l v_l$ on at most $Q^2+2$ groups. Indeed an affine dependence among more points permits varying the weights until a positive weight first becomes zero. Put
$$
       c_l=\sqrt{S p_l},\qquad s_i=g^{-1}\sum_l c_l z_l .
$$
The cross terms between groups vanish, and each expression in (4) equals $g^{-2}\sum_l(1-c_l^2)z_l^\top A z_l=0$. In particular $\|s_i\|_2=\|b_i\|_2$. Some $c_l$ is zero and some is at least
$$
                       H=\sqrt{S/(Q^2+2)} .
$$
Thus the difference signal has peak at least $H/g$ while the sum signal has peak $1/g$. The choices of the $p_l$ need no computational bound.

There is a simultaneous choice controlling the observations in the second kind of call. For all such matrices $L_j$ already requested, with row counts $R_j$, ensure
$$
                  \sum_j\|L_j J b_i\|^2/R_j
                           \le 16\beta Q^3/g^2 .                  \tag{5}
$$
Here a packet is extended by zero. The earlier conditional means make the cross terms between groups zero in expectation, so $\mathbb E b_i b_i^\top\preceq16 I/g^2$. Apply the Frobenius bounds and choose an outcome no worse than the mean. The matching weights can be chosen afterwards.

### Answering the calls

Pad the run with empty calls to length $Q$. At step $i$ choose packet $i$ after seeing the request. Write $U_j=\operatorname{span}(J u_1,\ldots,J u_j)$. Just before choosing packet $i$, $J u_i$ is known except for the addition of $J(b_i+s_i)$. Use its known part and the earlier columns as a provisional list for $U_i$.

For each solve $j\le i$ take every $n$-by-$n$ block $W_{ab}$ and every $n$-vector block $f_a$ of that request. Require the new placed packet vectors to be orthogonal to

* every $f_a$,
* $W_{ab}v$ and $W_{ab}^\top v$ for each column $v$ defining $U_j$, using the provisional list at $j=i$.

Pull the tests back by $J$ to the packet. There are $O(Q^4)$ of them. For a current solve use the restrictions of $J^\top W_{ab}J$ to this packet and $I$ in (4). With no current solve just use $I$. Use (5) throughout.

For solve $j$, the eventual ideal space splits orthogonally into $U_j$ and the span of the remaining columns and last register. Orthogonality of adjacent path columns follows from (4) for $I$. In the two directions across this split every block of $W$ has zero pairing. For the first unknown column the only untested interaction on packet $j$ itself is between $b_j-s_j$ and $b_j+s_j$, covered by (4). Every later packet is tested against the completed prefix. The right side vanishes on the remaining space. To arrange this also for the last register, partition it into blocks of size $B=\operatorname{pow2ceil}(100(Q+1)^5)$. In one prescribed half of each block take any $B/4$-space annihilating all the linear tests above for the completed prefixes. There is room since the tests number at most $Q(Q+2Q^3)$.

Answer (1) by solving on $U_i^r$ alone if its compressed operator has least singular value at least $n^{-b}/2$. Otherwise return zero. For an observation give the requested affine image of the designated point with all packets after $i$ omitted. By (5) the omitted terms have root mean square at most $8(Q+1)\sqrt{\beta Q^3}/g=o(M^{-1/9})$ in every such reply.

After the calls, choose packet $Q+1$ by the same rules without a new request. Make two completions, using disjoint halves on this packet and disjoint halves in every last-register block. Earlier packets are identical. The choices may depend on the transcript. The construction supplies two fixed inputs realizing it.

## Genuine sign kernels with a uniform gap exponent

Round each $z_l$ and $c_l$ on mesh $M^{-A_0}$, where $A_0=100(a+b+1)$. Keep zeros and entries of magnitude one exactly. In each last-register space choose $B/4$ pivot rows maximizing the absolute determinant of the corresponding minor of a basis matrix. Use these coordinates as free variables. Every remaining row is a combination with coefficients of magnitude at most one by replacing one pivot row in the determinant. Round these coefficients on the same mesh, retaining all prescribed zeros.

Let $H_0,H_1$ be the unplaced basis matrices before and after rounding. The ideal path columns are orthogonal by (4). In each packet at least $S-Q^2-2$ groups have $c_l=0$. On those groups alone both $b_i+s_i$ and $b_i-s_i$ have squared norm at least $(S-Q^2-2)h/(32g^2\ln M)\ge m/(128g^2\ln M)$ eventually. This gives norm at least one even for the last path column. The last-register basis has identity on the pivots. Thus $\sigma_{\min}(H_0)\ge1$. By entrywise rounding, $\|H_1-H_0\|_F\le M^{4-A_0}$, allowing for products with $c_l\le\sqrt S$. Consequently the two placed projectors differ by at most $M^{6-A_0}$ in operator norm. Indeed each unit vector in either space has coefficients of norm at most $2/\sqrt\beta$, and replacing its basis bounds its distance to the other space. The placed designated points differ by at most $M^{6-A_0}$ as well.

### Equations on the three registers

We describe sparse dyadic equations with kernel $\operatorname{ran}H_1$, using no other unknowns. All coefficients below are rounded, and a pivot amplitude means a signed physical entry where the group pattern has peak one.

* Tie the first register to a constant along a chain. Use the pivot equations just given on the last register. Zero unused packet positions.
* Within a group with pattern $z$, tie the entries proportional to $z$ by $z_i y_j=z_j y_i$. Join the positions with $|z_i|\ge1/(16\log_2 M)$ along a path, attaching all lighter positions directly to these, balanced by count. The squared length bound leaves at least $h/(100\log_2 M)$ heavy positions even after rounding.
* In each packet tie the pivot amplitudes with $c_l=0$ along a chain, with representative $u$. Use $v$ from a group of maximal coefficient $c_*$, so $c_*\ge H/2$. For every remaining nonzero group with pivot amplitude $w_l$ require $c_*(w_l-u)=c_l(v-u)$.
* The two decoded endpoint values of a packet are
  $$
           \frac g2\left(u+\frac{v-u}{c_*}\right),\qquad
           \frac g2\left(u-\frac{v-u}{c_*}\right).
  $$
  Equate consecutive shared endpoints, and the initial endpoint to the first entry of the first register. Clear denominators by multiplying by the one or two $c_*$ involved.

These relations give exactly (3) on the rounded data. Each coordinate and equation has polylogarithmically many incidences. In particular only $Q^2+2$ groups per packet can have nonzero $c_l$. Coefficients are bounded by $M^4$ and have $O(\log M)$ bits for the fixed parameters.

If all scalar equation errors are at most $\eta$, the distance to this kernel is at most $M^4\eta$ eventually. Along a heavy path divide by $z_i z_j$ and add at most $M$ errors of size $(16\log_2 M)^2\eta$. Attaching a light position costs at most another $16\log_2 M$ times $\eta$ in that entry. Hence each group agrees with its pivot pattern within $M^2\eta$. The zero-coefficient pivots agree within $M\eta$, and each remaining pivot is predicted by $u,v$ within $\eta$ because $c_*\ge1$. Consecutive decoded endpoints agree within $\eta$ by the same lower bound. Choose one value per vertex and regenerate (3). Since the multipliers there are at most $1+\sqrt S+1$, the entry errors are below $M^3\eta$, including the first and last registers. This proves the distance estimate.

### Placing the equations using public copies

Use the [block construction and half-support doubling](../hs-actions/dense.md#compiling-linear-constraints). The following details keep the public placement fixed and the gap independent of $A_0$ in its exponent.

Divide the sparse equations by $M^4$, batch their rows in groups of $M$ and pad with zero equations. For each input register split each batch into polylogarithmically many partial permutations. Greedy edge coloring of the support uses at most twice the maximum degree, since an edge conflicts only at its two ends. Extend each matching to a permutation with zero coefficients on the added entries. Use binary digits of the signed dyadic coefficients. A digit mask $E$ with entries $0,\pm1$ is half a difference of diagonal sign matrices. With $W_M$ raw Walsh, $2W_M E\Pi$ for a permutation $\Pi$ is thus a difference of two raw sign Hadamards. Sum these terms on copies of the respective halving levels to test twice the Walsh image of a whole batch.

Use the same full halving chains and tied copies on all three registers, padding term counts to public upper bounds by cancelling pairs. Each variable has two slots. A row with $(W_M,-W_M)$ on all pairs and rows reversing one pair enforce equality. For each required block equation use its coefficient twice on an occurring pair and $(W_M,-W_M)$ elsewhere. Give repeated terms their own Walsh-tied variables. All slots have full support. The private masks and permutations appear only in the coefficient blocks. There are polylogarithmically many slots and rows. No private gate outputs are stored.

For clarity, pad the rectangular array of raw blocks $F_{ij}$ by Walsh blocks to powers of two $d_1,d_2$. The entries
$$
       W_{d_2}[\ell,j]\, F_{ij}[p,t]\, W_{d_1}[i,k]
$$
form a raw sign Hadamard of order $N=M d_1d_2$, by the two outer Walsh transforms and independent middle blocks. Normalize it to $U$, selecting $k=0$ on prescribed input slots $X$ and $\ell=0$ on required output rows $Y$. Put $E_0=P_Y U|_X$. For
$$
 F=2^{-1/2}\begin{pmatrix}U&U\\U&-U\end{pmatrix},\quad
 D'=\operatorname{diag}(I,2P_Y-I),\quad
 \mathcal H=2^{-1/2}\begin{pmatrix}D' F& F\\D' F&-F\end{pmatrix}
$$
take the last $n=2N$ rows and allow $x_0=(w,0)$ on $I_0=\{0\}\times X$ in the first input half, $w'$ on $I_0^c$ in the second. Then $\sqrt2\|Cx\|=\|F^\top D'F x_0-w'\|$. The compression of $F^\top D'F$ to $I_0$ is $E_0^\top E_0$, and for $E_0 w=0$ the image of $x_0$ is $(0,w)$. Thus the exact kernel consists of the legal slot tuples and their copies. This gives precisely the public placement $J$ used above, with equal copy counts at each scale across the three registers. All layout bounds depend only on sizes and precision, so $J$ can be fixed before the first request.

Here is a loose gap accounting. If $\|E_0 w\|=\rho$, each raw block residual is at most $\sqrt N\rho\le M\rho$ eventually. Subtract reversed rows, replace minus slots by plus slots and restore Walsh ties. Each slot change costs at most $M^2\rho$ using $\|W_M^{-1}\|=1/\sqrt M$ and polylogarithmically many terms. Restore the halving chains in order, with propagation factor $1/2$ per level, for total slot errors at most $M^3\rho$ per slot. The resulting raw batch errors are at most $M^4\rho$ by $\|W_M\|=\sqrt M$. Invert Walsh and undo $M^{-4}$ to obtain scalar errors at most $M^8\rho$. The preceding distance estimate and copying give distance to $\ker E_0$ at most $M^{20}\rho$. Through the compression above the gap is squared. Correct $w$ first, then $w'$ by orthogonality, giving distance to $V$ at most $n^{50}\|Cx\|$. Finally $K=Q+2+M/4$ and every leverage is at most one, so the whole kernel witnesses the stated density.

## Transferring the transcript and bounding the answer

Write $P_0,P_1$ for the ideal and actual product-space projectors in (1). Their difference still has norm at most $M^{6-A_0}$. On the ambient space put $B_j=P_j W P_j+I-P_j$. Then
$$
             \|B_1-B_0\|\le(2n^b+1)M^{6-A_0}.
$$
A failed prefix test forces the ideal least singular value below $n^{-b}/2$ by the orthogonal split, so the actual query is outside its promise. Otherwise the prefix answer $x$ solves $B_0 x=P_0 f$ with $\|x\|\le2n^{2b}$. Whenever promised, the actual solution differs by at most
$$
      n^b\left(\|B_1-B_0\|\|x\|+\|P_1-P_0\|\|f\|\right)<n^{-a}.
$$
Rounding the designated point changes each observation in root mean square by at most $Q M^{6-A_0}$. With all $t_i=1$ the rounded packets are twice the rounded $b_i$, so the designated point is still boxed with the asserted error relative to $p$. Thus all replies are legal on both genuine inputs.

A common answer as in (2) is within $n^{-50}$ of an exact tuple on each input. Their unscaled last registers and final packets have disjoint supports, so on either tuple each of those parts has norm at most $2n^{-50}$. On the final packet the endpoint formulas give $|t_{Q+1}|,|t_{Q+2}|\le 4g\cdot 2n^{-50}$. On every earlier packet the two pivot amplitudes are at most two in magnitude. Hence $|t_i-t_{i+1}|\le8g/H$. Working back gives
$$
          \max_i |t_i|=O(Qg/H).
$$
Each sum and difference signal in (3) has norm $O(\sqrt m/g)$ also after rounding. Adding the first register and accounting for $J$ bounds the norm by $O(\sqrt{\beta M}\,Qg/H)$, proving (2).

## Example and limits

Use sixteen disjoint pairs, with $z_j=(1,-1)$ on pair $j$. Let $A$ be diagonal with value $j$ on that pair plus the all-ones matrix. Take $g=1$, $b=\sum_j z_j$ and $s=2(z_1+z_6+z_{11}+z_{16})$. Both squared norms are 32. Both quadratic forms for $A$ are 272 since $1+6+11+16=34$. Consequently $b+s$ and $b-s$ are orthogonal for both metrics despite the overlap. Changing the metric afterwards to $I+e_1 e_1^\top$ makes their pairing $-3$. This is why a new call may reveal a new edge.

The inputs and matching weights are existential. This experiment grants dense public matrices for free. The [charged reduction](fixed.md#more-than-products) pays for particular circuit-compatible solves. The experiment excludes access to the sign table itself, exact real solves and arbitrary high-gain tests of the hidden point. For instance scaling the packet observations by $g$ need not obey the Frobenius bound. The result imposes no lower bound on [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), on raw products or on new flag calls whose witnesses must satisfy additional constraints. The [raw access distinction](../hs-actions/path-transfer.md) still matters. Can a new measurement at a finer scale choose a useful point without carrying every earlier possibility forward?
