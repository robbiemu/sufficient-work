# From partial integer assignments to a sharp common mask

Consider [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) at dyadic widths. We can combine [one subtotal](restricted-energy.md) with [localizing a failure of each option](list.md). This changes what a sufficient primitive must do. It can leave almost every coordinate blank, use small integer entries of either sign, and present competing proposals without choosing the one that works. There is a single additional quadratic test.

## The request

Let $A$ be the supplied raw sign Hadamard. Fix known bounds $B,K,1/\rho\ge1$ at most polylogarithmic in $2d$, and set
$$
 L_*=\lceil\ln(128d^2)\rceil,\qquad R=\lceil 2\ln(2d)/\rho\rceil,\qquad
 \epsilon=\frac{10^{-16}}{L_*^2},\qquad \eta=\frac{\epsilon}{100R}.
$$
Given a nonempty support $S$, up to $n\le d$ integer inputs $x_i$ supported on $S$ of entry magnitudes at most $d^4$, and a subset $P$ of the $nd$ outputs, return at most $K$ integer vectors. We require some returned $v$, possibly different on each completion, to satisfy
$$
\begin{split}
 &\operatorname{supp} v\subseteq S,\qquad
 |\operatorname{supp} v|\ge\rho |S|,\qquad \|v\|_\infty\le B,\\
 &|A(x_i\odot v)_p|\le B\|x_i\|_2\qquad(\text{all }i,p),\\
 &\sum_{(i,p)\in P}\left[(A(x_i\odot v))_p^2-\|x_i\odot v\|_2^2\right]
                 \le\eta\sum_{(i,p)\in P}\|x_i\|_2^2.                \tag{1}
\end{split}
$$
Here and below $A(x)_p$ denotes $(Ax)_p$. The reference on the left is the diagonal contribution for the **chosen** magnitudes. Even when $v$ is blank on a large fraction, the allowance on the right uses the original inputs. A known table admits full signs for the usual large enough polylogarithmic $B$ by [the one-subtotal argument](restricted-energy.md).

**Sufficient condition.** If (1) costs deterministic $\widetilde O(nd)$ adaptive scalar probes including setup, then sharp HS on every real bank costs deterministic $\widetilde O(md)$ probes. No product hypothesis is needed in this model. In charged exact-real time, (1) at that cost **plus** $\widetilde O(d)$ deterministic bounded-integer forward products suffice for $\widetilde O(md)$ total work. The proof extracting products from (1) alone uses unrestricted computation. We have no universal implementation of (1).

## Extracting products in probes

Take an arbitrary large dyadic order $t$, $J=t^8$, $d=Jt$, with $B,K,\rho$ evaluated at $d$. For a prescribed nonempty $T\subseteq[t]$ of size $l$ consider the smaller task on an unknown order-$t$ Hadamard $D$. Return **one** signed integer vector $w$ supported inside $T$ with $|w_j|\le B$ and at least $\rho l/2$ nonzeros, together with $Dw$ exactly. Write $Q$ for its optimal worst deterministic depth, allowing all computation.

Place $J$ independent copies of this unknown task in the [Walsh direct sum](../h-geometry/amplification.md#the-direct-sum), whose entry at physical indices $(a,y),(b,j)$ is $W[a,b]D_b[y,j]$. Use $S=[J]\times T$, $x_1=1_S$, $P=\varnothing$. Answer every probe by the corresponding copy's adversary choosing the answer of greatest remaining optimal depth. Each probe loses at most one unit of depth in one copy. All surviving combinations are legal.

Discard candidates failing the first line of (1). Each remaining candidate has at least $\rho J/2$ blocks with at least $\rho l/2$ nonzeros. Suppose fewer than $\rho J/4$ copies have remaining depth zero. Then for each candidate there are at least $\rho J/4$ qualifying blocks where the vector $D_bv_b$ varies among survivors, since a fixed such vector would solve the smaller task. In each such block the range has width at least two in at least one inner row by integrality and parity.

Let $H$ be the least power of two at least $16K/\rho$. Partition by the first $\log_2 H$ outer block bits. For each candidate at least $\rho H/8$ cells contain at least $\rho J/(8H)$ of its variable qualifying blocks, by the size $J/H$ of a cell. Greedily assign a distinct such cell to every candidate. Some inner row has total width over the assigned cell at least
$$
                 2\rho J/(8Ht)>2B\sqrt{Jl}
$$
for large enough $t$. The ranges add by independence. Within that cell fix choices driving the absolute sum above the allowed peak. This can be done simultaneously for all the candidates. For any fixed inner row the sum over a cell is a signed average of the physical outputs, using just frequencies on the initial bits and character orthogonality. Thus this one completion defeats the list.

Consequently the request spends at least $\rho JQ/4$ probes, giving $Q=\widetilde O(t)$ uniformly in $T$. This is where even a very small inverse-polylogarithmic amount of progress buys information.

Choose a prime $p$ strictly larger than $B$ of polylogarithmic size, e.g. by Bertrand's postulate. For a nonzero residue vector modulo $p$ use the smaller task on its support. Some nonzero scalar multiple of $w$ agrees on at least $\rho/(2(p-1))$ of that support by pigeonholing the ratios. Subtract that multiple modulo $p$. Nothing outside the support changes. Iterating a polylogarithmic number of times gives an integer combination $y$ congruent to the target with known $Dy$. For an integer input $z$ of magnitude at most $U=t^{O(1)}$, repeat on $(z-y)/p$ and subsequent residuals. Once $p^k>2tU$, combine the $k$ known products by the powers of $p$ and recover $Dz$ uniquely from its residues and the bound $tU$. This is the [lifting step](levels.md#removing-the-signs-even-when-both-levels-are-odd) with a changing support. For partial signs $p=2$ suffices and every covered coordinate vanishes immediately.

## One weighted response, without learning a covariance

Fix $N\le 2m$ real vectors $f_i$ of norm at most one and a subprobability distribution $w_{ip}$ on outputs, both known. For a vector $a$ and direction $v$ write
$$
 \Delta(a,v)=(a^\top v)^2-\sum_j a_j^2 v_j^2 .
$$
On the currently allowed $S$, a call and verification give an admissible $v$ as in the first line of (1) such that, with $a_{ip}=A[p,:]\odot f_i$,
$$
 |a_{ip}^\top v|\le 2B\|f_{i,S}\|,\qquad
 \sum_{i,p} w_{ip}\Delta(a_{ip},v)\le 4\eta.                     \tag{2}
$$
Norms without subscripts are Euclidean. Omit zero restrictions, and if all are zero simply use ones on $S$.

For the construction put $b_i=\|f_{i,S}\|$, and round $d^2 f_{i,S}/b_i$ toward zero to $q_i$, padding by zeros. Put $\kappa=\eta/(B^2Nd\,d^4)$ and
$$
 n_{ip}=\left\lceil \frac{w_{ip}b_i^2}{\kappa d^4}\right\rceil .
$$
Use three copies of $2^j q_i$ at each base-four place $j$ up through the largest used place, always including the units place. Select output $p$ on as many copies there as the digit of $n_{ip}$ specifies. The largest count is at most $1+B^2Nd/\eta$. For sufficiently large $d$ this takes $O(N\log d)$ inputs of entry magnitudes at most $d^4$. If the length exceeds $d$, pay for the general [scan](../kh-sprint-2026-12-19/h1/scan.md) instead. This also handles $m>d$ and bounded widths.

Use exact products on $q_i\odot v$ for the at most $K$ eligible candidates to pick one satisfying (1). Multiplying the subtotal by $\kappa$ gives the weighted inequality for $A[p,:]\odot q_i/d^2$ with weights $\kappa d^4 n_{ip}$, right side at most $\eta(1+\eta/B^2)$. Replacing the weights by $w_{ip} b_i^2$ increases the left side by at most $\eta$, since the total excess weight is at most $\eta/B^2$ and the diagonal term is at most $B^2$. The projection on each normalized restriction changes by at most $B/d$ on undoing the rounding, and the diagonal term by at most $2B^2/d$. These errors in $\Delta$ cost less than $\eta$ at large widths, proving (2). The replies certify these bounds simultaneously on all remaining completions.

Keep the weights fixed. Start with any prescribed light set $J$ of coordinates. Use (2) at most $R$ times, each time removing its nonzero positions. The remaining count falls by a factor at most $1-\rho$ each time until none remain. Add zeros up to $R$ directions. Rescale each by $\sqrt R$. The resulting uniform average has
$$
  1\le\overline{v_j^2}\le B^2\quad(j\in J),\qquad
  \sum w_{ip}\overline{\Delta(a_{ip},v)}\le4R\eta,\qquad
  |a_{ip}^\top v|\le 2\sqrt R B\,\|f_{i,J}\| .                  \tag{3}
$$
The first fact holds because an assigned nonzero integer has magnitude at least one and appears once. This construction needs **no** inequality on every separate weighted square in the average.

## Spending one response in the walk

Use the [relative walk](converse.md#spending-the-products), with its $L,C,\beta,\lambda$, state $s$ and $M=2md$ current weights $W_{ip\sigma}$. Use its affine tests, written
$$
 a_{ip\sigma}=c/C=U_i+\sigma V_i\odot A[p,:],
 \qquad
 V_{ij}=\frac{t_{ij}(1-s_j^2)}{C(1-t_{ij}^2s_j^2)},\quad
 U_{ij}=-t_{ij}s_j V_{ij}.
$$
Here $|U_{ij}|+|V_{ij}|\le |u_{ij}|$. Take
$\zeta=\epsilon/(100RB^2)$. Read the columns
$H=\{j:\max_i |u_{ij}|>\zeta/\lambda\}$ and one row $r_0$, costing $\widetilde O(md)$ since $|H|\le m\lambda^2/\zeta^2$. Then $\|U_{i,J}\|\le\zeta$ for $J=H^c$.

On $J$ use (3) with vectors $V_i$ and $r_0\odot U_i$. The latter inputs have zero weights and give a bound on $|U_i^\top v|$ from row $r_0$. The desired weights on the former are
$$
          w^*_{ip}=\frac{W_{ip+}+W_{ip-}}{\sum_{i,p,\sigma}W_{ip\sigma}} .
$$
Compute a probability vector within $\zeta$ in $\ell_1$ by the paired cosh formula in the walk, rounding each atanh coefficient to a grid of denominator $\lceil10d/\zeta\rceil$ and using $m$ bounded products. The relative factors on the normalized weights lie in $[e^{-\zeta/5},e^{\zeta/5}]$.

Thus on the light list
$$
 \mathbb E_{ip\sigma\sim W}\overline{\Delta(a_{ip\sigma},v)}
       \le 4R\eta+5RB^2\zeta+15RB^2\zeta\le\epsilon.             \tag{4}
$$
Indeed each pure $V$ excess has magnitude at most $5RB^2$. Adding $U$ changes its square by at most $4RB^2(2\zeta+\zeta^2)$ and the diagonal term by at most $RB^2(2\zeta+\zeta^2)$.

For the heavy list apply [the fast direction construction](directions.md#the-task-within-one-step) at accuracy $\epsilon$ to the restricted tests with a circuit for the known columns and ones in the remaining columns. This costs $\widetilde O(md)$ as the circuit needs $O(d+d|H|)$ gates and the coefficients off $H$ are set to zero. Set the directions to zero there too. Its coordinate squares average at least $1-\epsilon$ on $H$, and each test has average excess at most $2\epsilon$, by subtracting the weighted coordinate squares. In the probe model this step could also use a search among full signs. Use a zero list of length one for an empty half.

Give each of the two lists probability $1/2$, using the uniform distribution inside each list, and multiply all directions by two. With this average,
$$
 \overline{v_j^2}\ge1,\qquad
 \mathbb E_{ip\sigma\sim W}\overline{Z^2-R_c}\le 6C^2\epsilon,
 \quad Z=c^\top v,\quad R_c=\sum_j c_j^2 v_j^2 .
$$
A known polylogarithmic $D\ge1$ bounds $|v_j|, |Z|,\sqrt{R_c}$ pointwise. For instance take $D=20C(1+B\sqrt R+\sqrt{g_H})$ with $g_H$ the heavy list length, by (3) and the heavy second moments.

Take a common upper bound on $D$ for the run, $h=(10^9 L D^3)^{-1}$ and $T=\lceil128L/h^2\rceil$. Use both orientations of every direction. The multiplier bound of the relative walk gives, averaging over orientation, at most $1+t+t^2$ with
$$
 t=h^2(Z^2-R_c)/2+h^3 D R_c,\qquad |t|\le h^2 D^2<1/2 .
$$
In the average for the full score $F$ the increase factor is at most
$$
 1+h^2(3C^2\epsilon+h D^3+h^2 D^4)
 \le 1+4\cdot10^{-8}h^2/L ,
$$
since $L\le L_*$ and $C\le 80\sqrt L$. The survival estimate needs only the lower coordinate bound. Thus the same [proposal comparisons and final rounding](converse.md#spending-the-products) apply with this $h,T$. The number of proposals, resolution of the rounding grids and all vector sizes have the required bounds. Each step costs $\widetilde O(md)$ in the respective model, counting all requests and checks. This proves the sufficient condition.

## What remains of the difficulty

For $d=4$, take the all-ones input, the first all-plus Walsh row selected, and $v=(1,1,0,0)$. Its excess on that row is $4-2=2$, even though its peak is only the input norm. Changing the second entry to $-1$ gives excess $-2$ at the same peak. A subsequent step can assign either orientation on the last two coordinates. It is the signed sum of **within-step** excesses that the walk uses. Concatenation could introduce cross terms.

Even an exact fast method of verifying (1) does not generate its candidates. A useful narrower target is to force small excess for the particular distributions of the relative walk, with a separate product hypothesis. In that setting (2) also works with real directions of polynomial grid precision if the assigned coordinates have magnitude at least one and all errors are budgeted. The product extraction above uses integrality essentially.
