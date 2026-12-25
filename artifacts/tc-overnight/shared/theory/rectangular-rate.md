# Positive shared products with a freely allocated rate

A joint sender may inspect **all inputs**, choose any allocation of a fixed total rate, use arbitrary stochastic encoding and redesign all decoder words for the distribution. There can still be a feasible budget with **no best code**, even with strictly positive sources and full-rank second products. The inner dimension here is two. [A sufficiently wide shared matrix](bit-allocation.md#joint-access) admits a best code for every finite source in this joint model.

## Contract and exact answers

Use fixed public books of $r$ matrices $U$ of shape $3\times2$, $h$ columns $v$ of height two and $q$ matrices $W$ of shape $2\times3$. On each draw three indices give **the same** shared word for $Uv$ and $UW$. Allow $rhq\le 2^b$, including packed triples, singleton fields and unused entries. A code has one allocation and one set of finite real books across all draws. There is no decoder randomization, side information, refitting on the draw, per-product transform or postprocessing. Magnitude, precision and storage are separate from the index rate. Use mean squared Euclidean and Frobenius errors $D_1,D_2$ on the two products. The first objective is minimized under $D_2\le B$. Each answer below applies also to separate senders, each observing only their own input, with or without input-independent shared coins, and to deterministic encoders in either class.

For **each integer $b\ge3$**, let $p=2^{b-2}$, $\delta=1/100$. The finite source below has $2p$ equally probable draws. All its inputs are strictly positive. Its two products have ranks one and two on every draw. With $B_*=2\delta^2/p$ the whole answer is

| Budget | First infimum | Attained |
|---|---:|---|
| $B<0$ | infeasible | |
| $0\le B<B_*$ | $0$ | no |
| $B\ge B_*$ | $0$ | yes |

The least **packed alphabet capacity** $rhq$ for approaching simultaneous zero is $4p$. The least for achieving it is $6p$. Thus one more bit always suffices and is necessary, even with separately rounded field lengths. Two or fewer bits cannot exhibit an unattained **simultaneous zero** for any finite source with these shapes, nonzero first products and rank-two second products.

For the original $b$ bits, let $F_A(B)$ be the minimum when all entries must lie in $[-A,A]$. It exists at every feasible budget. Uniformly on $0\le B<B_*$ for fixed $p$,
$$
   F_A(B)=\frac{(\delta-\sqrt{pB/2})^2}{5p A^4}
                   (1+O_p(A^{-2})) .
$$
All budgets $B\ge0$ are feasible for sufficiently large $A$, with $F_A(B)=0$ for $B\ge B_*$. These cap results concern signed real entries. Finite representation costs more than imposing a bound on their magnitude.

## A source with two types of request

Write $g=(1,1,1)^\top$, $c=(-1,0,1)^\top$, $z=2g+c$, $t=(3,3,20)^\top$ and $e=(0,0,1)^\top$. Set
$$
 a=(1,2),\quad s=(1,3),\quad
 P=\begin{pmatrix}1&2\\1&3\end{pmatrix},\quad f_j=P_{:j},
 \qquad
 N=\begin{pmatrix}1&0&1\\0&1&1\end{pmatrix}.
$$
For $1\le i<p$ put $x_i=(1,1,2+i/p)^\top$, $y=(1,2,1)^\top$, $H_i=[x_i\ y]$. Use the following targets, $j=1,2$.

| Draw | First product $F$ | Second product $S$ |
|---|---|---|
| $L_j$ | $a_j g$ | $gt^\top+\delta c e^\top$ |
| $H_{ij}$ | $H_i f_j$ | $H_i N$ |

The low products on the first task are parallel. The $2(p-1)$ high products are pairwise nonparallel. Their first two coordinates are $(2,3)$ or $(5,8)$ and the last coordinate distinguishes $i$. All $2p$ first products are distinct.

These targets are actual products $XY_1,XY_2$. Use preliminary inputs
$$
 \left([g\ z],\,a_j(1,0)^\top,\,
 \begin{pmatrix}t^\top-2\delta e^\top\\ \delta e^\top\end{pmatrix}\right),
 \qquad (H_i,f_j,N).
$$
Right-multiply the first input by $E^{-1}$ and left-multiply both other inputs by $E$, where $E$ has diagonal 1 and off-diagonal $1/10$. This leaves the targets unchanged. Every input entry is then strictly positive, bounded above and bounded away from zero independently of $p$. The low and high types are distinguishable by the second private input. The four first private inputs are distinct. Each matrix input identifies its group. Every construction below therefore works locally.

### Approaching the answer

Use $(r,h,q)=(p,2,2)$. Retain the high matrices $H_i$, the first book $P$ and the high private matrix $N$. Use low words
$$
   U_0=[g\ \epsilon z],\qquad
   W_0=\begin{pmatrix}t^\top-2\delta e^\top\\
                              (\delta/\epsilon)e^\top\end{pmatrix}.
$$
All second outputs are exact. The low first offsets are $\epsilon s_j z$, so $D_1=70\epsilon^2/p$. The approaching books can even be strictly positive by the same change using off-diagonal $\epsilon/10$ for $0<\epsilon\le1$. For $B=B_*$ use $U_0=[g\ 0]$ and $W_0$ with rows $t^\top$ and zero. Now all first products are exact and the two low second offsets are $-\delta c e^\top$.

## Why no other assignment can avoid the cut

Call a prediction close if **each entry** differs by less than $1/40$. The following three exclusions concern the predicted products. They do not require continuity of the encoder, any bounds on the factors or any chosen normalization.

1. A close low second product and a close high second product cannot share a private matrix $W$. Otherwise all their rows lie in one plane. The first two high rows and the middle low row are too close to the rows of $M_1$ below.
2. Close predictions of a type-1 high draw and a type-2 high draw cannot share **both** $v$ and $W$, even with different matrix words. Take the first column and the first two second columns of the combined outputs. Stack rows 1 and 2 of the former draw and row 1 of the latter. This gives a perturbation of $M_2$.
3. A close low first product and a close high second product cannot share $U$. Divide the low first column by $a_j$. It and the first two high second columns would belong to one plane. In high, high, low order they perturb $M_3(u)$ with $u=2+i/p$.

$$
 M_1=\begin{pmatrix}1&1&2\\1&2&3\\3&3&20\end{pmatrix},
 \quad M_2=\begin{pmatrix}2&1&1\\3&1&2\\5&1&1\end{pmatrix},
 \quad M_3(u)=\begin{pmatrix}1&1&1\\1&2&1\\u&1&1\end{pmatrix}.
$$
These nominal matrices have inverse maximum absolute row sum at most $5$ for $2\le u\le3$. For $M_3$, solving for the first coordinate uses the difference of the last and first observations divided by $u-1$, and solving for the second uses the second minus the first. The perturbation has maximum absolute row sum below $3/40$, so each perturbed matrix is invertible by the norm inequality. Sharing would require rank at most two.

Suppose $D_1=0$ and $D_2<B_*$. Take a used message of minimum second loss per draw with exact first output. Its second residual has norm less than $\sqrt{2p B_*}=2\delta<1/40$. This extraction also works for randomized local encoders because the following lower bound allows arbitrary joint assignments.

* The first cells $(U,v)$ number at least $2p$. The first exclusion forces $q\ge2$. Hence $q=2$, $rh=2p$ and **every** first cell is occupied exactly once. The two second words separate the lows and highs.
* By the second exclusion, the two high types use disjoint first words, so $h\ge2$. By the third, every matrix row used for a low contains only lows. It has $h$ occupied cells. There are just two lows, so $h=2$, $r=p$ and both lows use the same matrix.
* Each high matrix uses both first words. The resulting first products are independent, forcing those words to form a basis. The low matrix maps this basis onto the line of $g$. Every second prediction there is columnwise on the line. The two squared residuals are at least $2\delta^2$ each since $g^\top c=0$. This costs $B_*$ on average.

This proves the whole budget table. In particular the case $b=3$ needs just four draws and has $B_*=1/10000$.

## The exact price of more messages

For any sequence approaching simultaneous zero, every draw admits arbitrarily close predictions. The separation of the finitely many first targets and the first exclusion already force $rh\ge2p$ and $q\ge2$. For **exact** simultaneous zero, at least $p$ matrix words are needed, since the $p$ distinct column spaces of the second products have dimension two. Indeed the high planes are distinct because $x_i-x_{i'}$ is a nonzero multiple of $e$ and no high plane contains $e$. The low plane contains $g$ and no high plane does.

If $h=1$, then $r\ge 2p$, and $q\ge3$ by the first two exclusions. If $h\ge3$, then $rhq\ge6p$. For $h=2$ it remains to exclude $q=2$ **even with more shared words**. Every low uses the same $W$, of row rank two because its product has rank two. Thus the product fixes $U$ uniquely on the low draws, by multiplying on the right by a right inverse. The two low first products force the two first words to be parallel since this $U$ is injective. The same uniqueness on any one high group requires independent first words, a contradiction.

Capacity $6p$ suffices. Use $(p,3,2)$, first words $e_1,2e_1,e_2$ in dimension two, the preliminary low matrix and low private matrix from the source, and high matrices $H_i P$ with high private matrix $P^{-1}N$. The high draws use $e_1,e_2$.

### Why three bits is sharp for this rank class

Suppose any finite source with nonzero first products and rank-two second products of these shapes admits simultaneous approximation. Fix a split along a subsequence. An observation has a message with both predictions converging to its targets. For local randomized codes choose a deterministic local realization with total loss no larger than its mean. Pass to a fixed assignment by finiteness. Only used words matter.

Form the bipartite graph of matrix index $i$ and second index $l$, with one edge per used pair $(i,l)$. In each component independently change basis so two fixed rows of a root matrix $U_i$ are the identity. Choose those rows by a nonzero minor of an incident limiting product. All neighbors $W_l$ converge to full-row-rank limits by reading those rows. The incident products determine their other matrices by right inversion on a fixed nonsingular minor, giving full-column-rank limits. Continue along a spanning tree by left and right inversion. Every first vector used in this component now has a finite nonzero limit by left inversion of an incident $U_i$. This statement uses the component's own change of coordinates on the vector.

When $r=1$ or $q=1$ there is only one component, so these limits realize all products. When $h=1$ a component has just one nonzero first vector to align. Use a fixed invertible change in each limiting component taking that vector to the same $e_1$, preserving all products. The exact decoder retains the original assignments. This covers every split with a singleton. Under a packed budget through two bits some field is a singleton. The argument is for simultaneous zero. It makes no assertion about arbitrary positive minima at two bits.

## Sharp price of bounding every entry

Fix $p$ and $0\le B<B_*$. Write $\rho=\delta-\sqrt{p B/2}$, so $0<\rho\le\delta$. The constants in what follows can depend on $p$ but are uniform as $\rho\downarrow0$. Compactness of the books and of the finite encoder classes gives a minimum whenever feasible.

### Upper bound

Let $\sigma=7/5$, so $\|s-\sigma a\|^2=1/5$. For large $A$ take $\lambda=\rho/(A^2-200)$ and use the original high words and first book with
$$
   U_0=[g-\lambda\sigma c\ \ \lambda c],\qquad
   W_0=\begin{pmatrix}t^\top\\
                       \sigma t^\top+(\rho/\lambda)e^\top\end{pmatrix}.
$$
The low second predictions are $gt^\top+\rho c e^\top$. The low first offsets are $\lambda(s_j-\sigma a_j)c$. Thus $D_2=B$ and $D_1=\lambda^2/(5p)$.

Right-multiply the shared matrices by $A G$ and left-multiply both private books by its inverse, using
$$
   G=\begin{pmatrix}1/8&-1/8\\7/16&9/16\end{pmatrix},
   \qquad G^{-1}=\begin{pmatrix}9/2&1\\-7/2&1\end{pmatrix}.
$$
A high matrix row $(u,v)$ becomes $A(v/2\pm (u-v/2)/8)$. The second row gives $(A,A)$ and the others have slack. The low matrix has slack for large $A$. For the only growing private column the common addition $A^2-200$ to the two coordinates before division by $A$ leaves room for the fixed terms, of magnitude at most $118$. Thus the stated cap holds.

### Matching lower bound

Consider any optimum. The upper bound implies $D_1=O_p(\rho^2 A^{-4})$. For each draw retain a message with first error in norm at most $\sqrt{2pD_1}$ and then, at this same first cell, choose the best second word. First targets have fixed positive separation. To justify a small second cost without assuming deterministic encoding, first use a coarser selection. On each draw discard messages whose first error in norm exceeds $A^{-1}$. Their conditional probability is $O_p(\rho^2 A^{-2})$. Among the remainder choose a message minimizing the second error. Each such second residual has norm at most
$$
      \sqrt{2pB/(1-O_p(\rho^2 A^{-2}))}<1/40
$$
for large $A$. Hence $q\ge2$, and all $rh=2p$ first cells are occupied, one per target. The coarse and the closer selection necessarily have the same first cells. Any other first cell incurs at least a fixed positive first loss. Its total conditional probability on each draw is therefore $O_p(D_1)$.

Now take the nearest second prediction at each designated first cell, whether or not used. Write $w=1-O_p(D_1)>0$ for a common lower bound on the conditional probability of the designated first cell. These second predictions have average loss at most $B/w$ and are close. The three exclusions apply exactly as above. After permuting labels, both lows use the same $U_0$ and second word $W_0$, so
$$
   \|U_0 W_0-S_L\|_F\le\sqrt{pB/w},
   \qquad
   |c^\top U_0 W_0 e/2|\ge\rho-O_p(D_1).
$$

Let $V$ be the actual first book, ordering its two columns by the low draws. With any high shared word $U_H$, set
$$
    \ell=g^\top U_0V/3,\qquad n=c^\top U_0V/2,\qquad v=e_2^\top U_H V .
$$
All designated first errors are $O_p(\rho/A^2)$. We have $\ell=a+O_p(\rho/A^2)$ and $n=O_p(\rho/A^2)$. The high types use different first words, so $v$ equals either $(3,8)$ or $(8,3)$ up to that error. Its distance from the span of $\ell$ is at least $2/\sqrt5-O_p(\rho/A^2)$, by taking determinants. In particular $V$ is invertible and
$$
  n=\alpha\ell+\beta v,\qquad
  |\alpha|+|\beta|=O_p(\rho/A^2).
$$
Cancelling $V$ and applying the relation to $W_0 e$ bounds the contribution from $\alpha$ by $O_p(\rho/A^2)$, since $U_0 W_0$ is bounded. The remaining contribution is at most $2A^2|\beta|$ by the entrywise cap on **both** books. Thus
$$
    |\beta|\ge\frac{\rho}{2 A^2}(1-O_p(A^{-2})).
$$
Project the two low first errors onto $c$, then project $n$ off $\ell$ in the two-column index space. This gives
$$
  D_1\ge \frac{w}{p}\|n\|^2
       \ge\frac{w}{p}|\beta|^2(2/\sqrt5-O_p(\rho/A^2))^2
       \ge\frac{\rho^2}{5p A^4}(1-O_p(A^{-2})).
$$
This proves the uniform claim, including arbitrarily small positive $\rho$.

## Reproduction and scope

The [rational replay](check_rectangular_rate.py) checks the perturbed-minor constants, source identities, field counts, additional-word solution and capped constructions. Run `python3.11 -B check_rectangular_rate.py` in this directory and compare with the [transcript](check_rectangular_rate.txt). The proofs above give the universal quantifiers.

For a given law here, checking the displayed identities, constructing books and evaluating both errors take $O(p)$ arithmetic, with $6p+16$ real decoder entries for the original allocation and two more for the exact solution. This omits the cost of recognizing the law from unlabeled data and the bit complexity of the reals. The examples vary with rate. They concern an existence claim over all finite sources, with no estimate of prevalence among deployed models. The [W4A8 experiment](../../reports/shared.md) fixes representable reconstructions and so asks a different computational question.
