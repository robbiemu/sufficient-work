# A sharp two-bit boundary even when the sender chooses the split

Suppose a sender knows all three scalar inputs, can redesign all real books, choose how to divide $b$ bits across the three indices **and** randomize its messages. Even this freedom need not produce a best code at a feasible budget. The threshold for this phenomenon is **two bits**. A matrix field wide enough to hold both products side by side has a [different joint-encoder result](bit-allocation.md).

The example below gives the entire budget curve. The same unbounded answer holds for separate senders, deterministic or randomized. We also give the exact capped solution by a one-variable calculation at every budget above an explicit cap size, including the two transition regions. This distinguishes the impossibility of a universal minimum from the difficulty of finding an optimizer.

## Model and answer

Use nonnegative target pairs $(X Y_1,X Y_2)$. Choose a fixed triple of finite real books with $r,h,q$ entries and $rhq\le 2^b$ before the draw. The message selects $u_i,v_j,w_l$ and predicts $u_i v_j,u_i w_l$. There is no decoder seed, remapping, per-draw side information or free change of books. The message may be packed into one index. All our constructions also fit when the fields cost separate rounded-up logarithms. A separate sender sees just its input. Common coins independent of the inputs are permitted. A joint sender sees all three inputs. Fix one of these models and whether it allows randomization. Denote mean squared errors by $D_1,D_2$ and impose $D_2\le B$.

For integer $b\ge2$, let
$$
 H=2^{b-1},\quad K=H-1,\quad N=H+1,\quad R=16H,\quad
 a_j=4R^j\quad(0\le j<K),\quad c=4R^K.
$$
Use $N$ equiprobable observations.

| Draw | $(X,Y_1,Y_2)$ | Targets |
|---|---|---|
| Zero | $(0,1,0)$ | $(0,0)$ |
| Low | $(1,c,0)$ | $(c,0)$ |
| High $j$ | $(4,R^j,1)$ | $(a_j,4)$ |

The large spacing is deliberate. The law depends on the rate. Divide all inputs and books by $c$ to fit the source in $[0,1]^3$, dividing the losses and budgets by $c^4$. This rescaling retains very different magnitudes. [Strict positivity of all target products](attainment.md#a-boundary-at-strict-positivity) restores existence for finite scalar laws.

Use **sum** units $L=ND_1$, $E=NB$ and $C=16K/H$ in the formulas.

| Second budget | Infimum of $L$ | Attained |
|---|---:|---|
| $E<0$ | infeasible | |
| $E=0$ | $8$ | yes |
| $0<E<C$ | $0$ | no |
| $E\ge C$ | $0$ | yes |

This holds even when optimizing the allocation. For example $b=2$ gives three draws with first targets $0,128,4$ and second targets $0,0,4$. The first minimum at zero budget is $8/3$. At $B=1$ the first infimum is zero with no minimizer. At $B=8/3$ both products meet the requested budgets with first error zero.

**One bit never suffices for this failure.** On any finite scalar law, even with signed targets, at most one of the books can have more than one word. With a variable weight index the attainable pair table has rank at most one, a closed condition. With one variable private index, one output is constant and the other is arbitrary, realized with weight 1. With zero bits both outputs are constant. For any sequence at bounded losses, pass to a convergent subsequence of encoding kernels in the fixed compact rule class, fixing the split first. Rows of positive limiting mass have bounded predictions. Extract their limiting pair table. Its rank or equality condition persists, and one can fill unused rows by copying a used row. The limiting kernel and table attain at most the limiting losses, since discarded terms were nonnegative. This proves existence whenever feasible and the sharp bit boundary.

## Three inexpensive witnesses

* With $(r,h,q)=(1,H,2)$, use a constant weight $A$ for $A^2\ge c$. First input 1 decodes to $2/A$, the other high inputs to $a_j/A$, and input $c$ to $c/A$. Decode the second input to 0 or $4/A$. This gives $(ND_1,ND_2)=(8,0)$. Any allocation with $q\ge2$ has $rh\le H$ first predictions for $H+1$ distinct first targets. Even assigning each to its nearest word, at least two must share a prediction. They differ by at least 4, costing at least 8 in total.
* With $(2,H,1)$ use weight $c/A$ on zero and low, $A$ on high, first words $A$ for the low input and $a_j/A$ for high inputs, and the common second word $4/A$. For $A^2\ge c$ the actual errors in sum units are $(16c^2/A^4,32c^2/A^4)$. This also uses first word $4/A$ on the zero event, where the input is 1.
* For the same $(2,H,1)$ use weight zero on zero and $A$ elsewhere, first words $c/A$ or $a_j/A$ and second word $4K/(HA)$. This gives $(0,C)$.

At budget zero, when $q=1$ the second word must be nonzero to produce 4 on high draws. Low therefore needs zero weight, costing $c^2$ in first loss. The first witness is optimal. The remaining issue is to exclude zero first loss strictly below $C$ at positive budgets. The capped answer proves the exclusion for all finite books by increasing the cap to include them.

## Exact solution for a prescribed cap

Bound the absolute value of every book entry by $A$. For this finite law and any nonnegative budget the feasible set is nonempty when $A^2\ge c$. Compactness gives a minimum. For the following **exact** formula it suffices to have
$$
 \delta=\frac{1}{100c},\qquad E_0=\delta^2/16,\qquad A^2\ge 100 c H/\delta .
$$
This is a conservative, input-only check. A smaller cap can use finite assignment and real polynomial optimization. The large threshold here does not assert that ordinary numerical word lengths meet it.

For $0\le E<C$ put
$$
 \alpha=\frac{K E}{16K-E},\qquad 0\le z\le \sqrt{\alpha/2}.
$$
Thus $0\le\alpha<1$. For deterministic senders take $\tau=1$. For randomized senders take the better of $\tau=1$ and
$$
              \tau_{\min}(z)=\frac{1+z^2-\alpha}{1-z^2}.
$$
Define
$$
 G_A(z,\tau)=\frac{16z^2}{1+z^2}+
  \min_{0\le m\le A^2}
  \left[\tau(c-zm)^2+(1-\tau)(c-m)^2\right].
$$
Use $m=\min\{A^2,c(1-\tau+\tau z)/(1-\tau+\tau z^2)\}$ when the denominator is positive and 0 otherwise. Then the best **sum** first loss is
$$
             \boxed{L_A(E)=\min\{8,\min_{z,\tau}G_A(z,\tau)\}.}
$$
At $E\ge C$ use the zero first witness. For rational inputs the calculation reduces to comparing endpoints and real polynomial roots. On each branch split at zeros of the denominator and at a change of clipping status. Check critical points of the remaining rational functions, treating constant intervals by their endpoints. The degrees are bounded independently of the number of draws. The value at the exceptional zero denominator is continuous by the bounded minimization. A fixed number of real arithmetic and bounded-degree root operations suffices after obtaining $K,c,E,A$, ignoring the bit cost of large rational numbers. Constructing and checking the books takes $O(H)$ arithmetic. The two candidate allocations store $H+3$ real entries each. Per draw they transmit exactly $b$ bits. The amplitude cap alone charges no precision.

**How to attain it.** Use $(2,H,1)$, weights $zA,A$, first words $m/A$ on low, $4/((1+z^2)A)$ on input 1 and $a_j/A$ on the remaining highs. The zero draw uses weight $zA$ and every high uses $A$. Low uses $zA$ with probability $\tau$ and $A$ otherwise. Its $X=1$ distinguishes it, so only the weight sender needs to randomize. Let
$$
       s=(1-\tau)+(1+\tau)z^2,\qquad
       y=\frac{4K}{K+s},\qquad w=y/A .
$$
Then the second sum loss is $(K+s)y^2-8Ky+16K=16Ks/(K+s)$. It is at most $E$ precisely when $s\le\alpha$. This is equivalent to the stated range for $z$ and $\tau_{\min}(z)\le\tau\le1$. The first loss is $G_A$. At fixed $z$ the minimized first loss is concave in $\tau$ by taking the infimum of affine functions. The two endpoints therefore suffice. All entries fit by the cap check.

## Converse including randomized and joint senders

Replacing each scalar word by its absolute value weakly improves both outputs' squared errors on these nonnegative targets. We may therefore use nonnegative words. Only a code beating 8 in sum first loss could improve the formula, so $q=1$. In proving necessity use an optimizer at the given cap. A stochastic message rule is a distribution over deterministic tables, by picking an entire table of messages in advance. The following argument uses that distribution to fix the **geometry of the books**. The final cost bounds will apply to the original stochastic choices.

### 1. Finding a representative table

First suppose $0\le E\le E_0$ and the optimizer has $L<8$. By averaging there is a deterministic table with every first absolute error below 3 and every second error in absolute value below $\delta$. Indeed the union of the two exceptional events has probability at most $8/9+1/16<1$.

Now suppose $E_0\le E<C$. The second inexpensive witness has second loss at most $E_0$ and first loss below $\delta^2/(8H)$ by the cap check. A deterministic table exists with every first absolute error below $\delta$ and total second squared loss below
$$
          C'=16(1-3/(4H)).
$$
The exceptional probabilities sum to at most $1/(8H)+C/C'<1$. All these statements concern the existence of a table using the very same books.

### 2. The messages are forced

In both ranges $r\ge2$. A constant second prediction has least sum error $32K/(K+2)>C'$, while both representatives have smaller error. In the small range this follows since $N\delta^2<C'$.

The $H$ positive first targets on either representative use distinct first private words.

* In the small range all high ratios (first prediction divided by second) for target $a_j$ lie between $(a_j-3)/(4+\delta)$ and $(a_j+3)/(4-\delta)$. These intervals are disjoint since $R\ge32$ and $a_0=4$. The low ratio is at least $(c-3)/\delta$ or infinite. Ratios are fixed by the first private word and the common nonzero second word.
* In the other range suppose two positive labels use the same first word. The ratio $\rho$ of their predicted first outputs, larger to smaller, is at least $R/2$ and equals their second-output ratio because the second word is nonzero. For two high targets their total squared second error is at least $16(\rho-1)^2/(1+\rho^2)$ by least squares. For the low and a high the low prediction is the larger one, so the bound is $16\rho^2/(1+\rho^2)$. Both exceed $C'$ since $\rho\ge8H$.

Thus $h\ge H$. The product limit $rhq\le2H$ forces exactly $(2,H,1)$. In what follows write $\mu,\nu$ for the smaller and larger weight words, and $z=\mu/\nu$ with $\nu>0$. A word denoted $v_j$ or $v_L$ is the one assigned to the corresponding positive label by the representative. All first private words are accounted for.

### 3. Eliminating the other message choices

In the **small range**, the two weights must give second predictions within $\delta$ of 0 and 4 respectively. Thus $0<z\le\delta/(4-\delta)$, the high first products $\nu v_j$ are within 3 of $a_j$ and $\mu v_L$ is within 3 of $c$. The wrong row for a high draw can produce only a number below $z(c+3)<1$ from the high words or a number within 3 of $c$ from the low word. Both are worse than its own first prediction. On the low draw the larger weight gives either a high prediction or $(\mu v_L)/z$, both worse. The smallest first word is $v_0$ because the intervals are separated. In the high row each high's own word is nearest by the gaps. Thus zero uses $\mu v_0$. Both errors weakly improve on every draw by switching to these deterministic assignments. This conclusion bounds the original stochastic rule too.

In the **other range**, the private word used for zero on the representative also occurs at a positive target. The same private word gives a first prediction below $\delta$ on zero and above $4-\delta$ at its positive target. This forces both weights to be used and gives
$$
       0\le z\le\delta/(4-\delta).
$$
At least one positive target therefore uses $\nu$, and $y=\nu w<8$ by the second-error bound. The smaller row gives $zy<1/H$. No high draw can use it since $4-\sqrt{C'}>1/H$. Consequently every high uses $\nu$, with $|y-4|<\sqrt{C'}$, and $\nu v_j$ is within $\delta$ of $a_j$. The low product uses either $\mu$ or $\nu$ on the representative.

* If low uses $\mu$, the same deterministic dominance as in the small range applies. For a high draw the second residual on $\nu$ is below $\sqrt{C'}<4-zy$. For low and zero the second prediction is smaller on $\mu$.
* If low uses $\nu$, all $\nu v$ are within $\delta$ of distinct positive labels. For each high its own large-row prediction is best in first loss since the small row has all predictions below 1. It also beats the small row in second loss. Zero minimizes both losses at $\mu v_0$. Low minimizes its first loss **within either row** at $v_L$, the largest private word. Its choice of row can trade one loss against the other. Keep the original probability $\tau$ of sending the smaller row there.

The observation about the zero draw also covers the case where all positive targets use the same row. No restriction on private-coin probabilities was used.

### 4. Finishing the lower bound

In all cases one can evaluate the resulting assignments using $y=\nu w$, $m=\nu v_L\le A^2$ and $z=\mu/\nu$. Optimizing the second sum over $y$ gives the necessary bound $s\le\alpha$ from the construction. The high-0 draw and zero share one first word. Writing $v=\nu v_0$, they contribute at least
$$
          \min_v (4-v)^2+z^2v^2=16z^2/(1+z^2).
$$
The other high contributions are nonnegative. The low draw gives the remaining quadratic in $G_A$. This proves the lower bound. The joint stochastic class supplies the lower bound for both randomized classes, and its deterministic restriction for both deterministic classes. The constructions are separate. To have $G_A=0$ one needs $z=0$ and $\tau=0$, impossible since $\alpha<1$. The positive minimum at every sufficiently large finite cap excludes exact first recovery by any finite real books below $C$.

## Two scales of the cap penalty

For each fixed $0<E<C$ the best first loss satisfies
$$
                 A^4 L_A(E)\longrightarrow16c^2 .
$$
Near zero and near the threshold the dependence on the budget matters.

**Near zero.** For $E\le E_0$ one may use just $\tau=1$ and the cost 8, even with randomization, by the small-range dominance proof. Thus the nonconstant part is
$$
 \min_{0\le z\le\sqrt{\alpha/2}}
 \frac{16z^2}{1+z^2}+(c-A^2 z)_+^2.
$$
For a positive budget the optimum is the smaller of the upper endpoint and the unique root in $(0,c/A^2)$ of
$$
             16z=A^2(c-A^2z)(1+z^2)^2 .
$$
The first term has positive second derivative on this small interval and the cost increases beyond it. In particular as $A^4 E\to d\in[0,\infty)$,
$$
 \lim L_A(E)=\min\{8,\ (c-\sqrt{d/32})_+^2\}.
$$
Indeed $A^2\sqrt{\alpha/2}\to\sqrt{d/32}$ and the scaled unconstrained minimizer tends to $c$. At $E=32c^2/A^4$ the upper endpoint already permits $z=c/A^2$ and $A^4L_A(E)\to16c^2$. Mere convergence of $A^4E$ to $32c^2$ need not suffice for this last scaled limit. For example $E=32(c-1/A)^2/A^4$ leaves a first residual at least $1/A-O(A^{-4})$ in magnitude.

**Near the other endpoint.** For $E_0\le E<C$ the deterministic branch with $\tau=1$ has value $(1+o(1))16c^2/A^4$ uniformly. Indeed one can take $z=c/A^2$, and any improving choice requires $z\ge(c-O(A^{-2}))/A^2$. With randomization the sharp uniform expression on the same interval is
$$
 L_A(E)=(1+o(1))\min\{16c^2/A^4,\ c^2(1-\alpha)\}.
$$
The second upper bound uses $z=0$ and $\tau=1-\alpha$. For any competitive choice on the $\tau_{\min}$ branch, $z=O(A^{-2})$ from the first fraction. Since $\alpha$ is bounded away from zero, $1-\tau_{\min}$ is bounded below as well. Removing the cap from the low quadratic gives the lower bound
$$
      c^2\tau_{\min}(1-\tau_{\min})
      \frac{(1-z)^2}{1-\tau_{\min}+\tau_{\min}z^2}
      \ \ge\ (1-o(1))c^2(1-\alpha).
$$
This proves the uniform statement. For fixed positive $E<E_0$ the same deterministic estimate follows once $z=c/A^2$ is permitted. The two-scale effect is caused by a rare change of **one input's** message in a fixed decoder. At every fixed cap there is a minimizer whenever feasible.

[Exact checks](check_scalar_rate.py) and [output](check_scalar_rate.txt) include the smallest law, both transition regions, a comparison with exhaustive assignment on small books, and a test of the constants in the split argument. General statements rely on the proof. Compare the fixed-field [nonattainment construction](attainment.md) and [exact faces](exact-faces.md). Here the low first target is deliberately larger than all the high first targets. This spacing excludes sharing one private word as a way of evading the result. The [published question](https://arxiv.org/html/2609.05641v1#S10) does not specify this particular information constraint.
