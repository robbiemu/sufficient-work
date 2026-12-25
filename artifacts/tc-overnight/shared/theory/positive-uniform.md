# Uniform cap estimates up to the budget cutoff

For the [positive-vector family](positive-vectors.md), the leading term holds with a **relative** error bound over the entire interval below the cutoff. This includes budgets arbitrarily close to either endpoint. With two first-private words, joint encoding always lowers the cutoff and has a second way to approach it. How much faster it can do so depends on the multiplicities of the first labels.

## Statement

Keep the fixed integers $p,h,q\ge2$, the exact law and the [contract](positive-vectors.md#contract). The $N=h(p+q-2)$ draws have equal probabilities. The decoder multiplies one shared $2\times2$ word by one of $h$ first and one of $q$ second private vectors. The books are fixed per code, with arbitrary real precision and every entry bounded in absolute value by $A$. Local encoders can share input-independent randomness. Joint encoders can use arbitrary stochastic kernels. There is no random selection of decoder books. The losses are mean squared Euclidean errors.

Let $F_A(B)$ be the minimum first loss with second loss at most $B$. Use $a,b,r=b-a\langle a,b\rangle/\|a\|^2$ and the low multiplier set $\mathcal L$ from the family. Put
$$
 \Phi(t)=\frac{h}{2N}\sum_{\ell\in\mathcal L}(\ell-t)_+^2,\qquad
 B_0=\Phi(0),\qquad \theta_B=\min\{t\ge0:\Phi(t)\le B\},
$$
$$
 \kappa=\frac{9(q-1)}{2N}\|r\|^2,\qquad K(B)=\kappa\theta_B^2.
$$
A pure first table puts all low labels in a single row. Every other table is mixed. For joint encoding at $h=2$, let $C=B_{\rm mix}$ be the [least second loss at an exact mixed first table](positive-vectors.md#what-changing-assignments-can-do). Then $0<C<B_0$. For every other case set $C=B_0$.

For $0\le B<C$ define
$$
 M_A(B)=
 \begin{cases}
 \min\{K(B)/A^4,\ (C-B)^2/H^2\} &\text{joint and }h=2,\\
 K(B)/A^4 &\text{otherwise}.
 \end{cases}
$$
The constant $H$ defined below is strictly positive. There are finite constants $a_0,c_1,c_2>0$ depending on the fixed law and encoder class such that for every $A\ge a_0$,
$$
 \boxed{(1-c_1/A^2)M_A(B)\ \le\ F_A(B)\ \le\ (1+c_2/A^2)M_A(B)\qquad(0\le B<C).} \tag{1}
$$
For the same sufficiently large caps $F_A(B)=0$ for every $B\ge C$. Negative budgets are infeasible. No uniformity in growing field sizes is assumed.

### The mixed constant and ties

Here $h=2$. Each mixed first table assigns all $2p$ distinct first labels to cells $(i,j)$. Write $P_i^*$ for the matrix with its row's two target vectors as columns. For an assignment of second indices to draws, define $G(P)$ as the least mean second loss with those indices and row matrices $P_i$, optimizing the second words. Use the first words $e_1,e_2$. Each $P_i^*$ is invertible. All used second words are uniquely determined by ordinary least squares near $P^*$. Let $m_{ij}$ be the number of draws for that cell, equal to $q-1$ for low labels and $1$ for high labels. Write $g_{ij}$ for the two-coordinate gradient of $G$ in column $j$ of $P_i$ at $P^*$. If draw $\omega$ uses optimal second word $W_\omega$ and has second target $C_{2\omega}$, the normal equations give
$$
 g_{ij}=\frac2N\sum_{\omega:\,i(\omega)=i}(P_i^*W_\omega-C_{2\omega})(W_\omega)_j .
$$

Take **all** mixed first tables and deterministic second assignments attaining $G(P^*)=C$. Set
$$
 H^2=N\max_{G(P^*)=C}\ \sum_{i,j}\frac{\|g_{ij}\|^2}{m_{ij}} . \tag{2}
$$
The maximum handles ties among different second assignments or first tables. Using an unweighted sum would charge only one draw for perturbing a low label. At a tie between the two terms of $M_A$, either construction gives the stated relative accuracy.

For example, for $p=h=2$ one obtains

| $q$ | $C$ | $H^2$ |
| ---: | ---: | ---: |
| 2 | $1565/7252$ | $4455805000/5959274797$ |
| 3 | $7085/43512$ | $26969723434375/55564278207228$ |

For $q=2$ here, $K(B)=9(1-\sqrt B)^2/10$. With $B=C-\tau/A^2$, $A^4F_A(B)$ tends to $\min\{K(C),\tau^2/H^2\}$ for fixed $\tau\ge0$. The crossover $H\sqrt{K(C)}$ lies between $0.439248$ and $0.439249$. At $B=C$ an exact mixed code works. For gaps $0<C-B=o(A^{-2})$ the leading loss is $(C-B)^2/H^2$, even if the gap goes to zero faster than every power of $A^{-1}$.

## Proof of the uniform estimate

We use the [rank and assignment argument](positive-vectors.md#what-changing-assignments-can-do) and the [projection inequality and book identity](positive-vectors.md#pure-assignments-and-the-cap-converse) for this law. The strict cutoff comparison and $H>0$ are proved below.

### Filling both capped entries of the high product

Start from the [sharp local construction](positive-vectors.md#two-approaching-codes). Keep its preliminary matrices and vectors as functions of $\lambda$, including the zero quotient at $\theta_B=0$. For $A\ge8$ use
$$
 \lambda=\frac{3\theta_B}{A^2-18},\qquad
 D=A\begin{pmatrix}1/2&-1/2\\1/12&1/4\end{pmatrix}.
$$
As before the actual matrices are $Q_iD$ and the vectors are transformed by $D^{-1}$. The high second physical row $(1,6)D=(A,A)$ reaches both entry bounds exactly. The high first physical row after division by $A$ is $(3/4+t_i/2,1/4-t_i/2)$. In the low matrix the absolute entries divided by $A$ are bounded by $1/2+\lambda(s/2+1/4)/2<1$, where $s=\langle a,b\rangle/\|a\|^2\le3/2$.

The inverse sends $(x,y)^\top$ to the two coordinates $(x+6y\pm2x)/(2A)$. The first private words use $x\le2,y\le3$ and the high second word uses $(0,1)$. For the low second words $x=3\ell/2\le3$ and $y=sx+\min(\ell,\theta_B)/\lambda$. Their absolute numerators are at most
$$
 (3+6s)3+2(A^2-18)\le2A^2 .
$$
Thus every entry fits. For example, at $p=h=q=2$, $A=8$, $B=0$, the high second row is $(8,8)$ and the loss is $9/(10\cdot46^2)$ with exact second output.

The products are unchanged by the basis choice. Substituting the new $\lambda$ gives $D_2=B$ for $0\le B\le B_0$ and $D_1=K(B)/(A^2-18)^2$. Hence for $d=\sqrt{F_A(B)}$,
$$
 d\le \frac{\sqrt{\kappa}\,\theta_B}{A^2-18}=O(A^{-2}).
$$

### Controlling random cell choices

All constants below can depend on the fixed law. If $\delta>0$ is the minimum separation between first labels, each label has a cell within $\sqrt N d$, and these cells exhaust the table for large $A$. At each draw the probability of any other cell is bounded by
$$
 u=\frac{N d^2}{(\delta-\sqrt N d)^2}=O(d^2).
$$
For each draw choose a nearest second word on its designated row. Its mean loss across draws is at most $B/(1-u)$, so each of these predictions stays bounded. This comparison can relax local rules for a lower bound. It does not require any lower bound on the nonzero probabilities. Locality forces a pure assignment by the common low row marginal. For $h\ge3$ the mixed rank exclusion applies uniformly because the number of first tables is finite and the rank constraint is closed.

### Pure tables

Use the notation of the projection argument. The two lists $a',x'$ differ from $a,x$ by $O(d)$, where $\operatorname{dist}(x,\operatorname{span}a)\ge6\|r\|>0$. The low transverse list $y'$ has norm $O(d)$. Thus the coefficients in $y'=\alpha a'+\beta x'$ are both $O(d)$ by uniform independence. The projection argument gives
$$
 d^2\ \ge\ (1-u)\frac{q-1}{2N}\beta^2(6\|r\|-O(d))^2 .
$$
The book identity (3) there bounds each designated low transverse prediction in absolute value by $T=2A^2|\beta|+c d$ for a fixed $c$. Indeed the term in $\alpha$ uses a bounded low prediction, while the term in $\beta$ uses a missing high product with two summands bounded by $A^2$. Consequently $B\ge(1-u)\Phi(T)$.

The function $\sqrt{\Phi}$ decreases at speed at least $\sqrt{h/(2N)}$ on $[0,2]$. At a differentiable point before $2$, the absolute derivative is this factor times the ratio of the one-norm to the Euclidean norm of $((\ell-t)_+)_\ell$. Continuity gives the bound across knots. If $T<\theta_B$, then
$$
 \sqrt{\Phi(T)}-\sqrt B\le \sqrt B\,((1-u)^{-1/2}-1)=O(d^2).
$$
It follows in every case that
$$
 \theta_B\le T+O(d^2)
 \le \frac{A^2 d}{\sqrt{\kappa}}\big(1+O(d)+O(A^{-2})\big).
$$
This proves the lower estimate for the pure term, including $B=0$. The upper one follows from $(1-18/A^2)^{-2}=1+O(A^{-2})$. In particular this argument remains relative as $\theta_B$ tends to zero. At a pure cutoff, $K(B)\sim\kappa[N/(h\sum_\ell\ell)]^2(B_0-B)^2$ from below.

### Mixed tables

Let $h=2$ with joint encoding. Near a mixed first table, the realized first prediction matrices $P_i$ are invertible. Absorbing the first book into the row matrices normalizes the first words to $e_1,e_2$. We use this coordinate change only for a lower bound where the transformed entry caps can be relaxed. With $\Delta=P-P^*$,
$$
 d^2\ge (1-u)\|\Delta\|_m^2,\qquad
 \|\Delta\|_m^2=\frac1N\sum_{ij}m_{ij}\|\Delta_{ij}\|^2 .
$$
The nearest second choices satisfy $G(P)\le B+O(d^2)$. There are finitely many tables and assignments. The used-word normal matrices are positive definite near their centers $P^*$, so the functions $G$ are smooth with uniformly bounded second derivatives there. By the finite gap from the minimum to any strictly larger center value, only choices with $G(P^*)=C$ remain possible for large $A$. Taylor expansion and weighted Cauchy–Schwarz give
$$
 C-B\le H\|\Delta\|_m+O(d^2)\le H d+O(d^2).
$$
As $d=O(A^{-2})$, this proves the relative lower estimate for the mixed term. More generally, even a mixed baseline tied at $B_0$ would be excluded below it for large caps. Such a baseline would require $B_0-B=O(d)$, while the multiplier $\ell=2$ gives $B_0-B\ge h\theta_B/N$ and $d=O(\theta_B/A^2)$.

For the matching upper bound choose a maximizer of (2) and keep its optimal second words $W_\omega$ fixed. Set
$$
 E_{ij}=-\frac{N g_{ij}}{m_{ij}H^2},\qquad P=P^*+tE .
$$
The derivative through the optimal second words vanishes by their normal equations. Hence the fixed-word derivative in direction $E$ is $-1$. The losses on this code are exactly
$$
 D_1=t^2/H^2,\qquad D_2=C-t+Rt^2,\qquad R=\frac1N\sum_\omega\|E_{i(\omega)}W_\omega\|^2 .
$$
If the mixed term is minimal or tied, the gap $\gamma=C-B$ is $O(A^{-2})$. Taking $t=2\gamma/(1+\sqrt{1-4R\gamma})$ gives $D_2=B$ and $t=\gamma(1+O(\gamma))$. All the books remain bounded and fit for large $A$. This gives relative upper error $O(A^{-2})$ on this branch. Combining the two branches proves (1). At and above each cutoff use the finite exact first code at the cutoff.

## Why the joint cutoff is always strictly lower for two first words

Here and below $h=2$. Write $m=q-1$ and $S=\{1+j/m:1\le j\le m\}$. Each of the two rows containing a low label must predict the second targets $c z$ for $c\in S\cup\{3\}$. All other rows have just the multiplier $3$. The pure comparison value is $NB_0=\sum_{c\in S}c^2$. Write the first labels as
$$
 L_a=a(1,1)^\top,\qquad
 H_{1,t}=(4+t,7)^\top,\qquad H_{2,t}=(11+2t,20)^\top,\qquad a=1,2 ,
$$
where the shifts are those in the family and include $0$. Specify a row by its two first columns and use the coordinate unit vectors for first words. Unmentioned shift pairs stay together in rows $[H_{1,t},H_{2,t}]$ and use the single second word $(-2,1)^\top$, giving $3z$ exactly. The following costs are **sums** over draws.

* For $q=2,p=2$, or $q\in\{3,4\}$ with any $p$, take $[L_1,H_{2,0}]$ and $[H_{1,0},L_2]$. Put $w=(3/4,3/20)^\top$ and $v=(9/20,4/15)^\top$. Use $w$ for the low targets on the first row and the high target on the second. Use $v$ for the remaining targets in these two rows. The respective costs for $q=2,3,4$ are $3313/3600,\ 829/240,\ 23557/3600$, below $4,\ 25/4,\ 77/9$.
* For $q=2,p\ge3$, use $t=t_2$ and rows $[L_1,H_{1,0}]$, $[L_2,H_{1,t}]$, $[H_{2,0},H_{2,t}]$. Use $(-2,1)^\top$ for the first row's low target and $(-3/5,9/10)^\top$ elsewhere in these three rows. The cost is $381/100+9t/5+81t^2/10<4$.
* For $q\ge5$, use $[L_1,H_{1,0}]$ and $[L_2,H_{2,0}]$. On each of these invertible rows take separate second words for the low centroid and $3z$. Including the spare word for the other rows uses at most five words. The cost is $10(m^2-1)/(12m)<m<NB_0$.

These witnesses show $C<B_0$. Positivity follows from the [mixed support argument](positive-vectors.md#what-changing-assignments-can-do).

## Why a minimizing mixed assignment has a nonzero gradient available

Suppose every minimizing assignment has zero gradient. Fix one. Every selected second word is nearest on its draw, since reassigning a draw is allowed. In each row with only high labels, use the same nearest word on both draws, breaking any tie this way. The assignment is still optimal with the same used words wherever retained. Its gradient still vanishes by assumption.

### Stationarity would force disjoint words

Write $P_i=P_i^*$ and denote a selected second word by $w$. No used word can be zero, since the right side in its normal equations sums positive vectors $cP_i^\top z$. A zero gradient in row $i$ means
$$
 \sum_{d\text{ in row }i}(P_i w_d-c_d z)w_d^\top=0 .
$$
Multiplying on the left by $(2,-1)$ and on the right by $P_i^\top(2,-1)^\top$ gives a sum of squares. Every selected prediction is therefore some scalar times $z$. In each high-only row the common word predicts $3z$ exactly by the same gradient equation.

Write a column in the basis $(g,z)$ as $(x,y)$, with $g=(1,1)^\top$. A low column has $(a,0)$, and a high column has
$$
 x=a(1+2t),\qquad y=6a-3-at=(13a-6-x)/2 .
$$
All $x$ are positive. A word mapping to the line through $z$ has coordinates of opposite signs with ratio fixed by the two $x$ values.

Suppose a word is shared by the two rows containing lows. For these rows the vectors $P_i^\top z$ are independent. If the low slots differ, their larger entries are in opposite slots. If the low slots coincide, the high $x$ in the row of $L_2$ must be twice the high $x$ in the row of $L_1$, to annihilate the same word. This requires high types $2$ and $1$ respectively with the same shift. The high $y$ ratio $(9-2t)/(3-t)$ is at least three. Thus the high entries of $P_i^\top z$, equal to $3x+5y$, cannot have ratio two as the low entries do.

The shared word's normal equation now forces its prediction multiplier in each row to equal the mean of the multipliers assigned there. Indeed high-only rows contribute zero residual, and the two independent $P_i^\top z$ have coefficients equal to sums of scalar residuals. These means lie in $[1+1/m,3]$. Opposite low slots would give opposite signs. Identical low slots would give a ratio at least three. Both are impossible. Thus the two rows containing lows use disjoint words, and the same normal equation forces every prediction in either row to be a centroid.

A high-only row cannot share any of those words either. Put the low column first in a row with low amplitude $a_L$ and high type $a_H$ at shift $t$. A selected word is a positive multiple of $(-R,1)^\top$ with $R=(a_H/a_L)(1+2t)$. In a sharing high-only row the ratio $x_2/x_1$ would equal $R$. The high types there must satisfy $a_2/a_1=a_H/a_L$, since the possible unshifted ratios $1/2,1,2$ stay separated for shifts in $[0,1/100)$. Consequently
$$
 y_2-Ry_1=\frac{13}{2}(a_2-Ra_1)+3(R-1)
 \le 3(R-1)<6a_H-3-a_Ht .
$$
The last strict inequality uses $R\le a_H(1+2t)$ and $7t<3$. The high-only prediction would have a smaller multiplier than a centroid at most three, contradicting its required multiplier three.

### Disjoint words waste a slot

The two rows with low labels would have positive word counts whose sum is at most $q-\mathbf1_{\{p>2\}}$. For $q=2$ this is impossible when $p>2$, and otherwise one word per row costs $5$ in total. For $q=3$ at least one row gets one word and costs $35/6$ by itself. The explicit witnesses above are cheaper.

For $q\ge4$, enlarge the counts if needed to $k\le k'$ summing to $q-\mathbf1_{\{p>2\}}$. Let $V(j)$ be the least scalar squared error sum for $S\cup\{3\}$ with $j$ centers. Write $V_-(j)$ for the same minimum after removing the **smallest** point $1+1/m$, and $U(j)$ for the minimum after removing $3$. The two rows together cost at least $5(V(k)+V(k'))$ since $\|z\|^2=5$. Put $\eta=1/m$. We claim
$$
 V(k)>V_-(k)+\eta^2,\qquad V(k')=U(k'-1).
$$

For the first inequality, $k\le\lfloor(m+1)/2\rfloor$. If an optimal clustering has a group of size $s\ge3$, remove that group's smallest point. Its distance to the group mean was at least $(s-1)\eta/2$ by spacing. Refitting saves at least $s(s-1)\eta^2/4>\eta^2$ because the saving is $s/(s-1)$ times the squared distance to the old mean. If every group has size at most two then all are pairs by counting. Remove the smaller point of the pair containing $3$, saving at least $1/2>\eta^2$.

In either case we removed some point of $S$. To obtain the set defining $V_-(k)$, shift each surviving point below the deleted one up by $\eta$. All pairwise distances weakly decrease. The squared error about a group mean is the sum of squared pairwise distances over unordered pairs divided by the group size. Thus this shift and refitting cannot increase the cost.

For the second equality $k'\ge\lceil m/2\rceil$, so $k'-1\ge m/4$ for $m\ge3$. Split $S$ into $k'-1$ consecutive groups of size at most four. Their total squared error about their means is at most $5/(4m)<1/2$, using $s(s^2-1)\eta^2/12$ per group of size $s$. A cluster containing $3$ and another point would already cost at least $1/2$. Thus $3$ has a singleton cluster.

Finally take rows $[L_1,H_{1,0}]$ and $[L_2,H_{2,0}]$. The shared second word $(-1,1)^\top/3$ gives $z$ on the first and $3z$ on the second. Use it for multiplier $1+\eta$ on the first row and for $3$ on the second. Since the rows are invertible, use $k$ further words to fit the first row's remaining targets, including $3$, and $k'-1$ for the second row's low targets. Other rows, if any, use the one reserved word $(-2,1)^\top$. This uses at most $q$ words. Its total cost
$$
 5\big(\eta^2+V_-(k)+U(k'-1)\big)<5\big(V(k)+V(k')\big)
$$
contradicts minimality. This proves $H>0$.

## Checks and scope

The [exact Python check](check_positive_uniform.py) verifies the new capped books, strict witnesses, aligned directions, both scalar inequalities on finite ranges, and the inverse estimate at knots and near both endpoints. It enumerates the mixed tables and second partitions for five small sizes up to row and word relabeling. The weighted gradient and the fixed-word perturbation identities are checked with rational arithmetic. Compare the [transcript](check_positive_uniform.txt) by running in this directory

    OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B check_positive_uniform.py | cmp - check_positive_uniform.txt

The uniform bounds and the general positivity argument rely on the proofs. This concerns the stated family with fixed shared-product books. The [broader GF question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remains open. A further question is to compute the next coefficient on the pure branch at a fixed budget below the cutoff.
