# An exact cut formula for a shared one-bit outer product

On a family with many **distinct** weight and input probabilities, a small directed graph determines the entire error curve. Both products have the same binary weight vector. At a fixed bit count the price of reuse can change at every input column. The derivation gives a lower bound for every joint rounding law and one uniform random draw attaining it.

The distinction from [the two-statistic flow](many-columns.md) is size. That flow can have exponentially many terminal states on this family. The graph below has only one vertex per low weight row and per column of the second product, plus two terminals. [General rational alphabets](pricing.md) admit a different polynomial algorithm at fixed inner width.

## Model and precheck

All matrices and words are real, with contraction width one. The stored vector consists of $m$ high values $p_i$ and $n$ lower values $q_a$. Input 1 has entries $r_j$ for $j=1,\ldots,J$ and input 2 has entries $s_l$ for $l=1,\ldots,L$. All four lists are nonempty. The predeclared grid for each value is $\{0,1\}$ with clipping to $[0,1]$ and a draw with mean the clipped value. Use identity transforms and a total of $m+n+J+L$ bits, counting the weight once. The encoder observes all sources and can correlate all draws. The decoder receives only the bits. No scale, random seed or other side information is needed. The target products precede clipping. Loss $D_t$ is expected **summed** squared error. We use the following unclipped case.

1. All values are in $(0,1)$. Set $h_i=1-p_i,\ k_a=1-q_a,\ c_j=1-r_j,\ e_l=1-s_l$ and $c=\max_j c_j$. Require
   $$
   c\le\min_i h_i,\qquad \max_i h_i\le\min_l e_l,\qquad
   \max_l e_l+c\le \min_a q_a,\qquad c\le\min_a k_a.
   $$
2. The first product prefers positive association in every entry. In the second, high rows prefer positive association and low rows prefer negative association. More precisely require all four arrays strictly positive,
   $$
   X_{ij}=2p_i r_j-1,\quad Y_{aj}=2q_a r_j-1,\quad
   Z_{il}=2p_i s_l-1,\quad W_{al}=1-2q_a s_l.
   $$
3. Write $Z_l=\sum_i Z_{il}$. Require
   $$
   X_{ij}\ \ge\ \Big(\sum_a Y_{aj}\Big)\max_l\frac{Z_{il}}{Z_l}
       \qquad\text{for every }i,j. \tag{1}
   $$
   This compares costs, without any rounding experiments. The scan takes $O((m+n)(J+L))$ arithmetic operations including the baseline below.

These conditions describe two bands of magnitudes, with inputs that shift which rows prefer the same bits. For example take $n=m$, arbitrary entries $p_i\in[.87,.89]$, $q_a\in[.60,.62]$, $r_j\in[.91,.94]$, $s_l\in[.60,.62]$. The tightest lower estimate for $X$ from these endpoints is $.5834$, while the right side in (1) is at most $.1656\cdot .1036/.044 < .390$. Perturbations and different numbers of columns are allowed. This is an analytical example. No prevalence on a trained network is assumed.

## The whole frontier

For an entry with marginal means $u,v$ define
$$
 b(u,v)=(uv)^2+(1-2uv)
 \begin{cases}
 \min(u,v)& 2uv>1,\\
 [u+v-1]_+&2uv\le1.
 \end{cases}
$$
Write $\beta_t$ for the sum of $b$ over product $t$. These are the separate entrywise floors by the extremal overlap of two events. For variables $0\le u_a,z_l\le c$ put
$$
 F(u)=\sum_{aj}Y_{aj}[c_j-u_a]_+,\qquad
 G(u,z)=\sum_l Z_l z_l+\sum_{al}W_{al}[u_a-z_l]_+ .
$$

**Theorem.** Budget $B<\beta_2$ is infeasible. Otherwise the minimum of $D_1$ with $D_2\le B$ is exactly
$$
 \boxed{\ \beta_1+\min_{u,z}\{ F(u)\ :\ G(u,z)\le B-\beta_2\}\ }. \tag{2}
$$
This is a finite linear program by adding epigraph variables. All minima are attained. Its lower boundary has at most $1+n\,|\{c_j\}|$ vertices, counting the two ends of the decreasing part. They can also be obtained by minimum cuts.

### Converse

For a realized bit write $H_i,K_a,C_j,E_l$ for the events that the respective bits of $p_i,q_a,r_j,s_l$ are **zero**. Their probabilities are $h_i,k_a,c_j,e_l$. Use the shortfalls
$$
 x_{ij}=\Pr(C_j\setminus H_i),\qquad y_{aj}=\Pr(C_j\setminus K_a),\qquad
 v_{il}=\Pr(H_i\setminus E_l),\qquad w_{al}=\Pr(K_a\cap E_l).
$$
The mass conditions give $c_j\le h_i,k_a$, $h_i\le e_l$ and $e_l+k_a\le1$. Expanding the bit losses therefore gives
$$
 D_1-\beta_1=\sum_{ij}X_{ij}x_{ij}+\sum_{aj}Y_{aj}y_{aj},\qquad
 D_2-\beta_2=\sum_{il}Z_{il}v_{il}+\sum_{al}W_{al}w_{al}.
$$
For every $i,a,j,l$ we have
$$
 x_{ij}+y_{aj}+v_{il}+w_{al}\ \ge\ c_j . \tag{3}
$$
Indeed, an outcome in $C_j$ avoiding the first two events lies in $H_i\cap K_a$, so must incur one of the other two.

Average (3) in $i$ with weights $Z_{il}/Z_l$. Set $\delta_j=\max_l\sum_i (Z_{il}/Z_l)x_{ij}$ and $\bar z_l=\sum_i (Z_{il}/Z_l)v_{il}$. By (1),
$$
 \sum_j\Big(\sum_aY_{aj}\Big)\delta_j\le \sum_{ij}X_{ij}x_{ij}.
$$
Take $u_a=\max_j[c_j-y_{aj}-\delta_j]_+$ and $z_l=\min(c,\bar z_l)$. Now $[c_j-u_a]_+\le y_{aj}+\delta_j$, and (3) gives $u_a\le \bar z_l+w_{al}$ for each $l$. Clamping $\bar z_l$ at $c$ retains the inequality. Thus $F\le D_1-\beta_1$ and $G\le D_2-\beta_2$. This proof used no independence or geometric restriction on the joint law.

### One attaining coupling

On a common uniform draw in $[0,1)$ take
$$
 H_i=[0,h_i),\quad C_j=[0,c_j),\quad
 K_a=[0,u_a)\ \cup\ [q_a+u_a,1),\quad
 E_l=[z_l,z_l+e_l).
$$
The precheck keeps the intervals valid, gives $H_i\supseteq C_j$ and keeps $E_l$ clear of every final interval of $K_a$ up to common endpoints. Hence
$$
 x_{ij}=0,\quad y_{aj}=[c_j-u_a]_+,\quad v_{il}=z_l,\quad
 w_{al}=[u_a-z_l]_+ .
$$
The four types of bit have exactly their prescribed means. In particular $u=z=0$ attains the second floor and $u_a=c$ for all $a$ attains the first floor with enough budget. The feasible set in (2) is compact. For rational inputs and budget an optimal basic solution has rational coordinates. The encoder can sort the endpoints and sample the resulting finite distribution exactly with a variable number of fair bits. The construction uses the common random draw only at the encoder. Fixed bits for **sampling** would be another restriction.

## Why a small cut suffices

For a price $\lambda>0$ minimize $F+\lambda G$. Use the level sets $u_a\ge t$ and $z_l\ge t$ for $0<t\le c$. At each level put $A_a(t)=\sum_{j:c_j\ge t}Y_{aj}$. Make the following directed graph.

| Arc | Capacity |
|---|---:|
| source to row $a$ | $A_a(t)$ |
| row $a$ to column $l$ | $\lambda W_{al}$ |
| column $l$ to sink | $\lambda Z_l$ |

Membership on the source side means membership in the corresponding level set. The cut capacity integrated in $t$ equals $F+\lambda G$, because the length with $u_a\ge t>z_l$ is exactly $[u_a-z_l]_+$. In particular the integral of the minimum capacities is a lower bound.

Divide by $\lambda$. Only source capacities vary. The **largest** minimizing source side shrinks as any source capacities decrease. Here is a proof including ties. For cuts with interior sets $P,Q$, the sum of the internal and sink costs on $P,Q$ is at least their sum on $P\cup Q,P\cap Q$ by checking one directed arc at a time. If $P$ uses the higher source capacities and $Q$ the lower, using $P\cup Q$ for the higher and $P\cap Q$ for the lower cannot increase the sum of source costs either. For minimizers both replacements must therefore minimize. Taking equal parameters proves that the largest minimizer exists by union. Taking the largest minimizer for the higher capacities proves the claimed containment.

Thus for fixed $\lambda$ one may choose nested minimizing cuts as $t$ increases, constant on each of the $d=|\{c_j\}|$ intervals. Set each coordinate to the length of its membership. This attains the integrated bound. At each fixed interval the largest minimizer shrinks also as $\lambda$ increases. For a given set of rows the column $l$ is included exactly when the sum of $W_{al}$ over included rows is at least $Z_l$, independent of $\lambda$. Consequently each interval can change at most $n$ times. Between changes the same loss pair is optimal. One-sided limits at zero and infinity give the two efficient endpoints. The attainable loss set is a polygon, being the image of all joint laws on a finite support with fixed marginals. Each efficient vertex is uniquely optimal on some open interval of positive prices (including the single-point case). This proves the vertex count and permits interpolation between adjacent attaining laws. Interpolated *expectations* need not be realized losses on individual draws.

For an exact rational enumeration, get the endpoints by lexicographic optimization. On a chord joining two candidate vertices minimize the linear form with positive weights normal to the chord. If its value equals the chord's, that segment is optimal. Otherwise insert an endpoint of the minimizing face strictly below the chord, then recurse on the two subchords. Ties may be resolved by minimizing the second loss on the optimal face. These operations use ordinary rational linear programming in (2), or the cuts above with limiting prices. In the latter implementation the largest minimizing cuts give the **smallest** first loss on a supporting face, since they make every $u_a$ as large as possible. At the second-loss minimum use $u=z=0$. At the first-loss minimum take all $u_a=c$ and minimize $G$ over $z$.

This takes $O(1+nd)$ supporting calls. Each cut call for a price uses $d$ graphs of $n+L+2$ vertices and $n+nL+L$ arcs, with source capacities obtained by sorted suffix sums. Flow conservation and a matching cut capacity certify a computed minimum. A rational flow can be found by shortest augmenting paths in polynomial time. Alternatively a dual solution of (2) directly verifies a single budget. These are encoder costs. There is no measured reduction in the cost of decoding or multiplying.

### The count is sharp

Take $m=8n$, $L=1$ and arbitrary values in the displayed bands with distinct $r_j$. Then $Z_1\ge .352n>\sum_a W_{a1}$. In minimizing $G$ at fixed $u$ one can take $z_1=0$, giving $G=\sum_a W_{a1}u_a$. For each $a$ the consecutive segments of $u_a$ save first loss per unit second loss in the amounts $A_a(t)/W_{a1}$. They are strictly decreasing as the level increases. Allocating budget by descending saving, allowing the last segment to be fractional, is optimal by exchange. Each ratio is strictly increasing in $q_a$ because its numerator is positive and strictly increasing and its denominator is positive and strictly decreasing. At each new row only finitely many choices of $q_a$ cause a tie with previous ratios. Distinct rational choices avoiding all ties give $nJ$ changes and $1+nJ$ vertices.

The high rows can simultaneously use $p_i=.88+2^{-i-8}$ for $1\le i\le m$. Even restricting the high decoded bits to the same nontrivial count, say $\lfloor m/2\rfloor$, gives $\binom m{\lfloor m/2\rfloor}$ different values of the state $U^\top A$ of the [flow](many-columns.md) with the other rows fixed. The binary fractional parts are distinct. This comparison concerns the size of a particular representation.

## Five bits and a failure

Take one row of each kind with $p=.9,q=.6$, first inputs $.90,.95$, and one second input $.6$. Then $Z=.08<W=.28$ so the cheapest choice has $z=u$. The curve in **excess** loss coordinates $(D_2-\beta_2,D_1-\beta_1)$ joins
$$
 (0,.015),\qquad (.004,.004),\qquad (.008,0).
$$
For a second excess of $.002$, take $u=z=.025$. Loss above the first floor is $.08(.10-.025)+.14(.05-.025)=.0095$. The cut construction and (3) rule out any better joint rounding. At the floor of either product, enforcing the other floor is impossible.

Condition (1) matters. With $p=.9$, two lower rows of $.8$, one first input $.9$ and one second input $.6$ the other conditions all hold. The proposed formula at $B=\beta_2$ forces $u=z=0$ and predicts a first excess of $.088$. In fact $.062$ suffices. Place $H=[0,.1)$, both $K=[.4,.6)$, $E=[0,.4)$ and $C=[.4,.5)$. This keeps the second shortfalls zero and has $x=.1,y=0$ for both lower comparisons. It is optimal there since $x+y_a\ge .1$ for each $a$ and $.62<2\cdot .44$. Extending the small cut formula past the dominance test would need to allow first-product loss on the high row too.

Run `python3.11 -B check_cuts.py` and compare with [the saved transcript](check_cuts.txt). The script uses rational arithmetic, including verification of lower bounds on all bit outcomes of small cases. The construction depends on the entrywise means alone being fixed. An independent sampler, oblivious stored weights for unseen inputs or a hard per-draw budget changes the feasible set.
