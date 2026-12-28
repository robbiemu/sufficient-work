# A coupling for one extra row

The application is [simultaneous attainment at rank width](README.md). The following lemma constructs one law for the common random coefficients. It is fixed before seeing the number, signs or entries of the columns to be rounded against them.

## Statement

Let $x\in[-1,1]^k$. There is a random $U$ obtained by adjacent unbiased rounding of $x$ to the ternary grid, with this property. Given any finite family of columns $y$ satisfying
$$
                      \|y\|_2^2+(x^\top y)^2\le1,                   \tag{1}
$$
one can round each one to $V$ on the same grid with the same scalar rules such that
$$
 \mathbb E(U^\top V)=x^\top y,\qquad
 U^\top V\in\{\lfloor x^\top y\rfloor,\lceil x^\top y\rceil\}
 \quad\text{almost surely}.
$$
The same draw of $U$ works for every column. No independence of the operands is promised. The construction permits the conditional laws of the input columns to be sampled separately given $U$.

## A law on subsets

Put $a_i=|x_i|$, draw active bits $W_i$ of means $a_i$ and set $U_i=\operatorname{sign}(x_i)W_i$. Specify the probability of at least one hit on every set $J$ as
$$
 g\left(\sum_{i\in J} t_i\right),\qquad
 g(u)=\sqrt{u/(1+u)},\qquad t_i=\frac{a_i^2}{1-a_i^2}.             \tag{2}
$$
A unit mean means an always active bit. Use $g(\infty)=1$. A zero mean is always inactive.

To verify the law, write $f=1-g$. On positive arguments
$$
           g'(u)=\tfrac12 u^{-1/2}(1+u)^{-3/2}.
$$
The derivatives of both positive factors alternate in sign, so $(-1)^j f^{(j)}\ge0$ at every order by the product rule. For a proposed exact hit set $C$, inclusion-exclusion gives its probability by applying the operators $F(u)\mapsto F(u)-F(u+t_i)$, $i\in C$, to $f$ at $u=\sum_{i\notin C}t_i$. It is nonnegative by integrating the signed derivative, including at zero by continuity. Summing over $C$ restores $f(0)=1$ and the no-hit probabilities by cancellation. Deterministic bits can be handled separately. In particular the required singleton probabilities hold.

Two disjoint sets have positively correlated hit indicators. Indeed $f(u+v)\ge f(u)f(v)$ since
$$
             1/f(u)=\sqrt{1+u}(\sqrt{1+u}+\sqrt u)
$$
is submultiplicative under addition. Use $\sqrt{1+u+v}\le\sqrt{1+u}\sqrt{1+v}$ and $\sqrt{u+v}\le\sqrt u+\sqrt v$. The same covariance holds for hits as for no hits.

## Flow test for one column

Let $z_i=|y_i|$ and place indices into $P,N$ by the sign of $x_i y_i$, with zeros arbitrary. To compensate for $s=x^\top y$, add a special always active index with $a_*=1,z_*=|s|$ on the opposite side of its sign, either side if zero. We have
$$
             \sum_P a_i z_i=\sum_N a_i z_i,\qquad
             \sum_{P\cup N} z_i^2\le1.                             \tag{3}
$$
For every original index we must select a bit of mean $z_i$, then restore the sign of $y_i$. Demand that in each outcome the **active and selected** counts on $P$ and $N$ agree, including the special index. The signed sum on the original indices then equals the special selected bit times $\operatorname{sign}s$ almost surely. At $s=0$ the special bit is zero. This is the desired rounded output.

For index $i$ its total active and selected mass must lie between
$$
          l_i=(z_i+a_i-1)_+,\qquad u_i=\min(z_i,a_i).
$$
A flow with these bounds suffices. Use a single vertex $o$, the index vertices, and one vertex for each positive-probability state $w$ of $W$. Direct edges $o\to P$ and $N\to o$ with the stated intervals. For each active index in state $w$ add an edge $P\to w$ or $w\to N$ as appropriate, with capacity $\Pr(W=w)$ and lower bound zero. Seek a circulation.

For each state divide its incident flows by its probability. These are conditional selection probabilities in the unit cube with equal sums across the two sides. Such a point is a mixture of balanced binary choices. A vertex cannot have two fractional entries because of a signed two-coordinate perturbation, or just one by integrality of the sum difference. Fill any leftover marginal $z_i$ minus the active selected mass when $W_i=0$. The lower bound ensures it fits and the upper bound ensures it is nonnegative. Omit zero-probability cases.

The circulation exists if and only if for every $A\subseteq P$, $B\subseteq N$, and also with the roles reversed,
$$
 l(A)-u(N\setminus B)\le \mathbb E\min(X,Y),
 \qquad X=\sum_{i\in A}W_i,\quad Y=\sum_{j\in B}W_j .                \tag{4}
$$
Here set arguments denote sums. Indeed the lower capacity entering any set not containing $o$ must not exceed its outgoing upper capacity. Put the vertices $A,N\setminus B$ inside the set. Putting each state on its cheaper side contributes its probability times the smaller count. The complementary cuts interchange roles. Sufficiency is the ordinary bounded-circulation criterion obtained by first sending the lower bounds, then balancing the vertex deficits using a source and sink and applying max-flow min-cut.

## Bounding the required cut

One may remove every $i$ with $l_i=0$ from $A$ since this leaves the left side unchanged and can only reduce the right. The empty case follows. Put
$$
 m=|A|,\quad S=\sum_A a_i,\quad \delta=m-S,\quad
 R=\sum_B a_i^2,\quad
 D=\sum_A(1-a_i)^2 .
$$
The left side of (4) equals $\sum_A z_i-\delta-u(N\setminus B)$. For $0\le\lambda\le1$, use (3) to subtract $\lambda\sum_A a_i z_i$ and add at most $\lambda\sum_N a_i z_i$. Outside $B$ use $u_i\ge a_i z_i$. Cauchy–Schwarz gives
$$
 l(A)-u(N\setminus B)+\delta
 \le \sum_A(1-\lambda a_i)z_i+\lambda\sum_B a_j z_j
 \le\left(\sum_A(1-\lambda a_i)^2+\lambda^2R\right)^{1/2}.           \tag{5}
$$
We prove that for some such $\lambda$ this last bound is at most $\delta+\mathbb E\min(X,Y)$.

### Two or more vertices in $A$

Partition $B$ into $m$ bins in decreasing order of $a_j^2$, putting the next item in a bin of least current total. Let $R_i$ be a bin total. If the bin has at least two items, its last squared weight $d$ is at most $R_i/2$ and its preceding total is at most $(R-d)/m$. Thus $R_i\le 2R/(m+1)$. Its hit probability by (2) is at least $\sqrt{R_i/(1+R_i)}$. Since
$$
           R_i(1+R_i)\le R(1+R/m)
$$
by $2/(m+1)\le1$ and $4/(m+1)^2\le1/m$, this probability is at least $R_i/\sqrt{R(1+R/m)}$ when $R>0$. A singleton has probability $\sqrt{R_i}$, also sufficient. The expected number of hit bins $K$ is consequently at least
$$
                  H=\sqrt{mR/(m+R)},
$$
including $R=0$. Pointwise $\min(X,Y)\ge XK/m$. Positive correlation between each singleton in $A$ and each bin in $B$ gives $\mathbb E\min(X,Y)\ge SH/m$.

Write $h=H/m$ and choose $\lambda=m/(m+R)=1-mh^2$. The squared bound in (5) is
$$
             H^2+2\lambda(1-\lambda)\delta+\lambda^2D .
$$
The desired upper bound is $H+(1-h)\delta=\delta+SH/m$. Subtracting the squared expression from its square gives at least
$$
 \delta\left[2mh(1-h-h\lambda)+
                   \min\{0,(1-h)^2-\lambda^2\}\right],             \tag{6}
$$
using $D\le\min(\delta,\delta^2)$. If $h\ge1/m$ then $1-h\ge\lambda$ so (6) is nonnegative. Otherwise the bracket is
$$
               h\big(2m-2-(2m-1)h+m^2h^3\big)\ge0
$$
since $m\ge2$ and $h<1/m$. This proves all these cuts.

### One vertex in $A$

Put $a=a_i$, $\delta=1-a$. Unit and zero cases follow by limits. Now the desired upper bound $\delta+\mathbb E\min(X,Y)$ equals one minus the probability that $i$ is active and $B$ has no hit. With $t=a^2/(1-a^2)$ this is at least
$$
                     1+g(R)-g(R+t)                                \tag{7}
$$
since $\sum_B t_j\ge R$ and $g$ is concave.

If $a^2+R\ge a$, choose $\lambda=a/(a^2+R)$. Then the bound in (5) is $\sqrt{R/(a^2+R)}$. To see it is at most (7), subtract $g(R)$ and rationalize. After canceling $1-a^2$ we need
$$
 \frac{\sqrt R}{\sqrt{a^2+R}\sqrt{1+R}(\sqrt{a^2+R}+\sqrt{1+R})}
 \le
 \frac1{\sqrt{1+(1-a^2)R}
        (\sqrt{1+(1-a^2)R}+\sqrt{a^2+(1-a^2)R})}.
$$
This holds term by term.

Otherwise take $\lambda=1$. Put $v=g(R)$. Since $g(R+t)^2\le a^2+v^2$, it suffices that
$$
                 \sqrt{a^2+v^2}+\sqrt{(1-a)^2+R}\le1+v .            \tag{8}
$$
For fixed $R$, the left side is convex in $a$. On $R\le a(1-a)$ check only the two endpoints where $R=a(1-a)$. There the second radical is $\sqrt{1-a}=b$. We have
$$
 v\ge ab,\qquad
 \sqrt{a^2+v^2}-v
 \le a(\sqrt{1+b^2}-b)\le \frac a{1+b}=1-b .
$$
The first inequality uses $a(1+a(1-a))\le1$, the second uses monotonicity in $v$ and the third uses $\sqrt{1+b^2}\ge1$. This gives (8). All cuts pass, completing the proof.
