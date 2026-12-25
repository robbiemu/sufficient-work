# C4 supplement · Arbitrary nonempty finite scalar codebooks

This is a proposed mathematical extension for question `c6996cc8-c36b-422c-881b-dab42beecb1e`. It needs independent review. The result `b1d6efdb-b98d-4098-ade7-bac0da903949` and its associated Lean theorem impose stronger hypotheses on the books. The evidence revision is `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. The extension keeps the manuscript's real inner changes of basis and deterministic scalar rounding model.

## A sharp bound and an attaining transform

Let $A,B\subset\mathbb R$ be finite and nonempty. Fix nearest-point maps $Q_A,Q_B$ on the whole real line, with arbitrary deterministic tie choices, applied entrywise. Let $a,b\in\mathbb R^k$, $k\ge 1$, and $c=a^\top b$. For an invertible real $k\times k$ matrix $G$ write
$$
x^\top=a^\top G,\qquad y=G^{-1}b,\qquad
D(G)=(Q_A(x)^\top Q_B(y)-c)^2 .
$$
In particular $x^\top y=c$. Define
$$
A_a=\begin{cases}A&a\ne0,\\ \{Q_A(0)\}&a=0,\end{cases}
\quad
B_b=\begin{cases}B&b\ne0,\\ \{Q_B(0)\}&b=0,\end{cases}
\qquad
S_k(U,V)=\left\{\sum_{i=1}^k u_i v_i:u_i\in U,\ v_i\in V\right\}.
$$
Here $a=0$ means the entire vector vanishes.

**Theorem.** Every gauge has loss at least the value below, and the construction in the proof attains it.
$$
\min_{G\in\mathrm{GL}(k,\mathbb R)}D(G)
=\operatorname{dist}(c,S_k(A_a,B_b))^2 .
$$
Thus $k,A,B,c$ and the two vector zero indicators suffice. The value is independent of how nearest ties are broken.

**Orbit fact.** A proposed pair $(x,y)$ is attainable exactly when $x^\top y=c$, $x=0\iff a=0$, and $y=0\iff b=0$. Necessity follows from invertibility. To construct $G$, map a basis of the source space to a basis of the target space as follows.

* If $a=x=0$ and $b,y$ are nonzero, extend $y$ and $b$ to bases, matching $y$ to $b$. If both also vanish, use the identity.
* Otherwise $a,x$ are nonzero. For $c\ne0$, match $y$ to $b$ and send a basis of $\ker x^\top$ to one of $\ker a^\top$. Both extended lists are bases since the row evaluations on their first vectors are $c\ne0$.
* For $a,x\ne0$ and $c=0$, match bases of the same two kernels. If $y,b$ are nonzero, begin those kernel bases with $y,b$ respectively. If both vanish there is no constraint on the kernel bases. Complete each basis by a vector on which the corresponding row takes value one, and match these last vectors.

In each case $Gy=b$ and $a^\top G=x^\top$ by evaluation on the chosen basis. With the two basis matrices $P,R$ in source and target order, take $G=RP^{-1}$.

**Proof of the theorem.** Every decoded output lies in $S_k(A_a,B_b)$ because a zero factor remains zero. For attainment choose any nearest sum $z$ and an associated code pair $(\alpha,\beta)$.

1. If $a=b=0$, the only output is $kQ_A(0)Q_B(0)$. Use $G=I$. If $a=0$ and $b\ne0$, set $x=0$ and take $y=\beta$ when $\beta\ne0$. If $\beta=0$, then $0\in B$ and we can use $y=\eta e_1$ with $0<\eta<\tfrac12\min_{v\in B\setminus\{0\}}|v|$ (take $\eta=1$ for $B=\{0\}$). This still rounds to $\beta$. The orbit fact realizes the pair and its decoded value is $z$. The case $b=0$, $a\ne0$ exchanges sides.
2. Now both vectors are nonzero. If either book is $\{0\}$, every decoded output is zero and $I$ attains the bound for any $c$. If $c=0$ and $0\in A$, take $G=tI$ for $t>0$ small enough to round every coordinate of $ta$ to zero. Such a $t$ exists by finiteness as in step 1. If $c=0$ and $0\in B$, the same argument works with $G=t^{-1}I$. In either case the minimum is zero.
3. In the remaining cases both books have nonzero points. If $\alpha=\beta=0$, replace $\beta_1$ by a nonzero code without changing $z$. When some $\beta_j\ne0$, set
   $$
   y=\beta,\quad x_i=\alpha_i\ (i\ne j),\quad
   x_j=\alpha_j+\frac{c-z}{\beta_j}.
   $$
   If $\beta=0$, use the same construction with sides exchanged and a nonzero $\alpha_j$. In the displayed case $x^\top y=c$. Code centers round uniquely to themselves, so
   $$
   |Q_A(x)^\top Q_B(y)-c|
   =|\beta_j|\,|Q_A(x_j)-x_j|
   \le|\beta_j|\,|\alpha_j-x_j|=|z-c|.
   $$
   The exchanged case gives the same bound. For $c\ne0$ both repaired vectors are automatically nonzero. If $c=0$, neither book contains zero in this remaining case. Orthogonality of two nonzero inputs forces $k\ge2$. At least one untouched code on the repaired side is nonzero, and the other side consists of nonzero codes. Thus the orbit fact applies here too. The lower bound forces equality, including at a midpoint or beyond an endpoint.

When one vector vanishes, $c=0$ and the only possible tie dependence in the formula comes from $Q_A(0)$ or $Q_B(0)$. Their magnitudes are independent of the tie choice, which suffices after squaring. With both factors nonzero the formula contains no quantizer choices. This proves the claim.

If a book contains zero, the ordinary $S_k(A,B)$ formula holds for all inputs. Indeed, when any input vanishes both distances are then zero. When neither vanishes the two sets coincide.

### Why the zero indicators matter

Use $k=2$, $A=\{-2,1\}$ and $B=\{-3/2,1,2\}$. Let $u=(-2,1)^\top$, $v=(1,2)^\top$. The following four inputs have $c=0$ and the same two books. All relevant optima can be checked without the theorem.

| $a$ | $b$ | Attaining $G$ | Rounded value | Minimum loss |
|---|---|---|---:|---:|
| $0$ | $0$ | $I$ | $2$ | $4$ |
| $0$ | $v$ | $\operatorname{diag}(1,-4/3)$ | $-1/2$ | $1/4$ |
| $u$ | $0$ | $I$ | $-1$ | $1$ |
| $u$ | $v$ | $I$ | $0$ | $0$ |

Both books round zero uniquely to one. With a zero row the other side's two codes have sum of minimum absolute value $1/2$. With a zero column the row code sum has minimum absolute value $1$. With both vectors zero the output is fixed. With both nonzero the supplied code centers already give the exact contraction. Thus the ordinary sumset lower bound of zero can be strict even with no tie.

## Exact optimization over positive diagonal matrices

For each coordinate form a finite set $P_i$ of rounded products by the following construction. Let $M_A,M_B$ be the midpoints of consecutive points of the ordered books. Define $T_i$ from the positive values of
$$
m/a_i\quad(m\in M_A,\ a_i\ne0),\qquad
b_i/n\quad(n\in M_B,\ b_i\ne0,\ n\ne0).
$$
Evaluate $Q_A(t a_i)Q_B(b_i/t)$ at **every point** of $T_i$ and at one point of every component of $(0,\infty)\setminus T_i$. Retain the products as $P_i$ and a witness scale for each. One may use half the smallest threshold, twice the largest, and the intervening arithmetic means. If $T_i$ is empty use $t=1$.

**Proposition.** For positive diagonal $G$, the attainable outputs form the full sum $P_1+\cdots+P_k=\{\sum_i p_i:p_i\in P_i\}$. The exact minimum of $D$ is the squared distance from $c$ to this sum. Choose a representation of a nearest sum and use the recorded scales of its terms on the diagonal.

**Proof.** A nonconstant coordinate crosses a finite nearest-cell boundary only at a listed positive threshold. A constant zero coordinate has the same fixed rounded value for all positive scales, even when zero itself is a midpoint. Hence both rounded coordinates are constant on each open component. Including the thresholds handles simultaneous changes and all deterministic tie rules. This exhausts the channel possibilities. The scales can be chosen independently, proving both inclusion directions and attainment.

For fixed quantizers, the multiset of $(\operatorname{sgn}a_i,\operatorname{sgn}b_i,a_i b_i)$, using $\operatorname{sgn}0=0$, suffices. Two pairs with the same triple differ by a positive scaling and its reciprocal. When $a_i\ne0$ use the ratio of the two left entries. For a zero left and nonzero right use the inverse ratio of the right entries. If both vanish use one. A permutation does not change the sum.

* Even with both books $\{-1,0,1\}$ and ties toward zero, $k,A,B,c$ and the zero indicators do not suffice. For $a=(1,1,1)^\top$, compare $b=(3/4,0,0)^\top$ and $b'=(1/4,1/4,1/4)^\top$. Both have $c=3/4$. For these nonnegative inputs a channel can contribute one exactly when both transformed entries exceed $1/2$. Only the first input allows one, so the minima are $1/16$ and $9/16$. If both ties at $1/2$ go up, a channel with product $1/4$ can contribute one at the single threshold where both transformed entries equal $1/2$. The second minimum becomes $1/16$.
* Even the signed products alone can fail on asymmetric books. With $A=B=\{0,1\}$ and $k=1$, $(1,1)$ and $(-1,-1)$ have product one. Positive scales preserve both signs. Their diagonal minima are zero and one respectively.

All claims here are for a single real scalar contraction on fixed books and exact arithmetic. They allow saturation and charge no cost to find, communicate or apply a gauge. They give no matrix, adaptive-range, sketch cost or encoder-rate theorem. The accompanying rational checks illustrate the constructions. The general statements rest on the proofs above.
