# Three validation gradients can require the entire candidate Gram

Suppose a training-data service has scored every candidate against every validation gradient, then must forget its candidate gradients. It knows the **exact full and readout orders for every future mixture**. Can it keep a smaller table to decide whether the two selections will induce aligned updates?

There is a sharp change between two and three validation gradients. On 64 candidates with 16 winners, **three suffice to force 2,016 real measurements**, even if preprocessing chooses each linear measurement from all preceding replies. This is every free entry of the candidate Gram. Two validation gradients always admit a representation with at most 1,111 such measurements. And if one mixture is specified before measuring, three measurements suffice. The construction uses constant known gradient norms and an actual orthogonal readout. The cost concerns answering a family of direction questions exactly.

## Protocol

Let $G$ be the Gram of $n$ full candidate gradients. Give the service these data for free.

* All readout vectors, the exact candidate squared norms and the full query Gram.
* Every candidate dot with every full query. Thus all mixtures are scored already.
* The candidate IDs and a fixed priority for ties.

A request is a nonnegative combination of the validation gradients. Normalize scores as cosines in each metric, with readout scoring using only the readout part of the same query. Consider requests where the scores are defined. Sort descending in each metric. For the readout and full top $k$ sets $S,F$, set $c_S=\mathbf1_S-(k/n)\mathbf1$ and similarly for $F$. The answer is yes precisely when
$$
 X=c_S^\top Gc_S>0,\quad Y=c_F^\top Gc_F>0,\quad
 Z=c_S^\top Gc_F\ \ge\ \rho\sqrt{XY},\qquad 0<\rho<1.                 \tag{1}
$$
Both updates use **full** gradients, with the same mean subtracted. Dividing the sums by $k$ would cancel.

Before seeing which request comes, a deterministic algorithm can take scalar linear measurements of $G$. The coefficient of a measurement may depend on the free data and all prior replies, with arbitrary computation. The only access to the unknown entries is through these replies. Later decoding is unrestricted. A squared norm $u^\top Gu$ counts as one linear measurement. Full vector returns, directly observing the parameter table or computing nonlinear functions of unobserved entries would give a different interface. The lower bound is on measurements, with exact reals, without any space restriction on transcripts.

**Theorem.** For $n\ge4$ and $1\le k<n$ the worst case with three queries needs exactly $m=\binom n2$ such measurements. There is a single public instance where

1. the adaptive linear optimum is $m$, even on a promise of some fixed positive separation from the cosine threshold,
2. the positive squared-norm interface has that same optimum,
3. if instead an encoder sees the whole Gram, the smallest fixed-length **binary** message answering all requests is exactly $\binom{n-1}2$ bits.

The construction works for every $\rho$ in (1). For $n=64,k=16,\rho=4/5$ the last number is 1,953 bits. Only a finite interior grid of mixtures is needed for the lower bounds. The small positive separation is existential. It need not be practically large. The public data differ across choices of $n,k,\rho$.

### 1. Why one more query matters

Given a single pair of sets, the three measurements for $c_S,c_F,c_S-c_F$ give $X,Y,X+Y-2Z$. With two validation gradients, normalize the mixture weights to sum to one. After dropping the common query denominator, the two lists come from **two arrangements of $n$ affine functions of one variable**. The same argument works with arbitrary fixed positive candidate norms in each metric.

In either arrangement, traverse the interval and charge a change of membership to the increase in the sum of the $k$ selected slope ranks. At a crossing the entering line has larger slope. A pair can exchange at most once and a change by slope distance $d$ costs $d$. Total charge is at most $k(n-k)$. Ties pose no exception. Sample every realized ordered mask pair once along the interval, a finite list. A sufficiently small perturbation of intercepts favoring the ID priority makes every sampled order strict. A further generic perturbation preserves the samples and separates crossings and slopes. The count from these perturbed arrangements upper bounds the number of states needed in the original.

At 64 and 16 the allowance is 768 per arrangement. At most $64-d$ exchanges have distance $d$. Buying distances 1 through 4 spends 610 on 246 exchanges and at most 31 more fit. Thus there are at most 278 distinct masks per side and 555 ordered mask pairs. Storing one squared norm per mask and one squared difference per pair takes at most $2\cdot278+555=1,111$ measurements. In general distances through $h$ give at most $nh+k(n-k)/(h+1)$ changes, so $O(n^{3/2})$ scalars suffice. This is an upper bound, with no optimality claim for two queries.

### 2. A one-dimensional list with a basis of winner contrasts

First take $k\le n/2$. There will be exactly $n-1$ different winner sets. One candidate stays out, with a constant score below all other lines over the bounded interval used below. The remaining $n-1$ labels start with the following lines, truncated to $n-1$ lines if $n=2k$.

* A central line 0.
* For $j=1,\dots,k-1$, an increasing line $2(t-(2j-1))$ and a decreasing line $2j-t$.
* A final increasing line $f_0(t)=t-(2k-1)$ if there is still room.

If there are $h=n-1-2k>0$ further labels, assign them
$$
 f_s(t)=f_{s-1}(t)+\frac{t-(2k+s)}{h+1},\qquad 1\le s\le h.           \tag{2}
$$
Use $0\le t\le L=4(n+1)$. In the first phase, the number of noncentral lines above zero alternates between $k-1$ and $k$. At each successive integer from 1 to $\min(2k-1,n-2)$ a single line exchanges with the center. All later lines lie below $f_0$ during this phase. If $f_0$ is absent the list then stays fixed. Otherwise the first $k-1$ increasing lines stay above the last occupied position. Starting with $f_0$, its occupant moves through the tail in (2) at times $2k+s$. Indeed the successive differences are positive before the maximizing index and negative thereafter. Ties at the cutoff choose one of the neighboring sets. Other intersections do not change membership. Each set occurs with strict cutoff, at some $0<t<n+1$.

The exchanges form a tree on the $n-1$ active labels. Consecutive differences of indicators are the signed edge vectors. They span the vectors supported on these labels with coordinate sum zero, since summing along a tree path gives any difference of two coordinate vectors there. The first centered indicator has nonzero entry on the inactive label. Thus the $n-1$ centered indicators form a basis of $\mathbf1^\perp$. If $k>n/2$, negate the scores of the construction for $n-k$. The strict sets are complemented, and cutoff ties still give neighboring sets. Centered indicators change sign.

Let $b_i(t)$ be these affine scores. Use three queries with normalized mixture weights $(1-u-v,u,v)$. Arrange that readout scores are proportional to $b_i(Lu)$ and full scores to $b_i(Lv)$. Every ordered pair of basis sets now occurs, since both scalar arguments can be independently chosen in $(0,n+1)$. The single-list states and hence all required ordered pairs are known from the free data.

### 3. Realizing the two lists and varying the angle Gram

Use query gradients $(e_j,e_j,0)$ for $j=0,1,2$, with the first block the readout, allowing extra zero coordinates. Write $p_j=0,L,0$ and $q_j=0,0,L$ in that order. Take a common $C>0$ so large that each three-vector $(b_i(p_j)/C)_j$ has norm below one. Append a fourth coordinate to make it a unit vector $a_i$. Require candidate $i$ to have readout $\epsilon a_i$ and next block
$$
 d_{ij}=\epsilon\,(b_i(q_j)-b_i(p_j))/C .
$$
The final block will make each full norm one. These give exactly the two score lists, with positive denominators common across candidates. All three query gradients are fixed. The remaining candidate block is orthogonal to their span.

Let $V$ have the $n-1$ centered indicators as columns. Write $T=V^\top GV$, the Gram of all possible updates. On the affine space of $G$ with diagonal one, this is an **affine bijection** onto symmetric matrices of size $n-1$. With $P=I-\mathbf1\mathbf1^\top/n$, write $Y=PGP=(V^+)^\top T V^+$. Restore $G$ as
$$
 G_{ij}=1+Y_{ij}-(Y_{ii}+Y_{jj})/2.                              \tag{3}
$$
This preserves the diagonal and $PGP$, which determine $G$ since any symmetric matrix zero on $\mathbf1^\perp$ as a bilinear form is $\mathbf1 a^\top+a\mathbf1^\top$.

Put $r=n-1$ and $R=(1-\rho)I_r+\rho\mathbf1\mathbf1^\top$. For a sufficiently small fixed $\gamma>0$, (3) for $T=\gamma R$ is positive definite. In the orthogonal splitting along $\mathbf1$ and $\mathbf1^\perp$ its leading scalar is $n+O(\gamma)$, its off-block is $O(\gamma)$, and its lower block is $\gamma$ times a positive definite matrix. The Schur correction there is $O(\gamma^2)$. Now choose $\epsilon>0$ so small that subtracting the Gram of all prescribed candidate blocks still leaves a positive definite matrix. This remains true throughout an open neighborhood of $\gamma R$. A factor of the remainder in $n$ free dimensions realizes every such $T$ with **identical** public observations. No choice of free data may depend on the subsequent measurement transcript.

The geometry is also a gradient example. For a finite input ID $i$ give the model feature $h_i+(w^\top u_i)e_*$, with $h_i$ the prescribed readout block and $u_i$ all other coordinates, for candidates and queries alike. The new coordinate $e_*$ is orthogonal to every $h_i$. Use a trainable linear readout vector initialized at $e_*$ and shared parameter $w=0$. With label zero, binary logistic loss gives one half of $(h_i,u_i)$ as the gradient with respect to readout and $w$. Any trainable feature tables $u_i$ have zero gradient at that point. Every logit is zero. The common factor cancels. Reading the hidden feature table directly is outside the measurement protocol.

### 4. Even adaptive measurements cannot save a coordinate

Each linear measurement becomes affine in $T$. Write
$$
 h_{ij}(T)=T_{ij}-\rho\sqrt{T_{ii}T_{jj}},\qquad i<j.
$$
In the open neighborhood the protocol must give the sign test for every edge. There are $m=r(r+1)/2$ independent entries. Suppose at most $m-1$ replies suffice. Discard queries with constant answers until the first nonconstant coefficient $A$ on $T$. This coefficient depends only on the public data. An algorithm taking no nonconstant measurements cannot separate even one sign.

Choose a matrix $T_0=\gamma D R D$ in the neighborhood, $D$ positive diagonal near identity, with $\langle A,T_0\rangle\ne0$. Such matrices span the symmetric space. A linear functional annihilating them gives a quadratic polynomial zero on an open set in the diagonal entries, and all entries of $R$ are nonzero. Approach $T_0$ through $T_\delta$ replacing $\rho$ in $R$ by $\rho-\delta$ for small $\delta>0$. Every off-diagonal answer is strictly negative.

At $T_\delta$ pick a unit symmetric direction $B_\delta$ in the common kernel of all measurements actually made. Both signs of a small fixed perturbation along $B_\delta$ give the identical transcript by induction, including the stopping decision. Along a subsequence let $B_\delta\to B$. Then $\langle A,B\rangle=0$. For both signs and all sufficiently small $t$,
$$
                  h_{ij}(T_0\pm tB)\le0\qquad\text{for every }i<j.       \tag{4}
$$
But $h_{ij}$ is convex and zero at the midpoint. Equality in concavity of the positive geometric mean forces $B_{ii}/T_{0,ii}=B_{jj}/T_{0,jj}$. Equality in (4) then forces $B_{ij}/T_{0,ij}$ to equal that same ratio. All edges together give $B$ proportional to $T_0$, contrary to the first measurement and unit norm. The proof needs no continuity of the measurement choices.

**A positive gap also works.** Suppose instead algorithms with fewer measurements existed for arbitrarily small required cosine separations $\eta_s\downarrow0$. Normalize their first nonconstant coefficients and take a convergent subsequence with unit limit $A$. Choose $T_0$ as before. For any sufficiently small fixed $\delta>0$ and all sufficiently large $s$, $T_\delta$ lies in the promise. Take a subsequential limit $B_\delta$ of the kernel directions there, perpendicular to $A$. For all small $t$ except finitely many values, none of $h_{ij}(T_\delta+tB_\delta)$ vanishes. Indeed squaring the equality gives a quadratic with nonzero constant term. For each such $t$, the approximating perturbed inputs eventually satisfy the promise as well, so every answer in the limit is nonpositive. Continuity extends this to all small $t$. Now take $\delta\downarrow0$ as before to obtain (4) and the same contradiction. Constant transcripts are excluded since there are both signs with some positive separation. This proves existence of a uniform positive gap for this fixed instance.

The upper bound stores all $m$ off-diagonal entries of $G$ or measures the $m$ squared norms for the individual columns of $V$ and their pair differences. Thus even restricting to rank-one positive measurements attains the optimum.

### 5. What the binary answer costs

All diagonal answers are yes. Each set has strict cutoff somewhere under the full metric and equal candidate lengths, so its centered sum has strictly positive dot with that query. Reversing an ordered pair does not change (1). Therefore $\binom r2$ bits suffice by precomputing all unordered off-diagonal answers. Conversely, independently perturb each off-diagonal of $\gamma R$ by either sign of a common sufficiently small amount. All choices stay inside the open neighborhood and induce different answer strings. Fixed-length encoding must distinguish them. This also holds for a small enough positive separation, reduced if necessary from part 4.

## Interpretation

For four available validation gradients one can restrict requests to a three-query face. For any open patch of the two-dimensional mixture simplex one can also reparameterize the two affine score arguments to put the finite grid inside that patch. The measurement lower bound survives since the same subfamily is available. This last observation only concerns the lower bound, since extending the list outside the patch can create additional states.

Storage is only part of the cost. Building $G$ requires all pair contractions after gradient acquisition. A binary table must first compute its answers. When a single request is known before measuring, three norm evaluations suffice and two arbitrary adaptive linear ones can fail by the argument of part 4 on one $2\times2$ submatrix. The restricted sketch theorem makes no claim against nonlinear encoders or approximate answers with a specified large separation. It leaves the prevalence of these geometries on trained models to separate evidence.
