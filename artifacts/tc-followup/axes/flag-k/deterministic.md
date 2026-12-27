# A deterministic frontier for sufficiently small folds

Internal Codex AI derivation using the [local integral bound](README.md). Both arguments await independent review. Use exactly the model and notation of [prices and contact](README.md#prices-and-contact). All scales are positive. Each spectrum has distinct entries and all switch prices $a_j/b_j$ are distinct. There is no prescribed ordering of the spectra relative to one another. Let $r$ be the number of planes and $p=\max_j p_j$ the largest fold in radians.

At each switch $i$ normalize $A_j=a_j/a_i$ and $B_j=b_j/b_i$. Let $L,h$ be the largest and smallest entries across both lists. Let $g$ be the least consecutive gap in either decreasing list, including the last gap to zero, and put $\gamma=\min(\{1\}\cup\{|A_j-B_j|\colon j\ne i\})$. Require at every switch
$$
                      p\le \frac{h\gamma g}{2^{20}r^2L^3}.          \tag{7}
$$
The large constant is a sufficient bound from the proof.

**Formula.** Order the planes by decreasing $a_i/b_i$. At a budget $b$ on the second excess in the interval
$$
 b=\sum_{j<i}b_j f(p_j)+b_i f(x),\qquad 0\le x\le p_i,
$$
the deterministic minimum of the first excess is
$$
                 \boxed{\ \sum_{j>i}a_j f(p_j)+a_i f(p_i-x)\ }.     \tag{8}
$$
Above the last interval the value is zero and a negative budget is infeasible. Add back each task's own nuclear-minus-squared-Frobenius floor for total losses. The [plane construction](../../../tc-overnight/shared/theory/weighted-planes.md#attainment-and-the-unrestricted-plane-family) attains (8) by splitting just plane $i$, without a mode bit. The conditional randomized price is the chord on each interval. At an interior split the deterministic cost exceeds it by $a_i G(x,p_i-x)$, where
$$
 G(u,v)=f(u)+f(v)-f(u+v).
$$
This function is positive for small positive $u,v$. We use $G(u,v)\le2uv$ and both partial derivatives bounded in magnitude by $2\max(u,v)$ for $u+v\le1/4$, by $|f''|\le\sqrt2$ there.

## Reduction to a common pair of coordinates

Fix a switch $i$. Divide the two oriented products by $a_i,b_i$ respectively and call them $M,N$. In these units put $m_j=\min(A_j,B_j)$, $W=\sum_j m_j f(p_j)$ and $J=\sum_{j<i}B_j f(p_j)$. Both thresholds in (5) of the [local bound](README.md) are met since each normalized endpoint cost is at most $rLp$ and each threshold is at least $hg/(10000 L r)$.

Suppose a deterministic policy improves (8). Its entrywise excesses do too, by integer outputs of the specified means. We can lower the normalized second budget to $e(N)$ because the proposed curve is decreasing. Indeed $e(N)\le J$ would force $e(M)\ge W-J$ by support, and the right endpoint is already sharp by support. Thus there exist $x,y>0$ with
$$
 x+y=p_i,\qquad e(N)=J+f(x),\qquad
                 \Delta=e(M)+e(N)-W<G(x,y)\le 2xy.                \tag{9}
$$
Both excesses are at most $rLp$. Apply the two matchings of (1) to each matrix, tracking every permutation and sign in the original common output axes. Denote the sum of the two discarded entrywise norms by $R$. Define
$$
 \kappa=\frac{h}{8L},\qquad C=\frac{32rL}{g},\qquad
 K_0=\frac{64CL}{\kappa\gamma}.
$$
Then $\Delta\ge\kappa R$ by (1) and (6), and $p\le1/(64rK_0)$ by (7).

For plane $j$ call the two retained column tilts $t_j,d_j$, measured from their pivot axes. They lie below $1/100$ since $q\le g/256$ in the proof of (1). Label them by the original singular values. At every nominal threshold use the retained columns whose original values exceed the threshold. By (2) and the derivative estimate immediately after it, the true and retained projections differ in operator norm by at most three times that task's discarded norm divided by $g$. This holds on every threshold interval, including the empty one. Differencing consecutive projections shows that each true line moves through at most ten times the discarded norm divided by $g$, using $\theta\le(\pi/2)\sin\theta$ and the operator norm of a difference of line projections.

Let $\bar p_j$ be the fold between the two retained columns. The acute angle metric and folding give
$$
             |p_j-\bar p_j|\le 10 R/g,\qquad \bar p_j\le t_j+d_j. \tag{10}
$$
The last bound uses that pivot lines coincide or are perpendicular. Also
$$
 \left|e(M)-\sum_j A_j f(t_j)\right|
 +\left|e(N)-\sum_j B_j f(d_j)\right|\le 3R,                       \tag{11}
$$
by the two norm triangle inequalities and the sum bound on the changes in column scales in the proof of (1).

## Accounting at the switch

We will use the following estimate twice, with $z=0,1$. Write
$$
 D=\Delta-zG(t_i,d_i),\qquad
 H_j=f(t_j)+f(d_j)-f(p_j)-\mathbf 1_{j=i} zG(t_i,d_i).
$$
Whenever $D\ge\kappa R/2$, we have
$$
 |t_i-y|+|d_i-x|
 \le \frac{18CL}{\kappa\gamma}D+4(1-z)xy .                         \tag{12}
$$

In fact $H_j\ge-10R/g$ by (10), subadditivity and the Lipschitz bound for $f$. Expanding $D$ using (11) and paying twice for the negative terms gives
$$
 3R+\sum_j\big((A_j-m_j)f(t_j)+(B_j-m_j)f(d_j)+m_j |H_j|\big)
 \le D+CR=:U_0 .
$$
For $j<i$ the difference $|B_j f(d_j)-B_j f(p_j)|$ is at most $B_j(f(t_j)+|H_j|)$. Here $A_j-B_j\ge\gamma$. For $j>i$ we have $B_j-A_j\ge\gamma$, so $B_j f(d_j)$ is at most $(L/\gamma)(B_j-A_j) f(d_j)$. Thus (9) and (11) imply $|f(d_i)-f(x)|\le(L/\gamma)U_0$.

For $z=0$ we get $|f(t_i)-f(y)|\le |H_i|+|f(d_i)-f(x)|+G(x,y)$. For $z=1$ we get $|f(t_i+d_i)-f(x+y)|=|H_i|$. Using $f'\ge1/2$ up to $1/4$, either case bounds the left side of (12) by $6(L/\gamma)U_0+4(1-z)xy$. Now $U_0\le 3CD/\kappa$, as claimed.

Use $z=0$. By (9) and (12),
$$
 |t_i-y|+|d_i-x|\le K_0xy,\qquad
 t_i+d_i-\bar p_i\le 2K_0xy
$$
where the last step uses (10) and $R\le 2xy/\kappa$. Thus both tilts are positive. The two retained columns must use the **same two coordinates**. Indeed if the pivots differ and the supports differ, at most one coordinate is shared and the inner product has magnitude at most $\sin\max(t_i,d_i)$. If the pivots coincide and the tails differ, $\cos\bar p_i=\cos t_i\cos d_i$. Then
$$
 (t_i+d_i)(t_i+d_i-\bar p_i)\ge \sin t_i\sin d_i\ge t_i d_i/4.
$$
In both cases the angular deficit is at least $\min(t_i,d_i)/8$, impossible since $K_0xy\le \min(x,y)/64$.

## Recovering the full cost of the split

At every common threshold below one, those two coordinates have retained folded half-angles $t_i,d_i$ in (6). This uses disjoint column supports within each task. For either coordinate the sum of the two changes in these angles on returning to the true projections is at most $6R/g$, by the projection bounds and the Lipschitz constant two of arcsine on $[0,1/\sqrt2]$. The two resulting angles sum to at most $p+2K_0xy\le2p$. Both partial derivatives of $G$ have magnitude at most $3p$ on this triangle by $|f''|\le\sqrt2$.

Integrate (6) on this unit interval, keeping the two coordinates and using nonnegativity everywhere else. From (1),
$$
 \Delta\ge\kappa R + G(t_i,d_i)-18pR/g .
$$
By (7) this gives $D\ge\kappa R/2$ with $z=1$. Applying (12) again yields $|t_i-y|+|d_i-x|\le K_0 D$. The same derivative bound now gives
$$
 \Delta=D+G(t_i,d_i)\ge G(x,y)+(1-3pK_0)D\ge G(x,y).
$$
This contradicts (9) and proves (8).

## Example and limits

Take $a=(1,3/4,1/2)$ and $b=(3/4,1,1/2)$. For $d_j=j\,2^{32}$ use the angles $p_j=2\arctan(1/d_j)$, complementing the second ordinary angle. The smallest right side in (7) is $2^{-30}$ and $p<2^{-31}$. The order is $1,3,2$. On the middle segment choose $x=2\arctan(1/(2d_3))$. The second excess is $3f(p_1)/4+f(x)/2$ and the deterministic first excess is $3f(p_2)/4+f(p_3-x)/2$. The [rational check](check.py) verifies a strictly positive difference from the chord using the replay instructions in the [local note](README.md#examples-and-scope).

Repeated scales remove the isolation of individual retained lines. Equal switch prices remove the lower bound on the cost of assigning other planes incorrectly. The randomized proof tolerates both. Can one group repeated lines in the deterministic accounting or replace (7) by a larger interval?
