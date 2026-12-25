# Allocating the folded angles of two matchings

Use the definitions of matching, angular distance and allocation in [the budget note](deterministic-planes.md). For two matchings, every fold can be allocated between the two tasks with costs bounded by the respective sums of $f$ of their rotations. The pairs of coordinates need only be disjoint within each task.

All terminating decimals below are exact rationals. Put
$$
 g(x)=x-f(x),\qquad k(x)=2f(x)-x,\qquad 0\le x\le\ell.
$$
The function $g$ is increasing and convex with $x^2/2\le g(x)\le x^2/2+x^3/6$, by $g''=\sin x+\cos x$.

## Cutting the graph into small blocks

Draw a vertex for each coordinate and an edge for each nonzero rotation, labeled by its angle and task. The graph is a union of alternating paths and even cycles. Each task can also occupy a coordinate as a singleton where it has no incident edge. Different components are orthogonal and can be handled separately. A pair of parallel edges gives a single plane whose fold is at most the sum of the two labels, so its allocation is immediate. Coordinate-only directions create no positive folds.

Cutting an edge means replacing its line by its nearer coordinate. A cut of label $x$ thus costs $x$ in angular distance. Suppose a set of cuts has total angle $H$ and the resulting folds have some allocation. The total positive change from these folds back to the original ones is at most $H$ by angular transport. Unspent costs from the two tasks can pay for this change if their **sum** is at least $H$. Indeed, allocate the positive increments to one side until its remaining budget is reached and then use the other. Shortening shares is free. For each addition $y$ to a share the extra cost is at most $f(y)\le y$, by concavity. So the surcharge over the cut edges' own costs is at most $\sum_{\rm cut}g(x)$.

There is a refinement when the original list has at most $r$ positive folds and $H\le(r+1)\ell$. It suffices to leave $(r+1)f(H/(r+1))$ unspent. There are at most $r$ positive increments, and one can split at most one of them by spending $f(y)$ from the first remaining budget until it is full, then using the second. By concavity, the sum of $f$ over the at most $r+1$ pieces, padded with zeros, is at most the stated amount. This saves $(r+1)g(H/(r+1))$ over the linear estimate.

We will prove the following bound for blocks left after cutting.

**Block bound.** A block with two consecutive edges of labels $x,y$, $x\ge y$, or three consecutive edges of labels $x,y,z$, $x\ge\max(y,z)$, has an allocation leaving at least $g(y)$ of its total cost unused. For $y\le.25$ it leaves at least $2g(y)$, and for $.25\le y\le.45$ at least $g(y)+.01$. The order of the path may be reversed.

A lone edge has a fold of either zero or its label, so it pays for itself.

## Choosing the cuts

Greedily mark edges in decreasing order of label if neither neighboring edge has yet been marked. Break ties arbitrarily. The marked edges are nonadjacent, and every unmarked edge has a marked neighbor of at least its own label.

On a path, or on a cycle with an even number of unmarked edges, alternate between keeping and cutting the unmarked edges in their order, keeping the parity class with greater sum of $g$ values. Keep all marks. Every surviving block has at most one unmarked edge. If present, it has a marked neighbor and at most one more mark. Thus the block bound supplies at least the sum of $g$ on the kept unmarked edges. This covers the surcharge on the cuts.

Now let a cycle have length $2r$ and an odd number $c$ of unmarked edges. We have $r\le c$ and $c\ge3$ after excluding parallel pairs. Cut a smallest unmarked label $m$. Alternate on the remaining even list of unmarked edges, again keeping the parity class with greater sum of $g$. This leaves at most $g(m)$ of surcharge uncovered. There are $(c+1)/2$ cuts, so $H\ge(c+1)m/2$. Each task has rank $r$ on the cycle, and $H\le r\ell$. If $c\ge5$ the refinement saves at least
$$
 \frac{H^2}{2(r+1)}\ge\frac{c+1}{8}m^2\ge g(m).
$$

If $c=3$, then $r=3$. Indeed for a four-cycle the greedy marks number two. Write the unmarked labels as $y\ge u\ge m$, retaining $y$. If $m\ge.37$ at least five edges have labels at least $.37$, since two marks at least that large are needed to neighbor the three unmarked edges. The total cost is then at least $5 f(.37)>3d+.2$. Any three folds can be allocated at those budgets. Take whole planes on one side until it is full, splitting one plane if needed. The excess of that split over the sum of the three whole-plane costs is at most $2f(\ell/2)-f(\ell)<.2$ by concavity and monotonicity of $2f(t/2)-f(t)$.

Suppose $m<.37$. The refinement saves at least $4g(m/2)$, leaving a gap of at most $g(m)-4g(m/2)\le m^3/6<.01$. If $y\le.25$, the extra $g(y)$ in the block bound covers even $g(m)$. If $.25\le y\le.45$, the extra $.01$ suffices. If $y>.45$ and $u<.42$, then $g(y)-g(u)\ge(.45^2-.42^2)/2>.01$. Finally if $u\ge.42$, the saving is at least $(.42+m)^2/8\ge m^2/2+m^3/6\ge g(m)$ on $[0,.37]$. The middle comparison follows by concavity of the difference and checking the endpoints. This proves the allocation claim once the block bound is shown.

## Geometry inside a block

For $0\le t\le\pi/2$ put
$$
 h(t)=\arccos(\cos y\cos t),\qquad r_0=h(x)-x .
$$
The function $h$ is increasing, convex and 1-Lipschitz. In fact $h'=\cos y\sin t/\sin h$ and $h''=\cos y\sin^2y\cos t/\sin^3 h$. Also $h(t)\le\sqrt{t^2+y^2}$, by the length bound on the unit sphere path
$(\cos(uy)\cos(ut),\cos(uy)\sin(ut),\sin(uy))$ for $0\le u\le1$.
Consequently $r_0\le h(y)-y\le(\sqrt2-1)y$.

A two-edge block lies on three coordinates and has at most one positive fold. Taking the complement of a space within the block preserves the positive folds since it reflects the other frame's compressed eigenvalues about $1/2$. Thus we may compare two lines supported on the respective pairs. If both have their cosine on the shared coordinate, the fold is at most $h(x)$. Otherwise the absolute dot product is at most $\sin x$, so the fold is at most $x$. Give up to $x$ of the fold to the task with that edge and charge the rest to the $y$ task.

In a three-edge block the outside task has two lines on the disjoint pairs and the middle task has the $y$ line and possibly singleton coordinates. If the latter has rank one or three, replace it by its complement if needed. The norm of the projection of its line onto the outside space or its complement is at least $\cos x\cos y$, by looking at the nearer coordinate of the line and its incident outside edge. Again the single fold is at most $h(x)$.

In these cases the further cost after allowing $f(x)$ is at most $f(\min(r_0,\ell-x))$, so we have at least $f(y)$ minus that further cost in reserve. Any unused $z$ cost is extra.

For middle rank two, first set $y$ to zero. If its two coordinates are both endpoints of the same outside edge, the folds at zero vanish. Restoring $y$ gives folds $p\ge q$ with $p+q\le y$ by angular motion. Also $q\le z$, since cutting $z$ would leave at most one positive fold. Pay for $p$ with $y$ and $q$ with $z$, leaving $f(x)\ge f(y)$.

Otherwise each outside pair initially has one coordinate occupied by the middle task. Write the two initial ordinary angles as $a\in\{x,\pi/2-x\}$ and $b\in\{z,\pi/2-z\}$. For the ordinary angles $P\ge Q$ after restoring $y$,
$$
 \cos P\cos Q=\cos y\cos a\cos b,\qquad
 \sin P\sin Q=\cos y\sin a\sin b .
$$
Indeed the two cross matrices against the outside space and its complement are triangular up to row and column permutations. The fixed singleton occupies only one pair, and the moving vector has coefficient $\cos y$ on its original coordinate in the other pair. The identities imply that the product of the two tangents is constant while $P-Q$ increases. Thus $P\ge\max(a,b)$ and $Q\le\min(a,b)$, with positive labels ensuring the tangents are finite and nonzero. If the initial angles straddle $\ell$, folding leaves the original costs more than sufficient, with $f(y)$ still free. If both are above $\ell$, complement the outside space. We may therefore take $a=x,b=z$.

We now have
$$
 P+Q=h(x+z),\qquad P-Q=h(x-z),\qquad Q\le z.
$$
Pay up to $x$ of the folded $P$ and all of $Q$ on the outside task. Let $v=(\min(P,\pi/2-P)-x)_+$. The reserve is at least $f(y)-J$, where
$$
 J=f(v)+f(Q)-f(z).
$$
Thus it suffices to control $J$. The single-fold cases above obey the same bounds below by using $J=f(\min(r_0,\ell-x))$.

## Scalar estimates for the reserve

Always $J\le f(\ell-x)$. Since $P$ increases in $z\le x$ by convexity of $h$, and $h(2x)-2x\le h(2y)-2y$,
$$
 v\le P-x\le \frac{h(2x)+y}2-x\le\frac{\sqrt5-1}{2}y<.619y .
$$
Here $P\ge x$. A useful second estimate is
$$
 J\le\max\left\{f(r_0),\ 2f\left(\frac{h(2x)-x}2\right)-f(x)\right\}. \tag{1}
$$
Indeed $v+Q\le h(x+z)-x\le r_0+z$. If $z\le r_0$, either $v\le r_0$ and $Q\le z$, or $v>r_0$ and concavity gives $f(v)+f(Q)\le f(r_0)+f(z)$ by the total and larger maximum. For $z\ge r_0$ the concavity bound
$$
 J\le 2f\left(\frac{h(x+z)-x}2\right)-f(z)
$$
has a convex right side as a function of $z$. Its inner argument has derivative at most $1/2$ and nonnegative second derivative, so the second derivative of the right side is at least $1-\sqrt2/2$. At $z=r_0$ the bound is at most $f(r_0)$, and $z=x$ gives the other endpoint of (1).

We prove $J\le k(y)$ with the stated improvements. Then $f(y)-J\ge g(y)$.

* For $0<y\le.25$, $J\le f(.619y)\le.619y-(.619y)^2/2\le3f(y)-2y$. The last step uses $f(y)\ge y-y^2/2-y^3/6$. This leaves at least $2g(y)$.
* For $.25\le y\le.45$ we have $k(y)>.182$ by concavity. We show $J<.17$. This follows from the cap $f(\ell-x)$ if $x\ge.60$. Otherwise $f(r_0)\le f(.187)<.17$. In (1), concavity of arccosine on $[0,1]$ gives
$$
 (h(2x)-x)/2\le t(x)=(x+(1-\cos y)\cot(2x))/2 .
$$
On $[y,.60]$, $t$ is convex with $0\le t'\le1/2$, since $t'=1/2-(1-\cos y)/\sin^2(2x)$ and $\sin(2x)\ge4x/\pi$. Also $t(y)\le.625y$ by $\cot(2y)\le1/(2y)$, and $t(.60)<.32$. The same second derivative argument bounds $2f(t(x))-f(x)$ by its endpoint values. The lower endpoint is at most $2f(.625\cdot.45)-f(.45)<.17$ by monotonicity of $2f(.625y)-f(y)$, and the upper endpoint at most $2f(.32)-f(.60)<.17$. This leaves at least $g(y)+.01$.
* For $.45\le y\le.573$, $k(y)>.191$. If $x\ge.573$ the cap gives $J<.191$. Otherwise $r_0\le h(y)-y=\arccos(\cos^2 y)-y<.215$, since the last function is increasing with derivative $2\cos y/\sqrt{1+\cos^2 y}-1>0$ and $\cos^2(.573)>\cos(.788)$. Thus $f(r_0)<.191$. Also $(h(2x)-x)/2\le(\sqrt5-1)x/2<.619x$ by the spherical bound and $y\le x$. Therefore (1) suffices, since $2f(.619x)-f(x)$ is increasing and is less than $.191$ at $.573$.
* For $.573\le y\le\ell$ use $J\le f(\ell-y)$. The difference $k(y)-f(\ell-y)=(2-\sqrt2)\cos y+2\sin y-1-y$ is concave and positive at both endpoints.

The cases leaving all of $f(y)$ in reserve meet the same estimates by taking $J=0$. The script `certify_planes.py` checks the scalar endpoint comparisons by rational bounds.
