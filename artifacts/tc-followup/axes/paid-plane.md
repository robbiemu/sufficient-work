# A sharp finite-bit law for two rotating lines

This is the two-dimensional, two-product version of the [axis-message contract](paid.md). Take a public $A=I_2$ and one column per input. Fix lengths $d_i\in(0,1]$. The second line has arbitrary orientation $z$, the first $z+\phi$ with fixed $0\le\phi\le\pi/4$. Sign flips are immaterial. A public menu of $M=2^b$ output axes is available, with $b$ bits for one deterministic index chosen before rounding. Private right signs are free and cannot improve the objective. The three ternary matrices occupy a fixed 16-bit payload in the scalar format. Each distortion is the expectation over the scalar draws at a fixed input, with a **worst-case** requirement over $z$. Analyze every budget for task two.

Put $L=\pi/2$, $h=L/(2M)$ and $f(t)=\cos t+\sin t-1$ on $[0,L/2]$. Write $N_i=d_i-d_i^2$. For a task-2 ceiling $B$, feasibility requires and suffices that
$$
 B\ge N_2+d_2 f(h).
$$
Then set $y=f^{-1}(\min(f(L/2),(B-N_2)/d_2))$. The optimal first ceiling is $N_1+d_1 f(x_*)$ with $h\le x_*\le L/2$. Here are explicit regimes and an exact finite construction covering **all** remaining cases.

* Define $x_0=\max(h,\phi+2h-y)$. If $x_0\le L/2$ and $x_0+y\le L-\phi$, then $x_*=x_0$. In particular, when $\phi=0$, $x_*=h$ at every feasible budget.
* When $\phi=L/2$ the lower bound $x_*\ge L/2+h-y$ is attained **if and only if** $2y/h$ is an integer.
* If $y=L/2$ the second constraint is automatic and $x_*=h$.

## Why these are unavoidable

An output basis is a point $a$ on a circle of circumference $L$, modulo signs and interchange. Denote circular distance by $\delta_L$. At that basis a line of length $d$ at angle $z$ incurs excess at least $d f(\delta_L(z,a))$ by the integer-product mean bound. This is attained simultaneously on both lines by the common partial-identity construction. With $A=I_2$ use inverse output rotation as inner map. Thus the ceilings require a cover of the circle by $M$ translates of the intersection of the arcs of radii $y,x$ about $0,-\phi$. An encoder may simply use the first covering entry. For either coordinate alone $2My\ge L$, $2Mx\ge L$ are necessary by length and equality suffices by equal spacing. This proves feasibility and the fully slack case.

If $x+y\le L-\phi$, the intersection has one main interval of length
$$
 \max(0,\min(2x,2y,x+y-\phi))
$$
and at most additional endpoints of zero length. This follows by lifting the second center to $-\phi$ or $L-\phi$. A main interval of length at least $2h$ suffices by equal spacing. For every $x<x_0$ in the first regime it is shorter, giving a matching obstruction. When $\phi=L/2$, the intervals on the two sides of zero are $[-y,x-L/2]$ and $[L/2-x,y]$ when nonempty. Both have length $x+y-L/2$. At the length lower bound $x=L/2+h-y$ the $2M$ intervals would have to tile the circle exactly, so the interval starts form a single grid of step $h$. The two starts belonging to one menu entry differ by $L/2+y-x=2y-h$. Hence $2y/h$ must be an integer. Conversely, if it is, the start separation in grid steps is an integer $k=2y/h-1$ strictly between 0 and $2M$. Repeatedly adding $k$ modulo $2M$ splits the grid into cycles of length $2M/\gcd(k,2M)$. Each length is even because $2M$ is a power of two. Pair successive starts in each cycle and translate each pair into place with one menu entry. This realizes the lower bound. For an off-grid $y$ the optimum is strictly larger, by compactness. This already happens for $M=2$, $y=5h/4$.

## Finite construction by interval covering

For $z,a_j\in[0,L]$ form all intervals in $z$ defined by
$$
 |z-a_j-uL|\le y,\qquad |z+\phi-a_j-vL|\le x,\qquad 0\le z\le L
$$
with $1\le j\le M$, $u,v\in\{-1,0,1,2\}$. These shifts cover every possible nearest lift. Some intervals are empty. A menu works exactly when there exists a chain of distinct intervals with the first containing zero, consecutive ones intersecting and the final one containing $L$. Sufficiency follows from connectedness. Necessity follows from the component of the interval intersection graph containing zero, since the union of all components is the connected segment. Multiple unreachable empty intervals can be ignored.

Enumerate all such candidate chains of length at most $16M$. For each chain minimize $x$ under the displayed inequalities, introducing one real variable for each consecutive intersection, and substituting $0,L$ at the ends. Give each $a_j$ the bounds $[0,L]$, and $x$ the bounds $[h,L/2]$. These are closed bounded linear programs with at most the stated number of links. Infeasible chains are discarded. Take the smallest optimum and its axes. One can enumerate vertices using exact comparisons of affine expressions in the supplied angular constants. Every better claimed pair would itself give a chain, proving the matching lower bound. This is an exact-real construction. Even moderate message lengths may make the exhaustive algorithm impractical.

For $M=4$, $h=\pi/16$, $\phi=\pi/8$, $y=\pi/8$, the first regime gives $x_*=\pi/8$. The task-2 free-axis optimum would allow zero task-1 excess at this same budget. The finite menu loses this possibility even with two real input components and known lengths. Choosing both lengths equal to one gives the paid first loss $\cos(\pi/8)+\sin(\pi/8)-1$.
