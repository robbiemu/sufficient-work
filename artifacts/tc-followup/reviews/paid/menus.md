# Exact prices for two entries and rational angles

Use the angular contract of the [two-line claim](../../axes/paid-plane.md). The circle has circumference $L$. Both radii $x,y$ lie in $[0,L/2]$. The first is minimized at the fixed second radius $y$. A radius $x$ gives first distortion $d_1-d_1^2+d_1(\cos x+\sin x-1)$ when angles are expressed in radians.

## Two entries at any separation

Write $q=L/2$ and $h=L/4$. Feasibility requires $y\ge h$. At $y=q$ the first optimum is $h$. Otherwise put $a=q-y>0$. Then

$$
\begin{aligned}
b_*&=\min\left(h,\max\left(0,\ q-\phi-a,\
                       \min\left(\phi-3a,\frac{\phi-a}{3}\right)\right)\right),\\
x_*&=q-b_* .
\end{aligned}
$$

To see this, take $b=q-x>0$. The configurations missed by one menu entry form the union of two open arcs of radii $a,b$ with centers $\phi$ apart. Two entries cover exactly when their two missed sets are disjoint. Write $t\in[0,q]$ for the distance between the entries. The two same-radius pairs give $t\ge 2\max(a,b)$. The mixed pairs have distances $\delta_L(t,\phi)$ and $\delta_L(t,-\phi)$. Their minimum is $|t-\phi|$ since both $t+\phi$ and $L-t-\phi$ exceed or equal this quantity. Their interiors are disjoint exactly when $|t-\phi|\ge a+b$. Equality allows touching arc boundaries.

The maximum of $|t-\phi|$ on $[2\max(a,b),q]$ occurs at an endpoint. The upper endpoint works when $b\le q-\phi-a$. The lower endpoint supplies the other possibility $3a+b\le\phi$ and $a+3b\le\phi$. Together with $0<b\le h$, these give the formula. At $b=0$ its missed arc is empty, so $t=q$ always works. The same spacing handles $a=0$. In all cases the proof supplies actual axes $0,t$. [Implementation](menu.py)

For the opposed lines $\phi=q$, $y=5h/4$ gives $a=3h/4$. Both branches exclude every $b>0$, yielding $x_*=2h$. For $y=7h/4$ the branches give $b_*=7h/12$ and an attaining spacing $7h/6$. For $0<a\le q/4$ they give $x_*=(2q+a)/3$. Thus the limit as $y$ increases to $q$ is $L/3$ and the price at $q$ itself is $L/4$. An arbitrarily short open missed arc still constrains the two entries. At the endpoint this arc is empty.

For coincident line directions $\phi=0$ and any $M=2^b$, set $d=\max(d_1,d_2)$. Achieving common excess $\epsilon$ needs and suffices to cover with radius $t=f^{-1}(\epsilon/d)$ for $0<\epsilon<d f(L/2)$. The least number of bits is $\lceil\log_2(L/(2t))\rceil$. Since $f'(0)=1$, this is $\log_2(1/\epsilon)+O(1)$. The commuting pair has one continuous orbit dimension and two private sign actions. This recovers its exponent directly from the finite law. [Orbit claim](../../axes/paid.md)

## Arbitrary counts with rational angular data

Choose angular units in which $L,\phi,y$ are integers. Whenever the budget is feasible the optimum $x$ has reduced denominator at most $2M$ in these units. At any candidate $x$, scale all four data to integers. A continuous-axis cover then exists exactly when axes on that integer grid cover every unit cell.

For the denominator claim, rotate the menu to put $a_1=0$. Take any witnessing chain of lifted intervals on $[0,L]$. To require a contact, compare every lower endpoint in the two intervals' definitions with every upper endpoint. For the first and last contacts include the point $0$ or $L$. Include $0\le a_j\le L$. All these constraints have the form

$$
a_j-a_k\le c+d x,\qquad c\in\mathbb Z,\qquad d\in\{0,1,2\}.
$$

The constant terms use the vertex $a_1$ as origin. Each lower endpoint draws from $0,a_j+uL-y,a_j+vL-\phi-x$, and the upper endpoints use $L$ and the positive radii. These difference constraints have a solution exactly when every directed cycle has nonnegative total weight. Adding a zero-weight source and taking shortest-path distances gives feasible potentials when this condition holds. Translate all potentials to set $a_1=0$.

Simple cycles suffice. Each uses at most $M$ edges, so its slope in $x$ is an integer from $0$ to $2M$. A feasible chain attains its minimum at $h=L/(2M)$ or at equality in a positive-slope cycle. Taking the smallest feasible chain minimum proves the denominator bound.

At a fixed scaled-integer candidate, replace each $a_j$ by $\lfloor a_j\rfloor$. In its witnessing chain this floors each affine endpoint by the same rule. Every weak endpoint comparison is preserved. The rounded intervals have integer endpoints, so a finite union covers precisely when it covers each open unit cell's midpoint. Its closedness supplies the cell endpoints. Enumerating cyclic shifts of the covered cells gives a finite set-cover decision. Binary search over the sorted denominator-bounded candidates gives the continuum optimum and an attaining menu. The search may grow exponentially and depends on the common angular unit.

For example, `python3.11 -B artifacts/tc-followup/reviews/paid/menu.py 4 8 15/4 11/4` returns $x=5/2$ and axes $0,2,3,1$. Inputs and outputs use the same angular units. The [replay](check.py) also compares two-entry optima with a direct continuous sweep of spacings and source endpoints. [Expected results](check.txt)

## Finite comparisons at real angles

The same graph gives a finite candidate set for general exact-real $L,\phi,y$. Each edge weight has the form $pL+s\phi+ty+dx$ with integer coefficients $|p|\le3$, $|s|\le1$ and $0\le t,d\le2$. The lift indices range from $-1$ to $2$, which gives the first bound. For a simple cycle the respective bounds grow by at most a factor $M$. Enumerate every candidate radius in $[h,L/2]$ of the form $-(pL+s\phi+ty)/d$ within those enlarged bounds and $d>0$, together with $h$ and $L/2$.

For a feasible candidate, the bounds $a_j\le L$ give paths from the pinned $a_1$ to every vertex. Shortest-path potentials can come from simple paths with at most $M-1$ edges. Thus it suffices to enumerate candidate axes in $[0,L]$ of the form $pL+s\phi+ty+dx$ with the single-edge bounds enlarged by $M-1$. This construction contains an attaining choice for every feasible radius. Sort the endpoints of all candidate axes' arcs on the circle, then cover each intervening cell by at most $M$ axes. There are $O(M^4)$ radius candidates and $O(M^4)$ axis candidates per radius. Selecting the covering subset still has combinatorial cost. The rational implementation above uses its integer grid. The finite coefficient bounds apply to real data with exact comparisons.
