# A quantitative off-grid obstruction for opposed lines

Take $\phi=L/2$, $N=2M$, $h=L/N$ and a feasible $h\le y\le L/2$. The [length bound](../../axes/paid-plane.md) is $x_0=L/2+h-y$. The following bound handles every nonintegral $u=2y/h$. Write $u=m+f$ with integer $m$ and $0<f<1$. Define

$$
E_-=\frac f m,\qquad E_+=\frac{1-f}{N-m-1},\qquad
E=\min(E_-,E_+).
$$

Use $E_+=+\infty$ when its denominator is zero. Every menu satisfies $x\ge x_0+hE$. The exact equality conditions are

| Smaller term | Condition for attaining $x_0+hE$ |
| --- | --- |
| $E_-<E_+$ | $m-1$ divides $M$ |
| $E_+<E_-$ | $N-m$ divides $M$ |
| $E_-=E_+$ | $\gcd(m-1,N-1)=1$ |

The integer case has the stride-cycle tiling test in the original claim. All formulas allow a positive integer $M$ as a menu size. The fixed-bit contract has $M=2^b$.

## Why a shorter gap is forced

Work in units $h=1$ and set $e=x-x_0$. The two intervals for one entry have length $\ell=1+e$. Their starts have directed separation $d=u-1-e$. Any cover has $N$ labeled starts in circular order, including repeats. Each gap is at most $\ell$, and the gaps sum to $N$. For a pair with $k$ forward gaps one therefore needs

$$
d\le k(1+e),\qquad N-d\le (N-k)(1+e).
$$

For $k\le m-1$ the first condition requires $e\ge(u-1-k)/(k+1)$. Its smallest value is $E_-$ at $k=m-1$. For $k\ge m$ the second requires $e\ge(k+1-u)/(N-k-1)$. Its smallest value is $E_+$ at $k=m$ when feasible. A zero denominator excludes the positive numerator. Every pair therefore requires $e\ge E$. The rate $E$ is at most $1/(N-1)$, where the two terms meet when $m<N-1$.

At a uniquely smaller first term every pair has $k=m-1$ and all its forward gaps equal $\ell$. At a uniquely smaller second term all pairs use a saturated path of $N-m$ gaps in the reverse direction. Since $e>0$, some gap is strictly shorter than $\ell$. Cut there and label the $N$ starts in linear order. In the first case matching partners must be $s=m-1$ indices apart and in the second $s=N-m$ indices apart. The residue classes modulo $s$ are paths. A perfect pairing needs every path to have even cardinality. The path sizes are $\lfloor N/s\rfloor$ and $\lceil N/s\rceil$, so this happens exactly when $s$ divides $M$.

For sufficiency, place the starts at $j\ell$ for $0\le j<N$. The final gap $N-(N-1)\ell$ lies in $[0,\ell]$. Pair successive indices in each stride path. Their point separations give $d$ in the appropriate direction. Choose the entry axis $y$ past the first start of each directed pair. All gaps are covered.

At a tie $\ell=N/(N-1)$ and the allowed saturated paths have strides $s=m-1$ or $N-1-s$. Cutting at a short gap again yields a perfect pairing on linear indices from $0$ to $N-1$ at the two allowed distances. Modulo $N-1$ these edges form stride-$s$ cycles, with vertex zero duplicated. Every cycle has odd cardinality before duplication. Any cycle separate from zero prevents a pairing, proving the gcd condition. If there is one cycle, match the two copies of zero to its two neighbors and pair the remaining even path. The same starts $j\ell$ now realize the menu, with the final start coincident with the first. In every failed equality case compactness makes the inequality strict. [Arithmetic construction](antipodal.py)

For $M=2$ the divisibilities always hold in their applicable cases, agreeing with the [two-entry law](menus.md). For $M=8$, $h=1$ and $y=32/15$, one has $u=4+4/15$ and $E=1/15$. The candidate $x=104/15$ gives three odd stride cycles before duplicating zero, so its lower bound is strict. The replay compares the arithmetic tests with direct perfect matchings on the constructed starts and unrestricted grid covers on small cases. [Exact replay](check.py) · [Expected results](check.txt)

## An exact decision at any remaining price

In the original angular units put $\ell=x+y-L/2$ and $d=L/2+y-x$. When both radii are below $L/2$, list all $N$ starts in circular order $p_0,\ldots,p_{N-1}$. A common rotation gives $p_0=0$, and the last gap wraps to $L$. To cover the circle it is necessary and sufficient to have every gap in $[0,\ell]$ and a pairing of the labels with directed distance $d$. The count of forward gaps of a pair must lie between $\lceil d/\ell\rceil$ and $N-\lceil(L-d)/\ell\rceil$.

Enumerate matchings using these integer limits. In the lifted order each permitted pair $i<j$ enforces $p_j-p_i=d$ or $L-d$, according to its orientation. The gap bounds and these equalities are difference constraints. An explicit upper bound on $p_j-p_i$ before pairing is $\min(k\ell,L)-L\,\mathbf1_{i>j}$ with $k=(j-i)\bmod N$. This follows by bounding the forward and reverse sums of ordered gaps. It is the shortest path bound, since the two paths along the cycle give the two terms in the minimum.

When adding $p_j-p_i=c$, discard a branch if $c$ lies outside the current shortest-path bounds. Otherwise update every old shortest bound $U_{vw}$ by taking its minimum with $U_{vi}+c+U_{jw}$ and $U_{vj}-c+U_{iw}$. A shortest path may use either new edge once. A traversal using both contains a removable closed walk. At a completed matching the potentials $p_i=U_{0i}$ witness the menu. Every covering configuration has a labeled order considered by this search. Repeated starts and closed-interval contacts are permitted. At a fully slack radius an equally spaced menu handles the other task.

The [implementation](antipodal.py) matches the remaining start having the fewest compatible partners and applies this decision inside the rational radius search. With $M=8$, $L=16$, $y=7/4$, it gives $x_*=89/12$. With $y=32/15$, it gives $x_*=7$. At these prices explicit menus pass a direct check of all endpoints and intervening cells. The immediately preceding denominator-bounded candidates $415/56$ and $1679/240$ fail the pairing search. The replay also compares unrestricted grid-cover and ordered-start decisions at 275 smaller prices. [Reproduction](check.py) · [Expected output](check.txt)
