# Width two near perpendicular lines

**Supports both statements.** This internal Codex check recovers the [limit](../../axes/narrow-lines.md) $1-\sqrt7/4$ and [endpoint](../../axes/narrow-interval.md) $h/2$ from $G=G_z=0$ on $0<\rho\le1/100$. Both supplied replays matched the [pinned revisions](inputs.sha256) byte for byte.

## Necessity and boundaries

Equality forces every nonzero restored vector to have norm one and point along its target, since the integer norm bound has nonnegative slack on each draw. Each positive-mass mode has just two orthogonal left axes, hence can serve at most one of the oblique lines. Averaging forces some mode to have success $h\ge2d$. Private column signs can be absorbed into the rounded inputs and centers. Signed row permutations place the active line first and orient the other toward positive second coordinate. Inner signs make the first row nonnegative, then swapping channels if necessary makes the determinant positive. Inversion gives (41) even if a first-row entry vanishes.

For two cancelling terms with common realized magnitude of mean $q$, the real signed sum is at most $1/3-3(q-1/3)^2/4$. The boundary is sharp for this isolated dot product. Use the equiprobable pairs of rows and columns $((1,1),(1,-1))$, $((1,0),(0,0))$, $((0,0),(1,0))$. Each dot product vanishes while the means give $1/3$. A zero term caps the sum at $1/4$. Strictly above $1/3$ both real terms must be positive and each exceeds $1/12$, forcing the claimed signs when $\rho\le1/12$. The [signed enumeration](check.py) checks the two cross constraints even before this reduction and recovers 51 failures and 18 successes after it.

In (42), the negative coefficient uses $\sum p_i x_i\le d$ after relabeling. The resulting rational upper bound on $h$ peaks at $\lambda=t_\delta$. In (43) the two slacks at $\rho=0$ are $t/2-1+t^2$ and $3/2-t-t^2$, both positive just below $z_0$. The masses give active success $2d$ and both input marginals $d$ on the active column. At exact perpendicularity the identity weight serves both tasks in one mode, including $d=1$.

At fixed oblique inputs each limiting center pair remains invertible by full rank of its product. The four means and two second moments have a compact convex hull. Aligning the second line alone makes its floor feasible. At $\rho=400/40001$, $d=7/20$ passes $2d\le1$ yet fails (39), implying a strict gap at the second floor.

## Finite angles

The skew correction in (46) follows from $p_2 y_1-p_1 y_2\le p_2(1-p_1)$. Reapplying the bound with the first localization gives (47). For $t=z$, multiplying by $y$ kills the skew term. Each derivative is at least $(2/0.92-1)0.299-0.323>0$, and the resulting inequality forces $G<0$. For $t=1/z$, write $B=lI-\rho J$, $r=1-h$. Both entries of $Bx$ exceed $0.08(0.299)-0.01$. The partial derivatives on $p\le x\le1$ exceed

$$
0.08[(2(0.99994)/0.92-1)0.299-0.323]-0.01(0.061)>0.
$$

After setting $x=p$, the right side of the weighted inequality minus $(l^2+\rho^2)h/2$ equals

$$
\frac{lh}{2}G(z,h)+\frac{2l\sigma}{z}
\left(\xi-\frac{\rho r z}{2l\sigma}\right)^2 .
$$

This yields a global necessary condition. The bound $G_0-G<0.0036$ excludes the outer strips. On $[0.76,0.89]$, the positive curvature and opposite derivative signs at $0.82,0.84$ force a unique interior minimum. Its value increases at least twice as fast as $h$ and changes sign between $h_0$ and $0.681$. The rational checks cover $\rho=1/100$ as well.

**Coupling check.** Keep both successes with $F_1=F_2=1$ as in the construction after (50). On a success with just $F_i=1$ set only $K_i$ among the inactive entries. On failure of mass $r$, use a common uniform on $[0,r]$, setting $J_i$ below $z y_i-R$ and $K_i$ otherwise. Indeed $R=1-h-2\xi D/h>0.31$, so both cuts lie in $(0,0.19)\subset(0,r)$. This supplies each required $J_i$ marginal. Equation (50) gives the complementary $K_i$ marginal including successes with just $F_i=1$. The distinct cuts yield three failure patterns and four successes per mode.

**Independent brackets.** The [check](check.py) subdivides the quartic $\sigma h z(1-z)^2G$ in the Bernstein basis. At every saved upper length all coefficients are positive on a partition of $[0.72,0.92]$. At each lower length a negative value allows rescaling the solution of (49) to restore $p^\top y=d$. Allowing neither inactive entry on the unused failure mass gives nine patterns. Direct inversion of the actual shared gauge checks adjacency, scalar means, restored means and losses under 256 signed permutations and private sign choices for both modes. [Output](check.txt)

Under the [averaged contract](../../axes/averaged.md#contract), one mode bit is necessary and sufficient at the positive endpoint for oblique lines, in addition to 16 scalar bits. Sender randomness and the pair-specific real tables are uncharged. Requiring each mode to preserve both product means precludes equality on oblique lines at any positive length. The frontier above the floors and the clipping, vector and lattice regimes of [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain outside the result.

## Reproduction

Run at the repository root with Python 3.11.15 and its standard library.

~~~sh
set -eo pipefail
a=artifacts/tc-followup/axes
r=artifacts/tc-followup/reviews/narrow-challenge
shasum -a 256 -c "$r/inputs.sha256"
python3.11 -B "$a/narrow_lines.py" | cmp - "$a/narrow_lines.txt"
python3.11 -B "$a/narrow_interval.py" | cmp - "$a/narrow_interval.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
~~~
