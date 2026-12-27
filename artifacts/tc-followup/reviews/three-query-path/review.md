# Review of the validation mixture paths

**Supported, with a stronger local conclusion.** This internal Codex audit covers
the [pinned draft](../../information/three-queries.md) §§1–3, the mask and
encoding claims in §5 and the local extension. The [hashes](inputs.sha256)
identify the revision and [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md).
The adaptive lower bound and its positive gap argument in §4 are separate.

## Two queries

For every defined request each query denominator is positive and common
across candidates in its metric. Dividing by the fixed candidate lengths
leaves two affine lists. Missing requests can only reduce the state count.
Choose one sample per ordered mask pair, including isolated ties. Both
lists admit arbitrarily small priority biases preserving every strict
comparison at these finitely many points. A further generic perturbation
preserves the now strict samples and makes slopes distinct within each
list and crossing times distinct across both. These auxiliary lines
need only count states.

At a single cutoff exchange the entering slope rank exceeds the departing
rank by $d$. Each unordered pair crosses at most once. The rank sum can
rise by at most $k(n-k)$, and at most $n-d$ pairs have distance $d$.
At $(64,16)$ the 246 cheapest exchanges cost 610, leaving 158 for at most
31 more. This gives 278 masks per side and 555 ordered pairs. Polarization
therefore costs at most $556+555=1111$ squared norms.

Simultaneous ties matter. For $k=1$ choose the closest integer in
$0,\ldots,3$ to $t$ and $3-t$, breaking ties downward. Dropping the common
quadratic gives affine scores. At $t=1/2$ the pair is $(0,2)$, between
$(0,3)$ and $(1,2)$. The two lists make three changes each and realize
seven pairs.

## Three queries and local mixtures

Write $q=\min(k,n-k)$ and start with $q$ winners. At each central
exchange there are $q-1$ positive scores and exactly two zeros. Once
$f_0$ enters, the first $q-1$ increasing lines stay above the entire
tail since their slopes are 2 and all tail slopes are smaller. Successive
tail differences change sign in the specified order. For $q=1$ only the
center and tail are active. When $n=2q$ there is no tail and the last
exchange returns the center. Every cutoff tie gives a
neighboring strict set. Negation complements the strict sets, though
the same priority need not complement the winner at a tie.

The $n-2$ swaps form a star with a possible path attached. Their signed
incidence vectors span the zero-sum subspace on the active labels. The
inactive coordinate of the initial centered indicator is nonzero. Thus
the $n-1$ strict masks give a basis.

The final caveat about extra states outside a patch is unnecessary for
these lines. For $t<0$ the decreasing lines and center win. For $t>L$
the increasing lines and final tail entry win, with the center replacing
that entry if $n=2q$. The inactive constant stays negative and the
$q$th score stays nonnegative on the entire real line.

In any nonempty relatively open patch choose a closed square
$(u_0,v_0)+[0,s]^2$ in the simplex interior. Use the affine arguments
$L(u-u_0)/s,L(v-v_0)/s$, evaluated at the three simplex vertices to
set the public blocks. Choose $C$ and then $\epsilon$ for these new
values. All $(n-1)^2$ strict pairs now occur inside the square and no
others arise anywhere. This preserves the binary count and any uniform
gap on the grid. The public instance may depend on the patch. There is
no claim that a fixed instance realizes every pair in every patch.

## Geometry and scope

The completed candidates have readout norm $\epsilon$, full norm one and
candidate-query dots $\epsilon b_i(q_j)/C$. Query Gram $2I$ and all
readout vectors are fixed across completions. Formula (3) restores the
unit diagonal while preserving the centered form. On $\mathbf1^\perp$
the positive term of order $\gamma$ dominates the Schur correction of
order $\gamma^2$. Subtracting the prescribed Gram then costs only
$O(\epsilon^2)$ for fixed public lines. Strict positivity permits small
independent changes to either side of $\gamma\rho$ in every off-diagonal
entry of the update Gram. Each mask is strictly
selected by some full query, so equal full candidate lengths force its
centered sum to have positive dot with that query in every completion.
The diagonal answers are fixed. Symmetry and the independent signs
give exactly $\binom{n-1}{2}$ fixed-length bits.

With fixed features $h_i$ and bias-free readout initialized at $e_*$,
the logit derivatives in the readout, $w$ and hidden table are
$(h_i,u_i,0)$. Logistic loss at zero halves all gradients. The table
must remain outside the free inputs. The result isolates a LESSER
direction question after all scores are known. It gives no individual
cutoff savings for T or prevalence estimate on trained models.

## Replay

Run from the repository root with Python 3.11.15 and the standard library.

~~~sh
D=artifacts/tc-followup/reviews/three-query-path
shasum -a 256 -c "$D/inputs.sha256"
python3.11 -B "$D/check.py" | diff -u "$D/check.txt" -
(cd "$D" && shasum -a 256 -c SHA256SUMS)
~~~

The [replay](check.py) checks every real interval, crossing and cutoff
choice for all $k$ at $n=4,\ldots,12$ and $64$. It tests both grids
for those small cases and $k=1,16,32,48,63$ at 64. The second uses
$(u_0,v_0,s)=(0.2,0.6,10^{-4})$. At $\rho=4/5$ it checks exact
update Grams and $G-2n\epsilon^2 I\succ0$, sufficient since the visible
Gram has trace below $2n\epsilon^2$ by the chosen $C$. All sign strings
are tested for $n=4,5$, both constant strings thereafter. Cholesky
and classifier finite differences are numerical cross-checks at $n=4$
and $(64,16)$. The [output](check.txt) records the counts.
