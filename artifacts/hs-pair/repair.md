# Charge the search when the number of uncovered columns grows

**Result.** In [the hidden-axis problem](affine.md) allow **polylogarithmically many** uncovered columns in *each* true block. Denote the known upper bound per block by $c\ge1$. Deterministic compact recovery in the promised orientation costs $\widetilde O(d)$ and a shared sharp mask for arbitrary real banks costs $\widetilde O(md)$, including all queries, discovery and arithmetic. Use the project's [exact-real registers](../kh-sprint-2026-12-19/h1/scan.md#statement). No exceptional positions are supplied.

The [first argument](holes.md) used degree depending on $c$ or an expensive search over nearby completions. Here we construct a common sample using approximate inner products. Two size regimes matter. For a large private table we can use [a fast affine circuit](cover.md). For small tables there are so many slopes that packing one computation per slope pays for the dense sums. The circuit bound in the first regime is polynomial in **its own** logarithm. One cannot silently replace that logarithm by the much larger global one in a subpolynomial running time.

## Set up a prediction at each slope

Use the singleton and rectangle tests, degree-free frequency bounds, candidate $K$ and representatives from [the exception argument](holes.md#what-a-possibly-wrong-slope-must-satisfy). Thus each slope has $N=d/|K|$ assigned columns. On each slope use a basis of the evaluation rows $x(y)$ to interpolate the predictions on representatives. This costs $\widetilde O(N)$ per slope. The resulting raw $N$ by $N$ sign matrix $P$ has a known binary factorization of polylogarithmic length. It is correct on **every regular column**, by the spanning argument there. Those regular columns are genuine eigenvectors of the apparent group. They are mutually orthogonal on the representatives. The other at most $c$ predictions may be arbitrary and their actual columns need not yet be eigenvectors. We use no assumption that $P$ is Hadamard.

At this slope find and discard the endpoints of a maximal matching of nonorthogonal pairs of predicted columns. There are at most $c$ edges in the matching since each has an endpoint among the holes. To find a pair among remaining indices $I$, apply the zero-diagonal matrix
$$
                 P_I^\top P_I-N I_{\rm id}
$$
to the vectors of powers $(j^k)_{j\in I}$, $0\le k<c$, using distinct integer names between $1$ and $N$. If any edge remains, a nonzero row with at most $c$ nonzeros exists. A regular vertex incident to an edge has this property, and if none is incident all edges are among the at most $c$ others. Vandermonde invertibility detects such a row. A nonzero answer in any row allows that row of the Gram matrix to be computed in full, revealing an edge. Each product uses [packed binary codes](../kh-sprint-2026-12-19/h1/factor-codes.md) in the appropriate orientation, decoding the first product before the next. The integers have $O((1+c)\log(2N))$ bits before packing, allowed by the same idempotent construction with larger prime powers. This costs $\widetilde O(N)$ per slope, also including all deletions.

Let $B$ in the next three sections denote the surviving $N$ by $N-l$ matrix of mutually orthogonal **predictions**, $l\le2c$. Write
$$
           E=N I-BB^\top,\qquad L=[B\ \ E],\qquad M=2c .
$$
$E/N$ is a projector with diagonal $l/N$, hence the entries of $L$ are integers of magnitude at most $M$. In particular this $E$ can be formed or applied **without** being told which columns are regular.

## A sample that tests every completion

Choose a multiset $Y$ of representatives approximating the uniform mean of **each pair product** of columns of $L$ to absolute error $\epsilon=1/(32c^2)$. Include the diagonal. Below we construct this list from the predictions in the required total work. Let $w$ lie in the range of $E$ plus the span of any at most $c$ columns of $B$. Then
$$
 \left|\operatorname{avg}_{y\in Y}w_y^2-\|w\|^2/N\right|
                            \le \frac{\|w\|^2}{8cN}.                 \tag{1}
$$
Indeed $w=B\beta+Ew/N$ with $\beta=B^\top w/N$ supported on those columns. The sum of the absolute coefficients in this representation through $L$ is at most $(\sqrt c+1)\|w\|/\sqrt N$ by orthogonality and Cauchy–Schwarz. Expand the square. There is no conditioning assumption on a basis chosen from $E$.

For every assigned column $f(a,y)$ predicted to have slope $\mu$, verify the character relation on $Y$ using the small-bias shifts as in [the first argument](holes.md). For each tested representative this certifies the entire orbit. All regular columns already pass globally. For a hole set
$$
              g(y)=\operatorname{avg}_{a\in K}\chi_\mu(a) f(a,y).
$$
It is orthogonal to the regular columns in $B$, so (1) applies, since at most $c$ other columns survived in $B$. A pass gives $|g(y)|=1$ throughout $Y$, hence
$$
            1-\|g\|^2/N\le 1-\frac{1}{1+1/(8c)}<1/c.               \tag{2}
$$
To see why this is enough, let $V$ be the span on **all $d$ rows** of the true holes of this column's private block. It is the orthogonal complement of the true regular columns inside the block's $D$-eigenspace. Both spaces in this subtraction are invariant under $K$ since the shifts commute and the regulars have their true characters on $K$. Therefore $f-\chi_\mu g$ belongs to $V$. Its squared length is $d(1-\|g\|^2/N)$. The projector onto $V$ has diagonal at most $c/d$ by the orthogonal sign basis of actual holes. A failure of the character law anywhere gives a representative where $\chi_\mu f$ has both signs as $a$ varies. At one such position $|f-\chi_\mu g|\ge1$. Cauchy–Schwarz on the projected coordinate vector contradicts (2).

A failed sampled test gives a period cut as before. After a pass on all slopes the actual table on each slope is a sign Hadamard on representatives. For every surviving prediction compare the actual column there on $Y$. A discrepancy vector is zero for a regular column. For a hole it is orthogonal to all regulars in $B$, hence satisfies (1). Equality on $Y$ therefore implies equality everywhere. Read the discarded and the differing columns on every representative, costing at most $3cN$ signs per slope. This gives the exact sign table in compact form. The explicit corrected columns can be appended as separate binary coordinates with one unit bit in the corresponding column code. Their number per slope is polylogarithmic.

## How to build the sample without a quadratic scan

This adapts [centered panel selection](../hs-actions/stability.md#choosing-rows-without-knowing-the-changes) and the [earlier syndrome argument](../hs-cube/syndrome.md#a-panel-with-small-pair-correlations). Pad $B$ with zero columns at deleted positions for uniform dimensions. With $R=8M^4/\epsilon$ an integer, let $F_y(i,j)=L_{yi}L_{yj}$ and $G_X=\sum_{y\in X}F_y$, $G=G_{[N]}$. Start with a term for each ordered pair of columns and each $\sigma=\pm1$, all equal to one. At each chosen row $y$ multiply each term by
$$
           1+\frac{\sigma}{R}\left(F_y(i,j)-G(i,j)/N\right).
$$
The next factor has uniform mean one. Bisect the range of row indices to choose a row keeping the sum at most the old sum, allowing repeats. With $s=\lceil16M^4\epsilon^{-2}\ln(16N^2)\rceil$ choices the desired error holds. A deviation at least $\epsilon$ would make one term at least $\exp(s\epsilon^2/(16M^4))$ by $\ln(1+x)\ge x-x^2$ for $|x|\le1/2$, exceeding the initial bound $8N^2$.

For a proposed part $X$, clear previous factors by multiplying each by $RN$ and use the sum of cleared next factors
$$
           RN|X|+\sigma\big(N G_X(i,j)-|X|G(i,j)\big).                \tag{3}
$$
Sum each product over $i,j,\sigma$, divide by $|X|$ and compare. Clearing and comparison are exact. All unpacked sums have $\mathrm{polylog}(2d)$ bits, for example bounded in absolute value by $8N^3(2RN)^{s+1}$. Use [charged Chinese remaindering](../kh-sprint-2026-12-19/h1/crt.md#charged-construction-and-decoding) with each prime power larger than twice the final bound for its residue.

**Large $N>d^{1/3}$.** Apply [the affine cover algorithm](cover.md) to the distinct predicted columns in binary coordinates. Every true regular column belongs to a flat of at least $N/r$ such columns, because the predictions are exact there. Restriction to the representatives preserves the affine relationships. The label lengths, inverse density and number of possible outliers are polylogarithmic in $N$ itself. Thus the construction gives a deterministic fast linear circuit of size $\widetilde O(N)$ for $P$, including any uncovered columns evaluated explicitly. Deletions and transposition give circuits for $B,E,L$ and $G_X=L^\top\operatorname{diag}(1_X)L$. In the centered panel procedure pack the index $i$. Applying $G_X,G$ to the vector of idempotents gives each packed column by symmetry. Pack previously selected rows of $L$ against the same idempotents. At each ordinary $j$ form all previous factors with these row registers and their ordinary $j$ entries, multiply by (3), sum on $j,\sigma$, decode one integer and sum on $i$. The cleared factors are polynomially bounded combinations of idempotents and their products of degree at most two here. The near-linear circuit can use the raw Walsh butterflies of the cover, so intermediate heights and the final decode fit $\widetilde O(N)$ bits per register. All operations including the $\mathrm{polylog}(2d)$ bisections cost $\widetilde O(N)$ per slope.

**Small $N\le d^{1/3}$.** Instead pack **one index per slope** with the same moduli convention. Use the same dimensions, number of sample positions and number of bisections at every slope. Each residue can follow a different bisection. Pack the row bits and column bits of the predicted binary codes, zero-padded to common length, and the retained-column indicators. This takes $\widetilde O(|K|N)=\widetilde O(d)$ work. At each $(y,j)$ form $B_{yj}$ simultaneously at every slope by the packed product of factors $1-2x_i b_i$ across bit positions and the retention indicator. In this expression both bits are packed. Dense sums and products now form $E$, $G$ and $G_X$ in $O(N^3)$ register operations per computation, including the packed masks of $X$. For a previously selected row use a packed one-hot vector across its possible positions to select its entries. Alternatively pack the indicators of $[y\text{ was selected at step }p]$ for each $y,p$ and sum $F_y$ with these masks for each previous step. Evaluate (3), the products and their sum directly in packed arithmetic. **Only the final sum** is decoded. Compare per slope and repack the new row masks. Each comparison costs $\widetilde O(d)$ for all slopes because $N^3\le d$.

In this second calculation every intermediate before decoding is a polynomial of polylogarithmic degree in the initially packed registers. The bit products have degree at most twice the label length plus one, the two matrix multiplications only multiply this by a constant and the panel product by $s+1$. The intervening sums add at most logarithmically many bits per level. Thus all registers have $\widetilde O(d)$ bits. This uses no fast application on large encoded inputs in the small regime and no simultaneous per-entry unpacks.

There are logarithmically many strict cuts. This proves the asserted total work. Use the same capped guesses as in [the fixed-hole result](holes.md) and its two-group alternative when $t\le4c$. The final [binary factor and orientation calculation](affine.md#a-compact-description-and-one-common-mask) signs the whole bank. Large representative counts even give a fast exact linear circuit after patching the corrected columns. The bound for small counts is for **signing**, with no such circuit required.

## Where the precision is used

For a concrete example in [the switch test](affine.py), use $d=64$, true shifts of order two, apparent shifts on the two lowest bits, and dephase at row and column one. Switch columns $32,34,36,38$ on the rows with bits of weight two and four both set. The predictions at the base give slope one for $32,36$ and slope three for $34,38$. At odd representatives the two pairs exchange slopes. For any of the four columns the residual outside its predicted slope has squared norm $32$. It lies in the two-dimensional complement at the other slope, whose projector has diagonal $2/64$. Thus one entry of magnitude one attains the bound for that complement. The general algorithm only uses the global cap $c$. This tests a supplied action locally. The full order-64 table has 16 genuine translations (all shifts with both bits two and four zero), so this particular four-element group would not survive as a candidate containing all true translations.

Two holes total would not realize this particular exchange. At a slope missing just one regular column, the remaining line is spanned by a sign vector on representatives. Evaluation at the base is nonzero on the entire line except at zero. A column predicted at another slope has zero coefficient here at the base and so on every orbit. This is why the example uses two holes **at each** of two slopes.

The algorithm needs a common character law on all but a few columns, and a way to construct the predictions. An approximate low rank for the squared correlations of two inputs does not supply either. The [tensor obstruction](affine.md#a-boundary-from-orthogonality) applies unchanged.
