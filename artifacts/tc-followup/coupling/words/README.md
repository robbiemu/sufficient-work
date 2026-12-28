# When can two products round every output as well as a scalar?

One shared factor is randomly rounded. Both private factors already lie on the grid. For **every** shared input to achieve the scalar error floor on both products, the stack of the private maps must be totally unimodular. In particular this condition is still necessary if the guarantee is required only in a sufficiently small neighborhood of zero.

If deleting any one active coordinate restores total unimodularity, the story continues beyond the first obstruction. A single distance gives the **amount** of unavoidable excess error. Counting the copies of a few rows in the two tasks then gives every efficient way of dividing that excess. Both the optimal law and the matching lower bound are explicit.

This is a fixed-axis case of [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10). The integrality facts used here are classical. See [Hoffman and Kruskal on integral polyhedra](https://www.jstor.org/stable/j.ctt1b9x27g), [the Camion and Gomory theorem, Theorem 4.1 in the survey on balanced matrices](https://www.andrew.cmu.edu/user/gc0v/webpub/surveyFINAL.pdf#page=18), and [earlier work on unbiased matrix rounding](https://arxiv.org/abs/cs/0604068). The derivation below includes the needed facts and uses them to price the two losses. [Plan](../../plans/deterministic-words.md) · [Small-case tests](../../plans/words-tests.md)

## Model

A shared $m$ by $k$ matrix $A$ has entries in $[-1,1]$. The two supplied right factors $B_t$ of sizes $k$ by $n_t$ have entries in $\{-1,0,1\}$. No transforms, clipping, residuals, quantization of products, or saturation on accumulation. Use a two-bit field for every entry of all three matrices, including grid points and zeros, totaling $2k(m+n_1+n_2)$ bits. Round each scalar between its adjacent grid points with the probability preserving its mean. A joint encoder can coordinate all draws using private randomness. It knows the two maps in advance. The *same* rounded $A$ must serve them both. The decoder does not need the law. The objective is minimum expected squared Frobenius error $D_1$ at $D_2\le b$. These are ceilings on expectations.

Work first with one row of $A$ transposed, $x$. Stack $B_1^\top,B_2^\top$ vertically as $W$, remembering the task of each row. Every decoded entry $Z$ is integer with mean $z=(Wx)_j$. Its least possible squared error with just that mean is
$$
 \phi(z)=\{z\}(1-\{z\}),\qquad \{z\}=z-\lfloor z\rfloor .
$$
Indeed $(Z-\lfloor z\rfloor)(Z-\lfloor z\rfloor-1)\ge0$. Equality in expectation requires precisely adjacent outputs, with integer means fixed. Write $F_t$ for the sum of $\phi$ on task $t$. When each mean is in $[-1,1]$ this is entrywise absolute sum minus squared norm. A nuclear floor can be weaker because the axes are fixed.

Subtract the input floors and delete the now deterministic coordinates. This changes the outputs only by known integer translations. Denote the remaining matrix by $M$ and the fractional means by $p\in(0,1)^d$. The job is to draw $z\in\{0,1\}^d$ with $\mathbb Ez=p$. In the sequel $z$ denotes a word.

## The rule

A matrix is totally unimodular (TU) if every square minor is $0,1$ or $-1$. If $M$ is TU, including the empty case, both floors are jointly attainable.

Otherwise assume deleting any one column makes it TU. Choose a nonsingular non-TU square $B$ from its rows. It uses all $d$ columns. Write
$$
 o=\mathbf1/2,\qquad h=B(p-o),\qquad
 L=\|h\|_1,\qquad \delta=(1-L)_+ .
$$
For $j=1,\ldots,d$, let $r_{tj}$ count rows in task $t$ equal, up to sign, to row $j$ of $B$ on these active columns. Then the set of simultaneously achievable **upper bounds** in second, first order is precisely
$$
 \boxed{\quad (F_2,F_1)+
   \delta\,\operatorname{conv}\{(r_{2j},r_{1j}):1\le j\le d\}
   +\mathbb R_{\ge0}^2 .\quad}                                          \tag{1}
$$
For a TU input take the convex term to be zero. Below the least second coordinate there is no feasible law. Otherwise intersect the lower convex boundary with the budget, extending horizontally after its last vertex. Adjacent vertices can be mixed. When the rows of the square itself split nontrivially between tasks with no repeats or extras, this specializes to
$$
 b<F_2\implies\text{infeasible},\qquad D_1^*(b)=F_1+(\delta-(b-F_2))_+ \quad(b\ge F_2).
$$
In this case both private maps **restricted to the active columns** are separately TU. The original maps may fail this test on columns with deterministic inputs.

## Proof

### Integral cells and the shape of a first obstruction

For a TU matrix $M$, intersect the unit cube with
$$
        \lfloor Mp\rfloor\le Mz\le\lceil Mp\rceil .                       \tag{2}
$$
The constraint matrix stays TU upon appending signed unit rows and row negatives, by determinant expansion. The independent tight constraints at each vertex therefore give an integral solution. Express $p$ as a convex combination of the vertices. Drawing one gives all the required means and output floors.

Now suppose every single column deletion is TU, but the original matrix is not. A bad minor must have order $d$, and any such square $B$ has all smaller minors bounded by one in magnitude. Its determinant has magnitude two. To see this choose a nonzero minor of order $d-2$ (the empty minor is one) and move it to the top left. It has determinant $\pm1$. Eliminate it. The remaining two-by-two Schur complement has entries given by bordered minors divided by that determinant, hence of magnitude at most one. It has determinant of magnitude at most two. This proves the assertion. By cofactors each entry of $B^{-1}$ is zero or $\pm1/2$. If one inverse column has a zero, solving for that column on its nonzero positions uses a full-column-rank proper column submatrix with integer right side. A nonsingular square on those columns has determinant $\pm1$, forcing an integral solution. This is impossible. Thus all entries are $\pm1/2$ and $Bo$ is integral, since $B^{-1}e_j$ differs from $o$ by an integer vector.

For an additional row $v$ of $M$, put $u=vB^{-1}$. Replacing row $j$ of $B$ by $v$ multiplies its determinant by $u_j$. Therefore $|u_j|\le1$. All entries of $u$ are half-odd integers when $v$ has odd support, hence all are $\pm1/2$. For even support they are integral. If $u_j\ne0$ in this case, the replacement square is another bad minor. For $i\ne j$ column $i$ of its inverse is
$$
 B^{-1}e_i-(u_i/u_j) B^{-1}e_j.
$$
It would be integral if $u_i\ne0$. Thus an even row is zero or a signed copy of exactly one basis row. In particular the list in (1) is independent of the choice of $B$ up to permutation.

### Inside the distance-one region

Suppose $L<1$. For every word $z$, the displacement $g=B(z-o)$ is a **nonzero integer vector**, since $B$ is invertible. Its mean is $h$. On basis row $j$ the excess over the scalar floor is
$$
 e_j=\mathbb E g_j^2-|h_j|\ge0,\qquad \sum_j e_j\ge1-\sum_j|h_j|=\delta.
$$
All copies have this same excess, and other rows have nonnegative excess. Decreasing the $e_j$ if necessary to sum to $\delta$ proves the lower bound in (1).

Conversely choose *any* $a_j\ge0$ summing to $\delta$. Put probability
$$
                 (\sigma h_j)_++a_j/2
        \quad\text{on}\quad o+\sigma B^{-1}e_j,\qquad \sigma=\pm1,
$$
where $e_j$ inside the vector formula is the coordinate unit vector. These are binary words, the masses sum to one, and the input mean is $p$. The displacement is $\sigma e_j$. Thus the excesses are precisely the chosen $a_j$. On every odd-support row the two possible outputs are $vo\pm1/2$, consecutive integers, so the scalar floor is achieved too. This proves attainment, including the boundary $L=1$ with zero excess.

### Outside the region

The only possible nonintegral vertex of (2) inside the cube is $o$. Indeed every nonsingular tight system other than a bad square is unimodular. A bad square has inverse entries $\pm1/2$, so the coordinates are either all integral or all half-odd, by the common parity of the integer right sides after summation. Only $o$ fits the latter case.

When $L\ge1$ insert the extra inequality
$$
                  \sum_j \sigma_j (B(z-o))_j\ge1,\qquad
                  \sigma_j=\operatorname{sign}(h_j)
$$
with either sign at zero. It keeps $p$ and all integral vertices because the displacement signs are fixed weakly by (2). If $o$ was infeasible the cut is redundant. Otherwise, on the cut face the displacements are convex combinations of the signed unit vectors. An index can have positive weight only when its basis row permits the signed unit step, because that row's interval has integer endpoints, contains zero after translation and allows the indicated sign. Each such unit-step word lies in the cube, respects all copies and zeros, and meets every odd-support constraint since its center is half integral and satisfies (2). Thus the entire new face is spanned by feasible integral words. Every remaining vertex is integral, and a vertex decomposition of $p$ finishes the proof.

### Necessity even close to zero

If the original stack $W$ fails TU, restrict to a smallest bad minor $B$ by setting all other input coordinates equal to zero. For arbitrarily small $0<t<1$ take the remaining coordinates $x=tB^{-1}e_j$. Their absolute values are $t/2$. On this active system the fractional parts obey $p-o=-(1-t)B^{-1}e_j$. Thus $L=1-t$ and $\delta=t$. Every basis row is represented, so some cost above a scalar floor is compulsory, even though the shared input and both original product norms can approach zero. This proves the universal equivalence in the introduction. If the two private maps are separately TU, deleting any one row of a smallest bad minor leaves a TU matrix. Its full set of basis row types cannot all occur in either task, so there are types exclusive to each task. The positive joint excess can therefore be traded while the separate minima on that small input are the individual floors.

## Examples, implementation and costs

**Two measurements.** With $W$ rows $(1,1)$ and $(1,-1)$, one in each task, the additional loss is $1-|p_1+p_2-1|-|p_1-p_2|=2\min(p_1,p_2,1-p_1,1-p_2)$. At the center the rounded bits can agree or disagree. Each choice makes one task exact and costs one on the other. Their mixtures attain the line. This uses twelve scalar bits.

**Three different policies on one row.** Use the basis $(1,1,0),(1,0,1),(0,1,1)$. Their task multiplicities $(r_{1j},r_{2j})$ are $(0,3),(1,1),(3,0)$. Add $(1,1,1)$ in the first task and $(1,0,0)$ in the second. At $p=o$, the floor in each task is $1/4$. The vertices in second, first order are
$$
                (1/4,13/4),\quad(5/4,5/4),\quad(13/4,1/4).
$$
At ceiling $3/4$ the minimum first error is $9/4$ by an equal mixture of the first two laws. At $p=(3/4,3/4,1/2)$ the distance is one and both floors are attainable. Moving the first mean down by $1/4096$ restores three vertices, moving up by that amount leaves a single one. The message uses 66 bits.

**Outside the test.** Use rows $(1,1,0),(1,-1,0),(1,0,1),(0,1,-1)$, with only the second assigned to task two. At $p=o$ they request different, equal, different and equal bits respectively on their two coordinates. The first two conflict. The last three conflict too. One miss on row two serves both requirements, whereas satisfying row two forces two other misses. The frontier is $D_1^*(b)=2(1-b)_+$ for $b\ge0$. Indeed each conflict needs one miss, and equal mixtures of a bit string and its complement implement the two endpoints. Summing one excess for each conflict separately would overcharge. The column-deletion hypothesis fails. The fields cost 30 bits.

**Combining blocks.** Losses add over independent rows of $A$ with no need for independence in a lower bound. For one shared row one can also partition the output measurements into blocks whose variable supports admit a tree with the following properties. Neighboring blocks share at most one fractional coordinate and the blocks containing any given coordinate form a connected subtree. Solve each block separately. Every block law fixes the same marginal on the separator bit. Sample from a root and then condition child laws on this bit, ignoring events of zero probability. This realizes any combination of block laws simultaneously. Thus take the sum of the convex sets in (1). Starting at their individually least second losses, merge polygon edges by increasing second cost per unit first saving. This is the fractional knapsack rule, proved by exchanging spending on two out-of-order segments. A single final edge can be partial. For two shared bits a common marginal per bit no longer fixes their joint law, as the two-row conflict already shows.

**Work.** [The reference implementation](words.py) is for a single row. Give source coordinates and budgets as Python integers or fractions. The real ternary map entries are normalized to integers after validation, including exact grid values represented as Python floats. It checks minors in increasing order and explicitly declines a smaller obstruction. Exhaustive recognition examines up to $\sum_{j=2}^d\binom dj\binom{n_1+n_2}j$ minors with the second binomial zero above the available rows. Its short determinant routine uses cofactor expansion. This is a finite check for small systems. A deployed solver can instead use a TU test on the matrix and on its single-column deletions. Given the promise and a bad square, a matrix inverse, the counts, a matrix-vector product and sorting $d$ points suffice inside the region. The resulting law uses at most $2d$ words. Outside, the bounded integral polytope has $O(n_1+n_2+d)$ constraints. Follow null directions of the current tight constraints to a vertex, at most $d$ steps. Continue the line from that vertex through the current mean to the next boundary, express the mean as a mixture and recurse on the smaller face. This gives at most $d+1$ words with $O(d^2)$ linear-system and step computations in exact arithmetic. Checking the words, scalar probabilities and expected losses is separate. The arithmetic counts omit bit complexity and random sampling. Direct product evaluation and all transmitted fields remain charged.

**Checks.** [The control script](check.py) classifies every ternary square of orders two and three. It finds 73 and 10,155 TU matrices respectively. There are 8 and 192 minimal bad squares. For each such square, all singleton task splits and all means on the quarter grid in the open cube, 15,696 cases, an independent enumeration of the basic laws on all binary words agrees with the two endpoints and the lower supporting line. The 9,536 non-TU matrices also pass the tiny-witness checks at $t=1/4096$. The rectangular, overlap and dense four-coordinate checks use the same direct enumeration. [Results](check.txt) · [Implementation](words.py). The final two regression checks cover float-valued map labels at an interpolated ceiling and the restriction to active columns when a deterministic coordinate hides a bad minor. The census is a control on an enumerated family. It supplies no trained-model prevalence or timing claim.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/coupling/words
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
~~~
