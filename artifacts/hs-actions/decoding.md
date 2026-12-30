# Exact correction up to the first ambiguous rectangle

For a dyadic order $n\ge2$ let $A$ be any raw sign Hadamard. Give only products on polynomially bounded integer vectors in both directions. Every forward reply may have up to $u$ wrong entries and every transpose reply up to $v$. The positions may be unmarked and depend arbitrarily on the history. Here $u,v\ge1$ are known integer budgets.

**Dichotomy.** If some dyadic factors
$$
              a b=n,\qquad a\le2u,\qquad b\le2v                       \tag{1}
$$
exist, even the row sums cannot always be recovered. Otherwise any polynomially bounded integer product is recoverable deterministically with
$\mathrm{poly}(u,v,\log n)$ calls, $n\,\mathrm{poly}(u,v,\log n)$ additional work and **no scalar reads**. The [rectangle and packed correction](correction.md#a-sharp-product-only-threshold) settle (1) and $4uv<n$ respectively. For a factor of size one the corresponding ambiguity can just use a single row or column negation, splitting the other side between answers as there. We fill the intervening gap. At $n=32$, $u=v=3$, even though $36>32$, no rectangle fits inside six rows and six columns.

Assume henceforth (1) fails and $4uv\ge n$. Then $n>2uv$. Indeed the largest power of two at most $2u$ exceeds $u$ and its complementary factor exceeds $2v$. In this range $\mathrm{poly}(n)$ calls and work suffice for our complexity claim. We will recover **the whole table** here. The proof does not give a practical routine for large error counts. Its near-linear application for polylogarithmic budgets at large orders uses the other branch.

The two ideas are to produce candidate sets with some accurate **whole lines** using repeated products, and then to use the conflicts among the lines to locate even their hidden common errors. The second part uses only orthogonality and signs.

## Two small lists, one for each axis

Choose a prime $p>4096n^4$ of polynomial size by the elementary [prime count](correction.md#locating-the-error). Query every vector
$$
                  x(z)_j=z^j\bmod p,\qquad 0\le j<n,\quad z\in\mathbb F_p,
$$
using ordinary integer representatives, in **both** orientations. Round and clamp replies at the known output bound if necessary. Keep the integer replies and also use their residues. Each row gives a word $w(z)$ of length $p$, intended to be the values of its polynomial of degree less than $n$ with coefficients the signs of the row.

List all such sign polynomials agreeing with the word at at least $p/(4n)$ points. Use [Madhu Sudan's bivariate list interpolation](https://people.seas.harvard.edu/~madhusudan/papers/1996/reeds-journ.pdf). Here the field has polynomial size, so the following elementary deterministic implementation suffices.

* Find a nonzero $L(X,Y)$ of separate degrees at most $\lceil p/(8n)\rceil$ and $16n$ with $L(z,w(z))=0$ for every $z$. There are more coefficients than constraints. For any wanted polynomial $f$, the degree of $L(X,f(X))$ is below $p/(4n)$, so it vanishes identically.
* Divide out all common powers of $X$. For each root $a$ of $L(0,Y)$, append $a$ as the next coefficient, substitute $Y=a+XY'$ and again divide out all common powers of $X$. Continue to depth $n$, trying every field element for the next root. If $a$ has multiplicity $m$, the common power removed is at most $m$, since the coefficient of $(Y')^m$ has valuation $m$. Terms of degree above $m$ in $Y'$ disappear at zero. Thus the sum of the new degrees at zero over the children is at most the parent degree at zero. There are at most $16n$ nodes at any positive depth. Degrees in $X$ increase by at most $16n$ per step. Keep the sign words with the required agreement, verifying them directly. No wanted polynomial is lost, because a formal polynomial solution follows its successive coefficients through the substitutions.

For each $z$ propose a matrix $F$ by choosing in each row the listed word with value $w(z)$ if unique, and using a fixed sign word otherwise. There is a proposal differing from $A$ on at most $u$ whole rows. Indeed fewer than $p/4$ points have a correct residue anywhere the true row was omitted from its list. Fewer than $n(16n)^2n<p/4$ points have any collision between distinct words on one list. At any remaining $z$, every correct entry of that product selects the true row. By transposition we similarly have a list containing a matrix $G$ with at most $v$ bad columns. Try every pair of proposals. No error locations or agreement decisions about the hidden table are supplied.

## Covering conflicts

Analyze a good pair. Let $R$ be the bad row indices of $F$ and $C$ the bad column indices of $G$. Make a graph with vertices the proposed rows and columns. Join distinct row vertices if their proposed rows are not orthogonal, do the same for columns, and join a row to a column when they disagree on their common entry. The unknown bad vertices $R\sqcup C$ cover every edge.

Charge weight $v$ for a row vertex and $u$ for a column vertex. Starting with zero edge weights, for each edge raise its weight until at least one endpoint is saturated, meaning incident weight equals vertex weight. Never exceed a capacity. The saturated rows $I$ and columns $J$ also cover every edge. The weight of the saturated **good** vertices is at most the total capacity of the bad ones, because each of their incident edges runs to a bad vertex. Consequently for $R'=R\cup I$, $C'=C\cup J$,
$$
 v|R'|+u|C'|\le4uv,\qquad |R'||C'|\le4uv<2n.                      \tag{2}
$$
This weighted argument matters for unequal budgets.

### A neighbor names every remaining bad row

Put $H=A/\sqrt n$. The subspace
$$
 \mathcal U=\{z:\operatorname{supp}z\subseteq C',
                         \ \operatorname{supp}(Hz)\subseteq R'\}
$$
has dimension at most one. On this subspace the restricted matrix $H[R',C']$ preserves norm, and its squared Frobenius norm is $|R'||C'|/n<2$. Using $R,C$ instead gives dimension zero.

The transpose of each row discrepancy $F_i-A_i$ at $i\notin I$ lies in $\mathcal U$. It vanishes on all columns outside $C'$ by the absence of uncovered conflicts. It is orthogonal to all true rows outside $R'$ by the same argument on row pairs. In checking a nonzero discrepancy, its own index is already in $R$.

If any such discrepancy is nonzero, its vertex has a **good neighbor** in the original graph. Otherwise its support would lie in $C$, and it would be orthogonal to all true rows outside $R$. This is the zero-dimensional case above. Moreover that same good neighbor sees **every** nonzero row discrepancy outside $I$ because they are all parallel. Indeed a good column tests a coordinate and a good row tests a scalar product. Both are linear in the discrepancy, and a good vertex is never adjacent to another good vertex.

Thus $R\setminus I$ is empty or is precisely the unsaturated row neighborhood of one vertex. The same proof with the axes exchanged applies to $C\setminus J$. Try these $O(n)$ possibilities on each side. This recovers the correct enlarged erasure sets among polynomially many guesses, even if some errors were invisible in all uncovered entries.

## Filling a rectangle and validating the answer

Keep all rows outside the guessed $R'$ and columns outside the guessed $C'$, checking consistency. Require (2). Impose orthogonality against each retained row and column as linear constraints on the erased rectangle. When a genuine completion exists, every row of a homogeneous perturbation transposed lies in $\mathcal U$. Every column lies in its counterpart for $H^\top$. These are each at most one-dimensional, so the space of perturbations has dimension at most one. Discard inconsistent or larger systems. In the line case an entry with nonzero direction has just two possible signs. Check every candidate for signs, orthogonality and agreement with every original product reply to within the allowed **number** of erroneous entries. The true table survives.

For uniqueness, take two survivors. Some query distinguishes all their differing rows simultaneously. There are fewer than $n^2$ field points where any one of the nonzero difference polynomials vanishes, counting the union over all rows. Thus they differ in at most $2u$ rows. Similarly they differ in at most $2v$ columns. On these rows and columns the same dimension argument applies since $4uv<2n$. If distinct, their half-difference $D$ has rank one, so its support is a full rectangle of dimensions $r,c$, and $D$ is the product $s t^\top$ of signed indicators of its sides. Writing the second table as $A-2D$, orthogonality gives
$$
            (At)s^\top+s(At)^\top=2c\,ss^\top .
$$
Hence $At=cs$, first by testing on $s^\perp$ and then on $s$. Taking squared norms gives $nc=c^2r$. Since $rc=n$ this would be (1), a contradiction.

All systems apart from the interpolation use ordinary integer data and rational operations. Enumeration of field elements, polynomial arithmetic, the graph passes, linear solves, table checks and answer tests use polynomially many operations. The first step also shows uniqueness from the polynomial queries without the reconstruction argument. The latter is needed to pay for finding the compatible table. This dichotomy concerns access to inaccurate **products**. It leaves open the cost of getting even the first one on an arbitrary raw input.
