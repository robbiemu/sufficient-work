# Lifting diagonal and Gram data to symmetric tensors of orders three and four

This is the linear algebra used in [the degree-four lower bound](degree_four.md). Work with real arrays on $H=\mathbb R^{p\times q}$, where $d/2\le p,q\le d$ and $d$ is sufficiently large. Use the Euclidean norm for a list of entries, including a matrix viewed as a vector. In an operator norm, inputs and outputs use these Euclidean norms. Thus, for example, a map into matrices uses the Frobenius norm on its output.

## Three contractions and two ways to group indices

For $r=3,4$ send a symmetric $r$-tensor $T$ to $\mathcal C T=(L,A,B)$ by
$$
 L_{f;C}=T_{f,f,C},\qquad
 A_{iu;C}=\sum_j T_{ij,uj,C},\qquad
 B_{jv;C}=\sum_i T_{ij,iv,C}.
$$
Here $f$ or $ij$ denotes a cell and $C$ is a list of $r-2$ cells. The following compatibility conditions suffice.

1. The entries are symmetric within each side of the semicolon. The row and column sums of $L$ give $A_{ii}$ and $B_{jj}$.
2. For any remaining list $E$ of length $r-3$,
$$
 \sum_i A_{iu;iv,E}=\sum_j B_{jv;uj,E}.                              \tag{1}
$$
3. For $r=4$, any two contractions on disjoint pairs commute. More precisely let $C_\alpha$ be any one component of $L,A,B$ viewed as a linear functional on two indices. Write $D_\alpha$ for its prescribed matrix on the other two indices. Require $C_\alpha(D_\gamma)=C_\gamma(D_\alpha)$ for all pairs. This includes $L_{f;g,g}=L_{g;f,f}$.

Each condition holds for every $\mathcal C T$. For (1), both sides sum $T_{ij,uj,iv,E}$.

Write $\|T\|$ for the operator norm with one index against two at order three or two against two at order four. For arrays without full symmetry take the maximum over all such groupings. Give the data the size
$$
 \rho=\max\left(
   \|L\|_{\rm op},\ \|A\|_{\rm op}/\sqrt d,\ \|B\|_{\rm op}/\sqrt d,\
   \|A^\times\|_{\rm op}/d,\ \|B^\times\|_{\rm op}/d
 \right).                                                           \tag{2}
$$
The first three matrices group indices at the semicolon. The last two terms apply only at order four and $A^\times_{ic,ue}=A_{iu;c,e}$, with the analogous convention for $B$.

**Lifting lemma.** Every compatible triple has a symmetric preimage with $\|T\|\le K\rho$ for an absolute $K$. At order three the part on three distinct cells has trilinear norm $O(\rho/\sqrt d)$, that is, this bound holds when tested on any three unit vectors. At order four the part on four distinct cells has Euclidean norm $O(\rho/\sqrt d)$ along any one index with the other three fixed. In these last two statements set entries with any repetition to zero before taking the norms.

Here is the projected version. Let $P,Q$ be orthogonal projections on row and column spaces, and $\Pi$ a projection on $H$ below $P\otimes Q$. Suppose $\Pi e_f=0$ on a set of fixed cells. For all other cells assume $\|(1-\Pi)e_f\|\le\epsilon$ and suppose
$$
 0\le dP-\operatorname{Tr}_J\Pi\le d\epsilon^2 P,\qquad
 0\le dQ-\operatorname{Tr}_I\Pi\le d\epsilon^2 Q .                     \tag{3}
$$
Here the partial traces sum out columns and rows respectively. Require the data to have the support of projected contractions. This means $L$ vanishes at fixed $f$, $A=PAP$ and $B=QBQ$ in their first two indices, and all remaining indices $C$ are supported on $\Pi$. For sufficiently small $\epsilon$ there is an exact symmetric preimage supported on $\Pi$ in every index and of norm $O(\rho)$. It is a sum of projected ordinary lifts of triples of geometrically decreasing size.

## Norm accounting

The map $\mathcal C$ has norm at most one in (2). Extracting a diagonal contracts Euclidean norm and summing out an index costs at most $\sqrt d$ by Cauchy. For the crossed norm sum at most $d$ compressions of a two-against-two grouping.

Specifying any bounded number of equalities or inequalities among row labels, or among column labels, costs at most a constant factor in every norm used below. For equality of two labels, multiply each by the same independent fair-sign array indexed by labels and average. Each realization acts by diagonal signs on the individual slots. Inequality follows by subtraction. The same observation applies to equality of cells.

First fill all repetitions from $L$. The value whenever two cells equal $f$ is the entry of $L$ with the other indices after the semicolon. When two choices are possible they agree by compatibility. The corresponding tensor has norm $O(\rho)$. Indeed take each possible equal pair, insert the tensor $\mathbf 1_{f=g} L_{f;C}$ and use equality masks to count each entry once. If the pair lies on one side of the grouping this is an isometric embedding of $L$ or its transpose. If split, it is block diagonal with blocks each a vector or a matrix of Frobenius norm at most $\|L\|_{\rm op}$. Subtract its contractions. The residual has $L=0$, zero diagonals of $A,B$, and at order four it has $A_{iu;c,c}=B_{jv;c,c}=0$ by commuting with the cell diagonal. Its size is $O(\rho)$.

Two operations will be used to fill distinct cells.

* Inserting the row demand and spreading it over a fresh column uses
$$
  U_{ij,uk,C}=\mathbf 1_{j=k}\, A_{iu;C}/q .                         \tag{4}
$$
The insertion for $B$ exchanges axes. For the grouping at the semicolon the norm in (4) is $\|A\|_{\rm op}/\sqrt q$. At order four the other groupings have norm $\|A^\times\|_{\rm op}/q$ because the column label just gives repeated blocks. At order three a grouping on $ij$ alone costs at most $\sqrt p\,\|A\|_{\rm op}/q$. For fixed $j$ the image of $x_i$ is the list over $u$ of $A^\top(x\otimes e_u)/q$. Thus all these bounds are $O(\rho)$. At order four a one-index fiber has norm at most $\|A\|_{\rm op}/q$, by fixing the other three indices in (4). At order three contraction against unit matrices $X,Y,Z$ gives $|\langle XY^\top,A Z\rangle|/q\le\|A\|_{\rm op}/q$. Constant rescalings, permutations of slots and masks preserve these bounds up to absolute factors.
* When filling two sets of demands $r_v,b_j$ with common total $S$, the complete rectangle with $s$ labels $j$ and $t$ labels $v$ has the solution
$$
  x_{jv}=r_v/s+b_j/t-S/(st).                                      \tag{5}
$$
There is also a solution for equal lists of length $q$ with $j=v$ forbidden,
$$
 x_{jv}=\frac{(q-1)(r_v+b_j)+r_j+b_v-qS/(q-1)}{q(q-2)}
 \quad(j\ne v).                                                    \tag{6}
$$
Summing verifies both formulas. We use (6) on four slots with columns $j,j,v,v$. Here $r_v/q,b_j/q$ are instances of (4) up to masks and slot permutations. The term $S/q^2$ is obtained from $r_v/q$ by averaging the label $v$ over all column permutations on the two slots carrying $v$. Make this average before imposing $j\ne v$. It preserves the norm and the fiber bound. The swapped terms $r_j/q,b_v/q$ exchange the two column labels while keeping the row labels. When each side of a grouping sees both labels this is a permutation on each side. For the grouping separating the equal-column pairs, restrict each side to its equal-column subspace and view the operator as a $q$ by $q$ block matrix with blocks on row coordinates. Exchanging the column labels transposes the block indices. The norm increases by at most $q$, since each block has norm at most the original norm. Formula (6) multiplies these swapped terms by $O(1/q)$. Their fiber bound after this factor follows even from the single-entry bound $O(\rho/(q\sqrt d))$ on at most $d^2$ cells. All the terms of (6) therefore preserve the promised estimates.

Whenever we add a partially filled symmetric tensor, subtract its contractions before the next step. Each subtraction preserves compatibility, and the size remains $O(\rho)$ through a bounded number of steps. Symmetric filling below means assigning each listed value to an unordered set of distinct cells, using it on every ordering. It costs only a bounded number of slot permutations and masks. When several enumerations describe the same set they have equal values and a constant multiplicity for that pattern.

## Order three

For $A_{iu;zv}$ with $z\notin\{i,u\}$ use (4) over $j\ne v$, with denominator $q-1$. Such a triple serves only this row equation. Make the transposed assignment for $B$.

The other triples have cells $ij,uj,iv$ with $i\ne u,\ j\ne v$. For each missing corner $uv$ use (5) with demands $A_{iu;iv}$ indexed by $i\ne u$ and $B_{jv;uj}$ indexed by $j\ne v$. The totals agree by (1). This fills every remaining equation.

For the norm of the corner terms, take $R_i(u,v)=A_{iu;iv}$ with the excluded row set to zero. Each $R_i$ has operator norm at most $\|A\|_{\rm op}$ by restriction. The terms in (5) use $R_i/(q-1)$, the column analogue, and a matrix independent of $i,j$ obtained by averaging $R_i$ with divisor $p-1$ and then dividing by $q-1$. For the first term the trilinear bound follows by
$$
 \sum_{i,j}|X_{ij}|\,\|Y_{:,j}\|\,\|Z_{i,:}\|
 \le \|X\|_F\|Y\|_F\|Z\|_F
$$
after bounding the matrix between $Y_{:,j}$ and $Z_{i,:}$. The independent matrix obeys the same bound and the column term uses the transpose. For the one-against-two norm, when $ij$ is the input it is determined by the output $uj,iv$. For each $i,j$ the squared coefficient sum over $u,v$ is at most $O(d\|A\|_{\rm op}^2/q^2)$ by the Frobenius bound on $R_i$. When $uj$ is the input, $j$ is retained and for each $i$ apply $R_i^\top$ to the input column at $j$, then sum squared norms over $i$. When $iv$ is the input, $i$ is retained and $R_i$ is applied once for each $j$. This proves the asserted operator bound too, including the independent and transposed terms.

## Order four

Draw a cell as an edge between its row and its column. A row equation $A_{iu;c,e}$ supplies the two edges $ij,uj$ with $j$ summed out, together with the two displayed edges $c,e$. A column equation reverses the roles. Group demands by the sets of odd-degree row and column vertices. These sets do not depend on the summed label, so distinct groups use disjoint unknowns. Each side has zero, two or four odd vertices. A row equation has at most two odd columns and a column equation has at most two odd rows. The following list, including transposes where indicated, covers every case. We write demands after all preceding subtractions. Values on unneeded sets of four distinct cells stay zero.

### Four odd rows, two odd columns

For $A_{ab;rx,sy}$ all four rows are distinct and $x\ne y$. Use (4) over $j\notin\{x,y\}$ with denominator $q-2$. There is only one common-line pair. Also fill the transposed case.

### Four odd rows, no odd columns

For the partition into row pairs $ab,rs$ use sets $aj,bj,rv,sv$ with $j\ne v$. The demands are $r_v=A_{ab;rv,sv}$ and $b_j=A_{rs;aj,bj}$. Their totals agree because the row contractions commute. Use (6). This formula is symmetric under interchanging the two pairs and their column labels. The case of four odd columns follows by transposition.

### Two odd rows $a,b$ and two odd columns $x,y$

First fill every exceptional demand $A_{ab;ax,ay}$ with sets $ak,bk,ax,ay$ over $k\notin\{x,y\}$, dividing equally by $q-2$. Do this for both choices of distinguished row and also for the transposed exceptional demands. A set of this form has a unique vertex of degree three and serves just one exceptional demand. It also contributes to ordinary demands, so subtract its full contractions.

There are two kinds of ordinary sets.

* For $rk$ with $r\notin\{a,b\}$ and $k\notin\{x,y\}$, sets $ak,bk,rx,ry$ solve demands $A_{ab;rx,ry}$ and $B_{xy;ak,bk}$. The totals agree by commuting the row and column contractions. The omitted terms are the exceptional demands already zeroed.
* For every choice of endpoints $a,x$ among the odd vertices, sets $ak,rk,rx,by$ over the same ranges solve $A_{ar;rx,by}$ and $B_{kx;ak,by}$. The totals agree by (1) with $u=a,v=x,E=(by)$. The omitted terms are diagonal or exceptional.

Each ordinary set serves precisely its two displayed demands. For both kinds, first spread the row demands uniformly over $k$. After subtraction the column demands have zero total, so spread them uniformly over $r$ without disturbing the row demands. These are masked insertions (4). To see completeness, if the two displayed cells of a row demand share a row, the demand is exceptional or belongs to the first kind. If their rows differ, exactly one row coincides with a row of the contracted pair, giving the second kind. Column demands obey the transposed classification.

### Two odd rows $a,b$ and no odd columns

Use the paths $ak,rk,rv,bv$ with $r\notin\{a,b\},\ k\ne v$. The three families of demands are
$$
 A_{ar;rv,bv}\quad(\text{sum over }k),\qquad
 A_{br;rk,ak}\quad(\text{sum over }v),\qquad
 B_{kv;ak,bv}\quad(\text{sum over }r).
$$
Indeed a row demand now has a displayed common-column pair sharing one row with the contracted pair. A column demand must have displayed cells in the two contracted columns and the two odd rows. For fixed $r$ the first two totals agree by commuting row contractions, so use (6) to fill them. For fixed $v$, (1) with $u=a,E=(bv)$ then shows that the residual third family sums to zero over $k$. The excluded rows $a,b$ give a diagonal and a repeated displayed cell, both zero. For fixed $k$ the other total vanishes by (1) with $u=b,v$ there replaced by $k$, and $E=(ak)$. Thus one can spread the residual third family equally over $r$ with denominator $p-2$. Reversing the path gives the same solution by symmetry of (6). Use the transposed construction for no odd rows and two odd columns.

### No odd vertices

The needed sets are rectangles $ax,bx,ay,by$ with $a\ne b,\ x\ne y$. For each row pair $ab$ put $r_x=A_{ab;ax,bx}$, $S=\sum_x r_x$. The symmetric assignment
$$
 x_{ab;xy}=\frac{r_x+r_y-S/(q-1)}{q-2}
 \qquad (x\ne y)                                                     \tag{7}
$$
sums to $r_x$ over $y\ne x$. Its norm and fiber bound follow by (4) and the permutation average used for (6). After subtracting, the remaining $B_{xy;ax,ay}$ sum to zero over $y\ne x$ for every $a,x$ by (1) with $u=a,v=x,E=(ax)$. Use (7) with axes exchanged to fill them. Summing this last addition over $y$ gives zero for every $a,b,x$ by linearity and the just stated zero sums. This completes the unprojected lift.

## Projection onto the prescribed linear subspace

Take the ordinary lift $T$ of compatible supported data and use $\Pi^{\otimes r}T$ instead. The new residual is compatible and supported. Its size is $O(\epsilon\|T\|)$.

For $L$ test against a unit vector in its input slots. The remaining two-index slice $Z$ has $\|Z\|_F\le\|T\|$ by the definition of the norm. The input can already be projected by the support condition. For free $f$, expand the difference of the diagonal of $Z$ and $\Pi Z\Pi$ using $e_f-\Pi e_f$ in turn on the two sides. Sum the squares using $\sum_f\|Z e_f\|^2=\|Z\|_F^2$ and $\sum_f\|Z^\top\Pi e_f\|^2\le\|Z\|_F^2$. The resulting Euclidean error is at most $2\epsilon\|T\|$. On fixed cells it is zero.

For $A$ put $U=P\otimes I$. In its first two slots compression by $U$ leaves the demanded contraction unchanged. For a unit Frobenius test matrix $D$,
$$
 \|(U-\Pi)(D\otimes I)\|_F^2
   =\operatorname{tr}\big(D^\top(\operatorname{Tr}_J(U-\Pi))D\big)
   \le d\epsilon^2.
$$
Here $U-\Pi$ is a projection and we used (3). Pair $UZU-\Pi Z\Pi$ with $D\otimes I$ and expand the difference, giving error at most $2\epsilon\sqrt d\,\|T\|$.

For $A^\times$ test by unit vectors $x,y$ in $\mathbb R^p\otimes H$. Use the embeddings $E_j x=\sum_{i,c} x_{ic} e_{ij}\otimes e_c$. The contractions to compare are the sums over $j$ of the bilinear form of $T$ on $(U\otimes\Pi)E_j x,(U\otimes\Pi)E_j y$ and on $(\Pi\otimes\Pi)E_j x,(\Pi\otimes\Pi)E_j y$. Indeed the first form gives the demand by support. By (3),
$$
 \sum_j\|((U-\Pi)\otimes\Pi)E_j x\|^2\le d\epsilon^2.
$$
Cauchy over $j$ now gives error at most $2d\epsilon\|T\|$. All column estimates follow by transposition. Thus after normalization in (2) the residual size contracts by at most $O(K\epsilon)$. Iteration converges for sufficiently small $\epsilon$ and proves the projected claim.

## Why the crossed norm enters

There are compatible data of order four for which the first three norms in (2) are bounded but every lift has norm growing as $\sqrt d$ or faster. Let $p=q=d=2m$ and split rows into two sets $S,T$ of size $m$, with a bijection $\pi:S\to T$. Use two distinct columns $x,y$. Set $L=B=0$. For all ordered distinct $i,u\in S$ put
$$
 A_{iu;(\pi(i),x),(\pi(u),y)}=\sqrt d
$$
and impose symmetry on both sides of the semicolon, leaving all other entries zero. Every contraction in the compatibility conditions vanishes since the displayed cells have different rows and different columns, with rows outside $S$. The ordinary matrix $A$ has at most four nonzeros per row and two per column, giving $\|A\|_{\rm op}\le\sqrt{8d}$. Yet on row indices $(i,(\pi(i),x))$ and column indices $(u,(\pi(u),y))$ its crossed grouping contains $\sqrt d$ times the all-ones matrix minus $\sqrt d I_m$. Thus $\|A^\times\|_{\rm op}/d\ge(m-1)/\sqrt d$. Every lift has norm at least this large by the contraction bound. The crossed estimates on the fourth-moment residual are therefore an essential input.
