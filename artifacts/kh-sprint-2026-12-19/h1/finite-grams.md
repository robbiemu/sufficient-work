# A complete order-64 example for both conditional Gram tests

The [joint proof](joint_gram.md#finite-checks) has a small example with a planted first moment. It can satisfy **both Gram identities after conditioning on any one sign**, with consistent positive laws on every set of at most five cells, simultaneously. The construction below gives a single instance for the different checks in [the asymptotic argument](conditional_grams.md). This is an example of the limits of a relaxation. There is no claim of an actual signed completion giving the planted score.

## The same first and second moments

Use the Walsh table of order 64. The input is all ones. Let $s_j=(-1)^{j_{\rm low}\cdot j_{\rm high}}$ for the low and high three bits. The only observations are the 64 actual diagonal entries. Put
$$
 M_{ii}=(-1)^{i\cdot i},\quad M_{0j}=s_j/2\ (j\ne0),\quad M_{ij}=0\ \text{otherwise}.
$$
The actual maximum unsigned magnitude of the unnormalized output is 8 by summation on the low bits. The planted mean in row zero gives $65/2>\sqrt{128\ln(256)}$.

Use centered covariance $W$ with diagonal $1-M_{ij}^2$. For distinct $a,b$ set
$$
 W_{(a,j),(b,j)}=-(MM^\top)_{ab}/62\quad(j\notin\{a,b\}),
 \qquad
 W_{(i,a),(i,b)}=-(M^\top M)_{ab}/(64-|\{0,a,b\}|)\quad(i\notin\{0,a,b\}).
$$
Other off-diagonals are zero. This is the [exact covariance check](joint_gram_check.py). Its two partial traces cancel the mean contributions to the off-diagonal Gram equations. It is zero on observed cells and positive semidefinite by diagonal dominance. Every off-diagonal has magnitude at most $1/124$. The larger numerator $1/2$ in the second formula can occur only if one of $a,b$ is zero, in which case the denominator is 62.

## Exact third moments

Use the notation $R_c,T_c,r_i,b_j$ in [(1) and (2) of the conditional proof](conditional_grams.md#third-moments-as-a-transportation-problem). Copy the repeated-index rule. For three distinct free cells with only one pair in a common row or column, use the equal division there. The numerator has magnitude at most $2/124$ because the conditioning cell lies outside both compared lines. In the row equation only the term in the conditioning column can contribute to the covariance products. The transposed statement uses the conditioning row. There are at least 61 eligible summands. The resulting absolute value is at most $2/(124\cdot61)$. Triples with no shared line or all in one line get zero.


For triples occupying three corners of a rectangle with missing corner $(u,v)$ put $I=\{0,\ldots,63\}\setminus\{u,v\}$ and $N=|I|\in\{62,63\}$. The two demand lists are indexed by $I$. Only the diagonal $i=j$ is forbidden within $I^2$. Expanding the products in (2) gives
$$
\begin{split}
r_i&=-M_{uv}(1-M_{iv}^2)+M_{iv} W_{(u,v),(i,v)}
  -\sum_{j\ne v}M_{uj} W_{(i,j),(i,v)},\\
b_j&=-M_{uv}(1-M_{uj}^2)+M_{uj} W_{(u,j),(u,v)}
  -\sum_{i\ne u}M_{iv} W_{(i,j),(u,j)} .
\end{split}
$$
Both lists are within $\delta=1/4+3/124$ of the constant $-M_{uv}$. Indeed each free mean has magnitude at most $1/2$ and each column has absolute sum at most $3/2$. For $u\ne0$ row $u$ has absolute sum one. For $u=0$, $M_{iv}=0$ and the last sum costs at most $(65/2)/124<\delta$.

Write $L=\sum_i r_i=\sum_j b_j$ by the balance proof there (or the integer check below). For $i,j\in I$ with $i\ne j$ set
$$
 D_{(i,j),(u,j),(i,v)}
  =\frac{(N-1)(r_i+b_j)+b_i+r_j}{N(N-2)}
    -\frac{L}{(N-2)(N-1)} .
$$
Indeed the first numerator summed along row $i$ gives $N(N-2)r_i+NL$, and similarly for columns. The common constant contributes $-M_{uv}/(N-1)$. By linearity the absolute value is at most
$$
 \frac1{N-1}+\frac{\delta(2+N/(N-1))}{N-2}<0.031 .
$$

## Genuine five-cell laws

On each set of at most five free cells start with the independent signs of means $M_f$. Write $\psi_f=(X_f-M_f)/(1-M_f^2)$. Multiply the product density by
$$
 1+\sum_{\{f,g\}}W_{fg}\psi_f\psi_g+
   \sum_{\{f,g,c\}}D_{fgc}\psi_f\psi_g\psi_c ,
$$
with sums on unordered subsets. Since $\mathbb E\psi_f=0$ and $\mathbb E[(X_f-M_f)\psi_f]=1$ under the starting law, these densities agree on overlaps, have total mass one, and give the prescribed moments. Observed cells are deterministic. Repeated-index moments follow from $X_f^2=1$.

The only $\psi_f$ with magnitude above one are in row zero, where the magnitude is at most two. The nonzero pair terms thus have products of magnitude at most two, and the nonzero triple terms at most four. At most six triples have three corners of a rectangle. View the cells as edges in the bipartite row-column graph. A 4-cycle has four such paths and a fifth edge can add at most two. Without a 4-cycle each disjoint edge pair can be the ends of at most one such path. A connected graph on five edges has at least four adjacent edge pairs, leaving at most six disjoint pairs. For disconnected graphs at most four triples can lie in a single component of size four or smaller, in total. Smaller sets follow by extension.

The deviation of the density factor from one is bounded by
$$
 10\cdot 2/124 +6\cdot 4\cdot 0.031+10\cdot 4\cdot 2/(124\cdot61)<1 .
$$
Thus the laws are positive. Substituting the moments in the two Gram equations and their centered linear multiples gives the required conditional expectations, using the sign indicators $(1\pm X_f)/2$. This does not test products by two different signs.

[The check](finite_grams_check.py) verifies the covariance, every pair of demand lists, the bounds, and the path count up to relabeling. Run `python3 -B finite_grams_check.py` in this directory.
