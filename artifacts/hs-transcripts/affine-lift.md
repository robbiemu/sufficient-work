# What an affine Hadamard construction can reveal

The [outer amplification](../h-geometry/amplification.md) turns a loose mask guarantee into exact bounded integer products. Could a more general embedding make one such product reveal the action on many independent directions, and so force identification? There is a limit even if the embedding can mix different physical rows, columns, and input tables.

Let $A_b$ range **independently** over all raw sign Hadamards of orders $t_b\ge4$. Suppose the public construction
$$
 M(A)=M_0+\sum_{b,i,j} A_b[i,j] C_{bij}                              \tag{1}
$$
is a raw order-$D$ sign Hadamard for every tuple. The coefficients are fixed real matrices. The only access to the actual tuple may be through **scalar entries of $M$**. Charge all such access, including setup, with unrestricted computation. In particular there is no free oracle for a source cell omitted by the construction.

**Product bound.** For an integer $u$ with $\|u\|_\infty\le B$, $B\ge1$, either $Mu$ or $M^\top u$ takes at most
$$
             8D+\sum_\alpha Q_{t_\alpha}(D^3B^2)
             \qquad\text{with}\qquad \sum_\alpha t_\alpha\le6D,           \tag{2}
$$
where $Q_t(V)$ is worst-case deterministic scalar depth for a product in either orientation on an arbitrary order-$t$ source, with integer input bounded by $V$. The calls, including their directions, can be chosen before seeing any answers. They can use both orientations. The individual trees may be fully adaptive. With direct scalar access to the sources, $7D$ in place of $8D$ suffices.

**Information retained.** Every physical cell is constant or a known signed copy of one source entry. Call a source full if all its entries occur. Then
$$
 \sum_{b\ {\rm full}} t_b\le D,\qquad
 \#\{\text{distinct source cells used from all other sources}\}\le D.     \tag{3}
$$
Thus for the resulting family $\mathcal M$ and the full raw families $\mathcal H_t$,
$$
 0\le \log_2|\mathcal M|-\sum_{b\ {\rm full}}\log_2|\mathcal H_{t_b}|\le D.
$$
The same two inequalities hold on replacing each log count by optimal deterministic identification depth. For the upper bound read the exceptional cells and identify the full sources separately. For the lower bound the transcript identifies every full source. Run the [remaining-depth adversary](../h-geometry/amplification.md#the-direct-sum) independently on those sources, fixing the others arbitrarily. Each physical query decreases the sum of remaining depths by at most one.

Consequently cheap bounded integer products on the sources suffice for **bounded integer products** of (1) at near-linear scalar cost, whereas identification of a full source can still be required for identification of $M$. Below we give a [mask consequence](#loose-masks-with-small-column-groups) for a class that includes arbitrary affine constructions inside the independent blocks of an outer amplification. We use no overlap hypothesis on the addresses of the product trees or of selectors for different inputs.

## A Gram matrix with two repeated off-diagonal patterns

Consider vectors $v_0,v_{bij}$ such that
$$
 \left\|v_0+\sum_{b,i,j} A_b[i,j]v_{bij}\right\|_2^2
$$
is constant over the tuple. For a product use $v_0=M_0u$, $v_{bij}=C_{bij}u$, with raw squared norm $D\|u\|_2^2$. This works also for real $u$. Let $V_b$ have columns $v_{bij}$ in row-major order. The ranges of the $V_b$ are mutually orthogonal and orthogonal to $v_0$. Writing $t=t_b$ within one source, its Gram matrix has the form
$$
               G_b=V_b^\top V_b=P\otimes I_t+I_t\otimes Q+E,            \tag{4}
$$
where $P,Q$ are symmetric with zero diagonal and $E$ is diagonal.

Indeed, fix any tuple and independently change the signs of all source rows and columns. Each nonconstant sign character in the squared norm has coefficient zero. Single cells and pairs from different sources give the stated orthogonalities. Within one source consider distinct rows $i,k$ and distinct columns $j,l$. The coefficient for the four signs, divided by two, is
$$
 A[i,j]A[k,l]\langle v_{ij},v_{kl}\rangle
 +A[i,l]A[k,j]\langle v_{il},v_{kj}\rangle .
$$
The product of the two source rows is balanced. Permuting columns realizes both relative signs between the two summands since $t/2\ge2$. Both inner products vanish. The coefficient for two column signs at $j,l$ gives
$$
           \sum_i A[i,j]A[i,l]\langle v_{ij},v_{il}\rangle=0.
$$
The products of the two columns run over all balanced signs by row permutations. Exchanging a positive and negative position shows that the inner product is independent of $i$. This is $Q_{jl}$. Exchanging rows and columns gives $P_{ik}$.

Apply this observation first to one **scalar** physical cell, whose squared value is one. Its Gram matrix has rank at most one. A nonzero $P_{ik}$ would give the submatrix $P_{ik}I_t$ on rows $\{i\}\times[t]$ and columns $\{k\}\times[t]$, of rank $t$. The same holds for $Q$. The Gram matrix is therefore diagonal, and at most one scalar coefficient, counting the constant, is nonzero. It must be $1$ or $-1$. In particular different nonzero $C_{bij}$ have disjoint supports.

For the product write $r_b=\operatorname{rank}G_b$. Then $\sum_b r_b\le D$ by orthogonality of the ranges. For the first inequality of (3), take a real $u$ outside the kernels of the finitely many nonzero $C_{bij}$. Each full source has $r_b\ge t_b$ by the same submatrix argument, or by the positive diagonal of $G_b$ when both $P,Q$ vanish.

## Paying for sources with missing entries

An ordinary product tree on $A_b$ could ask about a missing entry even when the desired answer does not depend on it. Here is why we can instead read all the represented entries of those sources in $D$ probes altogether.

Use the symmetric matrices
$$
             S_{bij}=\begin{pmatrix}0&C_{bij}\\ C_{bij}^\top&0\end{pmatrix},
             \qquad \{X,Y\}=XY+YX .
$$
Applying (4) for all real $u$ in both orientations and using equality of symmetric quadratic forms gives the following identities. Distinct sources anticommute. In a single source, entries with distinct rows and distinct columns anticommute, and for distinct indices
$$
      \{S_{ij},S_{kj}\}=R_{ik}\ \text{independent of }j,\qquad
      \{S_{ij},S_{il}\}=T_{jl}\ \text{independent of }i .
$$
Suppose $S_{i_0j_0}=0$. Then $R_{i_0 k}=T_{j_0 l}=0$ for all other indices. Every $R_{ik}$ commutes with every generator $S_{am}$ of this source. If $m\ne j_0$, express $R_{ik}$ using column $j_0$. Both factors anticommute with $S_{am}$, even in the same row because $T_{j_0m}=0$. If $m=j_0$, express it using any other column and use the same argument. The transposed reasoning works for every $T_{jl}$. Products of two factors also commute with generators from other sources.

Restrict now to generators from sources having a missing entry. All anticommutators of **distinct** generators commute with every generator. So do their squares by
$$
                 S^2U-US^2=S\{S,U\}-\{S,U\}S .
$$
These squares and anticommutators are commuting real symmetric block diagonal matrices. Decompose $\mathbb R^D\oplus\mathbb R^D$ into their joint eigenspaces. Each such space $F$ is preserved by every generator and splits into its output and input parts $F_o\oplus F_i$ by block diagonality. On $F$ the square of **any** linear combination of generators is a scalar times the identity. The combination on $F$ is therefore invertible or zero, since it is symmetric.

The restrictions of their span to $F$ have dimension at most $\dim F_o$. If $F_i=0$, all restrictions vanish by the off-diagonal form of a generator. Otherwise evaluate at any fixed nonzero vector of $F_i$. This is injective on the restricted span by the invertibility alternative, and takes values in $F_o$. Summing over the spaces bounds the dimension of the entire span by $D$. The nonzero generators are linearly independent by disjoint supports. This proves the second inequality of (3). In particular the physical scalar probes needed here can be selected from the public coefficients.

## Extracting the bounded product directions

For a full source fix (4), put $r=r_b$ and let $k$ be the largest rank of $P[I,J]$ with disjoint $I,J$. Then $kt\le r$ by taking the submatrix of $G_b$ on $I\times[t]$ and $J\times[t]$. Choose disjoint sets of size $k$ with an invertible minor. When $k=0$, use $P'=0$. Otherwise set
$$
                L=P[:,J]P[I,J]^{-1}P[I,:].
$$
For $a\notin J$, $c\notin I$ and $a\ne c$ we have $L_{ac}=P_{ac}$. This follows directly on rows $I$ and columns $J$. Else adjoin row $a$ and column $c$ to the minor. The enlarged sets are disjoint, so the Schur complement vanishes by maximality.

Replace rows $J$ and columns $I$ of $L$ by those of $P$. The result $P'$ agrees with $P$ off the diagonal, hence is symmetric. Its row space lies in the span of
$$
             P[I\cup J,:]\quad\text{and}\quad e_i^\top\ (i\in I).
$$
Indeed the unreplaced rows start in the span of $P[I,:]$ and change only on $I$. Thus $P'$ has rank at most $3k$, and the displayed generators use **no inverse entries**. Likewise obtain $Q'$ of rank at most $3r/t$, with equally short generators from $Q$ and the coordinate rows. The remaining diagonal
$$
              E'=G_b-P'\otimes I_t-I_t\otimes Q'
$$
has rank at most $r+3r+3r=7r$, so has at most $7r$ nonzero entries.

We can now compute $G_b\operatorname{vec}(A_b)$. The first two terms give the vectorization of $P'A_b+A_b Q'$. Apply $A_b^\top$ to the row generators for $P'$ and $A_b$ to those for $Q'$, using at most $6r/t$ products. Read the at most $7r$ entries for $E'$. Every required source probe uses one physical cell by fullness. Since $\ker G_b=\ker V_b$, the answer determines $V_b\operatorname{vec}(A_b)$ by public linear algebra. In particular each source's **separate contribution** is known. For the sources with missing entries use the previous section. Sum and add $v_0$.

Every entry of $C_{bij}u$ has absolute value at most $DB$. The needed entries of $P,Q$ are inner products in dimension $D$ and hence integers of magnitude at most $D^3B^2$. Summing the costs proves (2). With direct access to all sources the Gram calculation works even on the incomplete ones, giving the stated $7D$ version. For $M^\top$ simply transpose the public coefficients.

For $B$ polynomial in $D$, a uniform $\widetilde O(t)$ bound on products with zero-one inputs already suffices in (2). Split positive and negative parts into $O(\log(2D))$ bit planes even when $t$ is much smaller than $D$. The construction can change between calls based on earlier observations if its coefficients are available and its validity holds over the whole independent tuple space for **each** chosen construction. Charge the sum of the individual bounds. With normalized Hadamards multiply by the known square root of the order to recover raw products, or divide raw answers at the end.

## Loose masks with small column groups

Consider $m\ge1$ real bank rows $x_i$ at width $D$ and $\lambda=\sqrt{2\ln(4mD)}$. Use a public partition of the columns into groups $G$ of size at most $K$. Write $q_i$ for $D x_i/\|x_i\|_2$ truncated toward zero coordinatewise, or zero for a zero input, and $q_{iG}$ for its zero-extended restriction. Write $M_b(A_b)=\sum_{a,j} A_b[a,j] C_{baj}$.

For each $b,i$ suppose the **linear maps of a formal source matrix $X$**
$$
                             X\longmapsto M_b(X)q_{iG}
$$
span a space of dimension at most $h$ as $G$ varies. For example $h=1$ suffices if each source occurs in only one group. More generally one can take the maximum number of groups touched by a source. The rank test is public. With $h\le D$, at most $mh$ applications of (2) with $B\le D^4$ suffice for a shared mask satisfying
$$
               \|M(s\odot x_i)\|_\infty
                      \le (\lambda\sqrt K+1)\|x_i\|_2 .                 \tag{5}
$$

Indeed, for each $i$ take $h$ linear combinations of the $q_{iG}$ with coefficients in $\{0,\ldots,D^3\}$ so that for every $b$ the corresponding combinations of maps span their full space. For dimension $l>0$ a suitable $l$-minor for the first $l$ combinations is a nonzero polynomial of degree $l$, since one can select basis maps. Under uniform independent coefficients it vanishes with probability at most $l/(D^3+1)$ by the polynomial root bound (induct on variables using the leading coefficient in the last variable). There are at most $D^2$ active sources by the cell description. A union bound gives existence and enumeration finds the coefficients. The vector bound uses disjoint supports. Recover each source contribution separately as above, then all $M q_{iG}$ by linear combination and addition of the known constant part.

For example, suppose each source is confined to a private block split into two groups. Take the sum of all restrictions and a second combination giving the first and second groups of **each** block signs $+1,-1$. For a given source write $z_1,z_2$ for its two contributions. It returns $z_1+z_2$ and $z_1-z_2$ in these combinations. Thus two calls per input suffice however many blocks there are.

Give each group an independent fair sign. For every physical row $p$,
$$
      \sum_G |(M q_{iG})_p/D|^2 \le K\|q_i/D\|_2^2\le K .
$$
The exponential bound for signed sums and a union bound give signs with peak at most $\lambda\sqrt K$ simultaneously on all rounded unit inputs. Find them by enumeration using the known group outputs. Rounding changes each unit input by at most one in $\ell_1$, proving (5). Every compatible table has the same group outputs. In particular, for $m\le D$, polylogarithmic $h$ and $\lambda\sqrt K+1\le D^{1/2-\epsilon}$, cheap bounded products give a deterministic $\widetilde O(mD)$ scalar bound for this loose goal. The group assumption is only sufficient. Even for a single unrestricted source $M=A$ the formal maps for nonzero disjoint restrictions are linearly independent, so this argument may need one product per group.

### An equivalence on amplified requests

Fix $0<\epsilon<1/2$. For each large admissible $t$ take a dyadic $J$ with $D=Jt$ polynomial in $t$ satisfying
$$
                 D^\epsilon\ge4t^2,\qquad
                 \sqrt{2t\ln(4D)}+1\le D^{1/2-\epsilon}.
$$
Such a choice exists by increasing the fixed polynomial exponent. Consider the loose single-input goal at these widths on affine constructions with public column groups of size at most $t$, each source confined to one group. This includes an outer Walsh on $J$ blocks with **arbitrary separate affine lifts** of order $t$ inside them. For all such constructions and inputs, near-linear deterministic probes at peak $D^{1/2-\epsilon}\|x\|_2$ are equivalent to near-linear deterministic probes for bounded integer products on arbitrary source orders. For a dyadic-only version take all source orders dyadic too.

Sufficiency is (5). For necessity take the special case
$$
          M[(a,p),(b,j)]=W_J[a,b]A_b[p,j]
$$
and repeat the indicator of any $S\subseteq[t]$. At a leaf each signed block product still varying among compatible sources has range at least two on some output coordinate. At outer row zero the ranges add by independence, and their sum at each inner coordinate is at most $2D^{1-\epsilon}$. Thus at most $tD^{1-\epsilon}\le J/4$ blocks can vary. The [direct sum](../h-geometry/amplification.md#the-direct-sum) gives depth at least $3J/4$ times the one-source optimum for returning signs on $S$ with their exact product. Apply [signed-digit recursion](../h-geometry/amplification.md#removing-the-selectors-signs) to get the product bound. The larger polynomial width here gives room for (5) even for $\epsilon$ close to $1/2$.

Thus merely replacing the blocks in this amplification by affine constructions does not give a stronger necessary condition than bounded products. Whether bounded products themselves force near-linear counting or identification remains open. The [many-input overlap argument](many-masks.md) imposes an additional restriction on the paths. Our converse on this class uses no such restriction and does not yield the sharp [HS criterion](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

## A communication consequence and boundaries

The product calculation also applies to a matrix depending on a second party's private data. Alice has the independent sources. For each fixed Bob input, Bob knows a valid affine construction (1) and a bounded integer vector. Bob sends the directions, orientations and scalar addresses from the direct-source version of (2). Alice sends back the values. If source indices and orders are polynomially bounded in $D$ and $B$ is polynomial in $D$, the total is $O(D\log(2D))$ bits in two messages. Bob can compute the whole product, including for a signed task by choosing all signs positive. Bob's dependence can be arbitrary. No protocol revealing physical path endpoints is needed, unlike the hypotheses in [the wiring bounds](../h-geometry/wiring.md). This is a ceiling on communication lower bounds in this setting. It does not make Bob's private description available to a scalar probe algorithm.

For a small example use two order-four sources and
$$
                        M=\begin{pmatrix} A & B^\top\\ A &-B^\top\end{pmatrix}.
$$
On input $(x,y)$ the Gram blocks are $2I\otimes xx^\top$ and $2yy^\top\otimes I$. For $x=(1,2,-1,3)$ the hollow part of $2xx^\top$ has maximal disjoint rank one. With $I=\{1\},J=\{2\}$ the completion above keeps the first two diagonal positions zero and fills the last two with $2x_j^2$. It has rank three and leaves eight diagonal corrections in the order-16 Gram matrix. Here one can see the two required source orientations directly. A source contributing only its entry $A[1,1]$ as a global sign on a public Hadamard instead has just one represented cell and requires no source product.

At order two, $(A_{11}+A_{12}+A_{21}+A_{22})/2$ is a sign on all eight raw Hadamards and is no signed copy of a cell. Multiplying a public Hadamard by this sign shows why the copy statement assumes $t_b\ge4$. The product bound alone can include orders one and two. Orthogonality between different sources still holds, so each varying physical cell involves only one source. For each small source with $r_b>0$ read a basis of the represented linear forms, at most four cells. The constant term on each such cell vanishes by orthogonality to the scalar coefficient. This costs at most $4r_b$ and replaces the Gram extraction for that source.

The [row-local simulation](adaptive-contrast.md) permits nonlinear procedures within a source row. Here arbitrary placements and both orientations are allowed, but (1) must be affine across the **independent** inputs. For instance $P_y[a,b]Q_b[y,j]$ in a [rank-one grid](../h-geometry/blocks.md) is generally bilinear if both sets of factors are private. Flipping the two factors independently gives a product of two sign bits at a cell, which cannot be affine in them. Orthogonality only on earlier surviving completions can also invalidate the sign and permutation tests in (4). A remaining question is whether one can obtain a comparable bound for less structured bilinear constructions with neither side's coefficients public. All depth assertions above leave computation between probes unrestricted.
