# Square output blocks through twice their side length

Extension of [the scalar note](closedness.md), SHA-256 `b3e237bbcb1ecc779cd0b3a414a1d219da0364777ce36ffbc417ea39ddf515ba`, for `artifacts/tc-overnight/shared/theory/source-rank.md` at `40977a9`. Independent review pending.

Each observed edge of a finite simple bipartite graph carries a whole real $d\times d$ matrix, $d\ge1$. The free, uncapped decoder assigns $Z_v\in\mathbb R^{d\times k}$ at every vertex and returns $Z_x Z_y^\top$ on a row-column edge. Thus $Z_y^\top$ is the actual private word. For an edge traversed in reverse use the transpose of its label, writing $M_{yx}=M_{xy}^\top$. This convention allows a path argument in either orientation.

## Classification

* For $1\le k<2d$, the observed prediction set is closed exactly when each component with edges is complete bipartite.
* For $k=2d$, set aside complete bipartite components. The observed prediction set is closed exactly when no remaining component contains a simple cycle with a marked edge such that every vertex except possibly the two endpoints of that edge has degree at least three. Every remaining component passing this test permits every table of matrix labels. Degrees and cycles here refer to **block vertices**.

Complete components always contribute closed rank-constrained matrix sets, and components use disjoint variables. The second test is linear in the block graph size by the forest and short-path test of Theorem 1 in the scalar note.

The second result applies verbatim when every physical block height and width is a multiple of $d=k/2$. First split each into groups of $d$ scalar rows or columns, replicating all its edges between the corresponding groups. Run the test on that graph. The groups' factors concatenate freely into legal words. A cap on physical word norms would need separate treatment after splitting. For arbitrary group sizes at most $d$ and $k\ge2d$, passing the test is still sufficient by padding and restriction on the noncomplete components. At $k=2d$ and group sizes at least $d$, a failing marked cycle still obstructs closedness by restricting to $d$ coordinates per group and padding the witnessing factors by zeros. These last two implications use opposite size hypotheses.

### The three corners below twice the side length

In a connected noncomplete component a shortest path between opposite nonadjacent vertices contains an induced three-edge path. Write its three corners as $11,12,21$. Put $h=\min(k,d)$. On the leading $h$ coordinates use row factors $\epsilon I_h,I_h$ and private factors $I_h,\epsilon^{-1}I_h$, padding all unused coordinates and vertices by zeros. The observed corners converge to $0,I_h,I_h$ there. The last two require the two factors at corner $11$ to have row rank $h$, while the zero forces their row spaces to be orthogonal. This would require $2h\le k$. The same proof works in any block format in which the four active vertices each have size greater than $k/2$, using $h=\lfloor k/2\rfloor+1$.

### The obstruction at twice the side length

Use the scalar construction of Theorem 1 on the block graph. Replace each scalar-case vector $(u,v)$ by $[uI_d\ \ vI_d]$. Every scalar product becomes that scalar times $I_d$. Each interior vertex of the odd path has an outside edge carrying $I_d$ and the marked edge carries $I_d$. Thus every cycle factor in an exact realization has row rank $d$. Consecutive row spaces on the remaining path are orthogonal $d$-planes in $\mathbb R^{2d}$, so each is precisely the orthogonal complement of the preceding one. The path has odd length, contradicting the marked edge's label. This argument excludes all matrix factors, including those with no tensor form.

### The completion construction at twice the side length

Call a vertex high when its degree is at least three. On a passing component the high vertices induce a forest. A chain through low vertices of length two or three between high vertices joins different trees. With no high vertices, assign the row vertices $[I_d\ \ tI_d]$ for distinct $t$. Any two such frames stack to an invertible matrix, so each column can satisfy its at most two prescribed block products.

For a high tree choose any full-row-rank frame at its root. Given such a parent $A$ and arbitrary label $L$, solve $AX_0^\top=L$ columnwise. Let $W$ have rows a basis of $\ker A$. Then $X=X_0+tW$ also solves the equation. For all but finitely many $t$ it has full row rank, as some $d$-column minor has nonzero leading coefficient. This extends a tree or any chain with one free end. No invertibility of $L$ is required.

Arrange that full-rank frames $A,B$ in different high trees have invertible stacks $[A;B]$ when on the same side, and invertible $AB^\top$ when on opposite sides. Here $[A;B]$ denotes vertical stacking. To do this process the trees successively, acting on one entire tree by $Z_x\mapsto Z_xT$ on the row side and $Z_y\mapsto Z_yT^{-\top}$ on the column side for one invertible $2d\times2d$ matrix $T$. This preserves all its labels. Each determinant condition against a preceding frame is a nonzero rational function of $T$. Indeed either action can carry a given full-rank frame to any other, and one can choose a complementary frame for the stack or the preceding frame itself for the product. Clearing denominators and multiplying these finitely many nonzero polynomials and $\det T$ gives a nonzero polynomial, nonvanishing somewhere over the reals.

As in the scalar note, each remaining low path with two attachments forms a chain from fixed full-rank $A$ to fixed full-rank $B$. These endpoints can be the same vertex on a longer chain. Write $[L;R]$ for the corresponding stack of two labels.

* For two edges, solve $[A;B]X^\top=[M_{ax};M_{bx}]$. The stack is invertible. $X$ may be singular in the sense of deficient row rank.
* For three edges $a,x,y,b$, choose $X=X_0+tW$ as in the tree construction with $AX^\top=M_{ax}$. Since $AB^\top$ is invertible, the row space of $B$ meets $\ker A$ trivially. Thus $[W;B]$ is invertible and $\det[X;B]$ is a degree-$d$ polynomial in $t$ with nonzero leading coefficient. Choose a nonroot. Solve $[X;B]Y^\top=[M_{xy};M_{by}]$.
* For four edges, choose a middle frame $Y$ stacking invertibly with each endpoint. Both determinant polynomials in $Y$ are nonzero, so their product is nonzero somewhere. Solve the two length-two systems separately. On longer chains use the full-rank extension until four edges remain.

No low vertex belongs to two chains. This supplies simultaneous factors for all prescribed labels, including zero and rank-deficient blocks.

## A sharp loss constant with matrix words

Use the same seven draws, labels, masses and fixed encoders as in the scalar note. Replace each product $C_\ell$ by $C_\ell I_d$. A literal source uses $X=[d_I I_d\ \ 0]$ and $Y_\ell=[(C_\ell/d_I)I_d; c_{\ell,J_\ell} I_d]$ with the positive row labels and numerical column tags of that note. Put $k=2d$. Cap the **operator norm of each decoded word** by $A\ge1$ and use unnormalized squared Frobenius loss. Then
$$
  F_d(A)=\min\{L_1:L_2=0\},\qquad
  \lim_{A\to\infty} A^8 F_d(A)=d/30.
$$
The scalar construction tensored with $I_d$ respects the operator norm cap and multiplies both losses by $d$. It gives the upper bound. The marked cycle still precludes simultaneous zero losses. The positive-budget construction in the scalar note likewise attains $L_1=0$ with $L_2=d/(5A^4)$.

For the lower bound take a minimizer, which exists by compactness. Set $\eta=\sqrt{10F_d(A)}\to0$ and take $A$ large enough that $\eta<1$. Each interior factor $Z_i$, $1\le i\le4$, participates in a product within Frobenius distance $\eta$ of $I_d$, because the pertinent mass is at least $1/10$. Its least singular value is therefore at least $(1-\eta)/A$ by the partner's norm bound. The endpoints have full rank since $Z_0 Z_5^\top=I_d$. Write $Z_i=S_i Q_i$ with $S_i=(Z_i Z_i^\top)^{1/2}$ and $Q_i Q_i^\top=I_d$, and put $P_i=Q_i^\top Q_i$, $E_i=Z_i Z_{i+1}^\top$. The exact second budget gives $E_4=0$.

For rank-$d$ orthogonal projections $P,R$ in dimension $2d$, expanding the traces gives
$$
 \|P-(I-R)\|_F=\sqrt2\|PR\|_F,\qquad
 \|P-R\|_F=\sqrt2\|(I-P)R\|_F.
$$
Apply the triangle inequality along $P_1,I-P_2,P_3,I-P_4,P_5$. It gives
$$
 \|(I-P_1)P_5\|_F\le\sum_{i=1}^4\|P_iP_{i+1}\|_F
 =\sum_{i=1}^3\|S_i^{-1} E_i S_{i+1}^{-1}\|_F.
$$
The equality uses the row isometries and $E_4=0$. Split $Z_0Z_5^\top$ by inserting $P_1+(I-P_1)$. The first term is $E_0 S_1^{-1} Q_1 Z_5^\top$. The second is $Z_0(I-P_1)P_5 Z_5^\top$. Thus
$$
 \sqrt d\le \frac{A^2}{1-\eta}\|E_0\|_F+
     \frac{A^4}{(1-\eta)^2}\sum_{i=1}^3\|E_i\|_F
 \le \sqrt{F_d(A)}\left(\frac{5A^4}{(1-\eta)^2}
                   +\frac{30A^8}{(1-\eta)^4}\right)^{1/2}.
$$
The task-one masses give the last inequality. This proves the matching lower limit without a restriction on singular directions or simultaneous diagonalizability.

The classification does not settle arbitrary block graphs above twice the block side length. For example, at $k>2d$ the orthogonal complement of a full-rank frame is larger than a $d$-plane. The odd-path argument then loses its forcing step.

## Reproduction

In this directory run `OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B block.py` and compare its output with `block.txt`. The fixtures use rational arithmetic for dimensions two and three. They check inverse stacks with singular labels, changes of basis preserving tree products, the three-corner approximation, the projection identities and the matrix construction on the seven draws. They provide finite consistency checks. The general claims rely on the arguments above.
