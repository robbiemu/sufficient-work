# Audit of the row and column proof

**Supported.** This internal Codex AI review checks [the proof](../../axes/column-coupling/README.md) at SHA-256 ec653ddb303816ea2a6fb533bc31f39d4560cc6a28d55db2aed8e5dc0eab8a47 and manifest 15e791d283151fa659a79db2dab76b735ee1f0b5d90f4ff8d119889b2662645e. The [inputs](inputs.sha256) pin the comparison. I found no counterexample to (1) under the stated diagonal compression hypothesis. This establishes [(S)](../../plans/column-price.md) for arbitrary positive singular values and [(P)](../../plans/weighted-planes.md) when at least one amplitude on each plane is minimal in its list. The contact statement classifies **cost pairs**. Repeated joint singular groups allow rotations within the group.

## Checking (1)

With the proof's notation, $G^\top G$ has coefficients two on interior angles and one at either endpoint in the $R$ frame. Thus $G-Y$ is a contraction, including the right kernel. The rank-zero case is immediate. Strict overshoots of one form a matching because each squared row and column length is at most two. Pairing their sign mask with the two projected contractions gives the two nuclear norms as upper bounds. Exchanging $P$ with the selected row projection preserves the nonzero compression spectrum, and the summand $\sqrt x+\sqrt{1-x}-1$ vanishes at zero and one. The triangle inequality over the frame rows then gives $D(P)$, also for an empty matching.

In (2), a matching entry can exceed its allowance only with like signs and $L>1$. Each other entry can supply at most one column share and one row share. The two shares add to one. For $S=3t/5+2r/5\ge L-1$, the dual tail bound $\sqrt{2-g^2}<2-g$ makes (3) strict. For $S<L-1$, expanding $L(g-p)$ leaves the coefficient $(1-1/L)a_i-(a_i-1)_+=m_i-a_i/L$ in (5). Multiplying by $L$, the discarded terms at $a_i\ge L$ are nonpositive. Below $L$ the coefficient times $w_i$ is exactly $b_i(L^2-a_i^2)$. Substituting $Me=Lf+x$ and $M^\top f=Le+y$ gives both minus signs in (6). The bounds on $b_i$ follow by increasing $a_i$ up to one in the first branch and using $a_i<L$ in the second.

Here is a check of the row bound without extending the frames. Put $Q=RR^\top$. Then
$$
 K-pe=G^\top(f-pYe)-p(I-Q)e+
 R\operatorname{diag}(pw_i-5b_i/2)R^\top e.
$$
The first two terms are orthogonal. Their sum has squared norm at most $2(1-p^2)-p^2\|(I-Q)e\|^2$. The last operator has spectrum in $[(p-5/4)d,pd]$, including zero, since $0<g-1\le p\le1$. Subtracting its spectral interval midpoint times $e$ before projection costs at most $5d/8$. Adding $p$ gives the strict upper bound $\sqrt3+5d/8<2$.

For the column, $\langle v,q\rangle-\|q\|^2$ sums the nonnegative terms $\alpha_i^2(a_i b_i/\theta)(w_i-a_i b_i/\theta)$. Subtracting the squared pivot of $Ge-q$ bounds the squared tail by $3-2g+\|f-u\|^2-\|f-u-q\|^2<(2-p)^2$. For the other endpoint the squared nuclear norm is at most $22/9+2(2/3)=34/9$ by the Gram determinant. The dual test with $f$ and the normalized tail has norm at most one. These bounds give (7). For a nonzero tail, the left side of (3) after moving the pairings across is strictly below $S-(1-p)(L-1-S)\le S$. Both zero tails give an isolated singular pair and equality in (3).

### A pivot requiring its row

Use $a=(16/9,1)$, both cosines $3/5$, and top rows of $U$ equal to $(4,3)/5,(-3,4)/5$. Copy this pair into rows three and four for the perpendicular partners. Take $R$ with rows $(3,4)/5,(-4,3)/5$. The active rows of $M$ are
$$
 \begin{pmatrix}4/3&-7/9\\0&4/3\end{pmatrix}.
$$
At the first pivot $g=168/125$ and $W_{11}=14/125$. The column tail vanishes, yet $(L-1)(g-1)-W_{11}=1/375$. The row share pays $1064/5625$ even though $2r/5=14/45<L-1$. Thus a column alone can fail inside branch (4). Splitting the first input axis across two coordinates in proportions $(575,48)/577$ leaves a positive deficit $1601/4993935$ with a nontrivial right kernel.

## Contacts and transmission

Assume interior angles as in (8). Equality requires like signs and $L\ge1$ at every overshoot. The strict local argument isolates all pivots above one. No tails consume slack, so the other entries in the rows and columns of unit pivots also vanish. Outside the larger pivots the diagonal of $W$ is zero. Since $w_i>0$, the range of $W$ is exactly the right singular space above one. It is spanned by the larger pivot axes, each already a singular vector.

For $N$, equality in the absolute row sum bound gives disjoint columns. Lowering $h_i$ to one costs zero only when each row with $0<p_j<1$ uses solely unit scales. Splitting the normalized columns on the matching rows and their complement preserves orthogonality. Equality with total row length allows one entry per column on each side. Each pivot row has $0<p_j<1$ since $f=U\alpha$. It therefore selects one end of a two-entry column and every such column occurs once. Their charges sum to $D(P)$, forcing equality in the square root bounds on each $g$. Strict concavity fixes a common cosine throughout the support of $\alpha$. Now $V\alpha$ is the selected normalized column up to sign, so this support has $h_i=1$ and $a_i=L$. Orthogonality counts at most the dimension of each joint group. This accounts for every $a_i>1$ and a subset of unit ties, including the empty case.

Dividing by the larger priced minimum makes $a_i>1$ imply $h_i=1$. Ties occur only at one in these units. Restoring the prices gives the assignments in descending ratio order. Integer products with the conditional means bound each excess $E_t$ below by its entrywise value $e_t$. At a declining contact with budget $b$, value $F(b)$ and supporting price $\lambda>0$,
$$
 E_1-F(b)=\lambda(b-E_2)+(E_1-e_1)+\lambda(E_2-e_2)
       +[e_1+\lambda e_2-F(b)-\lambda b].
$$
All terms on the right are nonnegative for a feasible deterministic policy. Along an optimizing sequence tending to contact they vanish. The outer rotations have a convergent subsequence, and the continuous entrywise costs therefore attain the same pair. The inner change of basis can be unbounded without changing this argument.

The reducing planes lie in the shared image because their two active directions span them. The [partial identity lift](../../../tc-overnight/shared/theory/nuclear-axes.md) extends there first. Contraction bounds the active fields, and a common finite kernel multiplier handles both remaining blocks. Adjacent private rounding with a fixed shared weight then attains the entrywise costs. Conditional mixing preserves the bounds and needs one mode bit with free supplied axes.

The [independent replay](check.py) uses amplitudes $(1,1/2,1/2,1/2)$ and $(1/2,1/2,1/2,3/4)$, with cosines $(3/5,12/13,4/5,7/25)$. Column $i$ uses directions $(1,0)$ and $(c_i,s_i)$ on rows $2i-1,2i$. The second product has a fifth zero column. Use shared weight $\operatorname{diag}(2I_9,0)$, inputs with the first nine target rows halved and final rows constant $17,-37$ respectively. For the chosen output rotation $L$ fixing the last two axes, use inner transform $\operatorname{diag}((L|_9)^\top/2,37)$. This costs 380 scalar bits. Integrating one uniform draw across both inputs checks all 16 assignments. At price one the second excesses are $13,23,26,36$ in units of $1/65$. The face midpoint $(49/130,193/650)$ requires random axes. Mixing the endpoints uses one extra supplied mode bit.

General (P), deterministic values between contacts and the [full finite-rate criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here. A next question is how to price the pivot row when both amplitudes exceed their minima on one plane.

## Replay

Python 3.11.15 reproduced the supplied transcript exactly. Run from the repository root with assertions enabled. Both comparisons should be silent.

~~~sh
set -e -o pipefail
for d in artifacts/tc-followup/axes/column-coupling artifacts/tc-followup/reviews/pivot-coupling
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS && python3.11 -B check.py | diff -u check.txt -)
done
~~~
