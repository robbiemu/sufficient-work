# Independent check of the graph bounds

**Supported at the stated axes.** I checked [the graph note](../cap-interlace/graph.md) at SHA-256
`bc5247bb6ce7a401e18d77c0fab2b55d9f1fc1ccf05af2f4472322ba9375f193`
against [the weighted plane target](../../plans/weighted-planes.md). This is an internal Codex AI audit. The [manifest](inputs.sha256) pins the evidence. The original replay matched byte for byte. Both bounds and both failed extensions hold. The second proof needs the common padding to accommodate the full complementary dual before restricting its columns.

## Disjoint blocks

For an orthonormal frame $U$ of $S$, the left Grams of $U^\top P_T$ and $U^\top(I-P_T)$ are $K=U^\top P_T U$ and $I-K$. Each eigenvalue $\lambda$ of $K$ contributes $\sqrt\lambda+\sqrt{1-\lambda}-1$ to the folded sum $F(S,T)$. Extra zero or unit eigenvalues contribute zero, covering unequal ranks. The nuclear norms therefore sum to $\dim S+F(S,T)$. Splitting each projection into disjoint blocks gives an upper bound by the triangle inequality.

On a graph block the two rotated dual coefficients are $C=cE-sF_0$ and $D=sE+cF_0$. The two polar tests can be extended independently to isometries in the same padded row space. For a unit $x$, $x^\top Hx=\langle Ex,F_0x\rangle$ has absolute value at most one. The right Grams $I\mp2csH$ share eigenvectors. For each eigenvector at most one singular value exceeds one, by at most $d=c+s-1$. Clipping gives contraction tests against $A,B$, and the residual pairing costs at most $kd$ since $\|A\|_{\rm op},\|B\|_{\rm op}\le1$. This proves (1), including $cs=0$. Equality occurs with $A=I_k,B=0$. Right multiplication by $R$ leaves the nuclear norm unchanged. Bounding the original two nuclear norms by their separate column length sums and charging single coordinates once proves $D(S)+D(T)\ge F(S,T)$.

For a frame row of length $q_j>0$, Cauchy gives $\|M_{j,:}\|_2\ge\sum_i a_i u_{ji}^2/q_j$. Thus $r(M)\ge\sum_i a_i L(S,u_i)$, with $L\ge0$ and $\sum_i L(S,u_i)=D(S)$. Zero rows drop out. A common plane minimum $m=\min(a_i,b_i)$ for every $i$ therefore pays the target $mF$.

## One weighted block

Let $g$ count the extra axes unused by $T$. They may carry mass of $M$. The two projected factors of $M^\top$ have $k$ and $k+g$ columns in graph and complementary frames. Pad both to the same number of rows, at least $k+g$, and take polar isometries $E,[F_0,J]$. Orthogonality within each projected family of singular directions gives the rotated total $\sum_i a_i(1+w_i)$. Keep $J$ unchanged on the unused axes. Complete $E,F_0$ separately to square orthogonal matrices and form $C,D$ as above using the completions.

Now $CC^\top+DD^\top=2I$. The two left Grams commute and their spectral subspaces above one are orthogonal. With $C',D'$ the parts removed by clipping, their ranges lie in those subspaces and their norms are at most $d$. Consequently $C'C'^\top+D'D'^\top\preceq d^2I$. Restricting each residual to its first $k$ columns and appending $g$ zero columns preserves the bound. Undoing $R$ on the lower half preserves it too. The full residual pairing costs at most $d\|M\|_*$. Each clipped block separately pays at most its original nuclear norm, and each column of $J$ costs at most its row length in $M$. There is no need for the clipped blocks together with $J$ to form an isometry. This gives $r(M)\ge\sum_i a_i(w_i-d)$. The two halves of $N$ scale its singular values by $c,s$, giving $r(N)\ge d\sum_i b_i$. Adding proves (2).

**Why the order matters.** For a small test take $R=I_2$, $(c,s)=(4,3)/5$, graph vectors $v_i$, complementary vectors $h_i$ and an unused axis $z$. Use
$$
 U=[(12v_1+5z)/13,\ (20v_2+21h_1)/29],\qquad
 a=(1/2,1),\quad b=(1/2,1/2).
$$
With identity private frames, attaining padded tests are $E=[e_1,e_2]$ and $[F_0,J]=[e_2,e_3,e_1]$. Before completion the oversized left singular lines of $C,D$ have representatives $(4,-7,3)$ and $(3,7,4)$ with dot product $-25$. This rules out using left orthogonality at the rectangular step. The completed argument works. Here $\sum b_i<\sum a_i$ yet (2) exceeds the target by $(12/29-2/5)/2=1/145$.

## Failed extensions

**Radial clipping.** In the note's example take $U=[p,q]$. Then $U^\top V=\operatorname{diag}(\sqrt3/2,1)$ and $U^\top W=e_1/2$, so the displayed dual tests attain both norms. In the $p,q$ basis the first block of $G$ is positive diagonal with entries $(1+\sqrt3)/2,1$. Its two original column lengths coincide and the radial residual pairs with $U^\top$ at its full nuclear norm. The [rational checks](check.py) put this cost above $389/1000$ and $D(T)$ below $371/1000$. Singular clipping costs $(\sqrt3-1)/2<D(T)$. Thus the obstruction occurs even for an attaining dual.

**Individual directions.** On $(e_1,e_3,f_2,f_3)$ I reconstructed the rank-two projector $P$ of the note's graph directly over the rationals. Its diagonal blocks are $c^2I,s^2I$, and its lower left block sends $v_H,w_H$ to $c^2 v_L,-s^2 w_L$. The check verifies $P^2=P$, $Pv=v$ and $Pw=0$. Idempotence makes the lower left block $cs$ times an orthogonal map. The remaining two lines have projectors $A=P-vv^\top$ and $B=I-P-ww^\top$. Their ranges are orthogonal to both $u,z$, since $u,z$ span $v,w$. They complete $u$ to a basis of the original $S$ on those four axes.

Extend the graph on the spare two axes by the line $(c,s)$. Turn the line of $A$ toward $(-s,c)$ there and the line of $B$ toward $(c,s)$ there. In the resulting orthonormal frames the cross-Gram is diagonal with entries $12/13,\cos\epsilon,\sin\epsilon$. This establishes all three ordinary angles directly. On the support of $u$ the new diagonal is
$$
 u_j^2+\cos^2\epsilon\,(A_{jj}+B_{jj}).
$$
The check evaluates these exact masses and brackets the roots by integer squares. For both $\cos\epsilon=1$ and $999/1000$ it gives $4/13-L(S_\epsilon,u)-L(T,v)>1/400$. The latter case has three interior angles. Each failure is confined to a proposed proof step.

## Scope and replay

The right side of (2) covers the target exactly when $\sum_i(a_i-b_i)_+w_i\ge d\sum_i(a_i-b_i)$. This suffices for (P) since entrywise excess dominates row excess. For the dense example the cosines are $4/5,63/65,3/5$, the lower three diagonal masses of $S$ are $(776,701,269)/1521$, and the top sets share two coordinates. I recover $264/325$ against $10/13$.

The test depends on both price and orientation. For instance a rank-three space spanned by $(e_1+e_2+e_3)/\sqrt3,e_4,e_5$ in six dimensions has masses $1/3$ without partners $2/3$, excluding the block form. Rotating it to coordinate axes changes its row excess at unit scales. Using (P) for the [unrestricted conditional frontier](../../../tc-overnight/shared/theory/weighted-planes.md) would require all admissible orientations and prices. General (P) and the deterministic allocation question remain open here. Can the block argument be extended to unequal diagonal masses without the radial step?

Run from the repository root with Python 3.11.15.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/reviews
shasum -a 256 -c "$d/graph-check/inputs.sha256"
for p in "$d/cap-interlace" "$d/graph-check"
do
  (cd "$p" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
done
~~~
