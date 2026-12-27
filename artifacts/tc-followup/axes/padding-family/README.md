# What width can buy for every supplied private space

Take the [incidence family](../threewise-source/README.md#setting) at minimum weight rank with **any** supplied private row space $S$. Apply its [finite test with arbitrary zero padding](../threewise-source/README.md#an-integer-test-with-arbitrary-padding). Either that test passes and fully independent draws attain $(P,N_2)$ at some finite width, or it fails and
$$
  \boxed{\displaystyle \max(D_1-P,D_2-N_2)\ \ge\ \frac{c}{\sqrt k}}
                                                                    \tag{1}
$$
under mutual independence of every triple of scalar letters. Here $c>0$ depends on the fixed source. With independence in fours the right side can be replaced by a positive constant. Both conclusions allow optimizing the gauge and outer axes at every width. In particular **allowing both errors a little slack** does not remove the order of the obstruction.

This is a proof of the lower bounds. The separate [replicated construction](../padded-triples/README.md) gives the corresponding upper order under triple independence even keeping $D_2=N_2$. The [rank-14 derivation](../padding-gap/README.md) shows the arithmetic explicitly for one source. Here no rationality condition is needed. [Endpoint audit](../../reviews/threewise-source/review.md) · [Width audit](../../reviews/independent-width/review.md) · [Checked simplex inequality](../../reviews/simplex-price/review.md) · [Controls](check.py)

## Setup

For the oriented incidence $D$ of the complete graph on $n\ge5$ vertices, put $s=\binom n2$, $m=s+n$, $a=1/2$, $0<b<1/(2n)$ and $J=\operatorname{diag}(c_j)$ with distinct $0<c_j<1$. Use
$$
 C=[C_1\ C_2]=\begin{pmatrix}a I & J\\ bD & 0\end{pmatrix},\qquad
 P=sa(1-a)+2sb(1-b),\qquad N_2=\sum_j c_j(1-c_j).
$$
Write $C=AB$ with $\operatorname{rank}A=m-1$ and $\operatorname{row}B=S$. The weight image $W$ consists of columns with bottom sum zero. Enlarge the inner width only by padding with zeros. Choose one common invertible inner change and real orthogonal outer axes, common on the left and separate on the right, all fixed before the draw. The centers are in range. Each scalar rounds adjacently on $\{-1,0,1\}$ with its prescribed mean. The sender sees both requests, draws the weight once and can coordinate all draws subject to the stated independence. Product means are correct by pair independence. Loss is expected squared Frobenius error. The decoder gets the real axes free. Charge $2k(m+2s)$ bits including all padding.

Suppose the test fails. To disprove (1) would require a sequence with $\epsilon=\max(D_1-P,D_2-N_2)\ge0$ and $\sqrt k\,\epsilon\to0$. For the stronger assertion with fours suppose only $\epsilon\to0$. All constants below are for fixed $C,W,S$, independently of width.

## The axes can move only linearly in the error

Pass to a convergent subsequence of the outer transformations. For an output mean $t$ its second moment is at least $|t|$. The [endpoint geometry](../dependence/README.md#geometry-at-the-endpoint) and the [stabilizer](../threewise-source/README.md#setting) therefore allow signing and permuting so that the oriented products $T_i$ converge to $C_i$ and the limiting exterior spaces are $W,S$. More precisely the limiting turns preserve the pair. Compose them out in describing the outer orbit, so we can write
$$
 T_i=L C_i R_i^\top,\qquad L,R_i\to I ,
$$
and the spaces are $LW$ and $S\operatorname{diag}(R_1^\top,R_2^\top)$. No such composition is performed on a rounded array. We only reparametrize the real centers. All matrix norms are equivalent at the fixed outer dimensions. Use $|\cdot|_1$ for the sum of absolute entries.

For $T_2$, the nuclear dual contraction $L[I\,\,0]^\top R_2^\top$ tends to coordinate inclusion. Off the matching support its entries have magnitude at most $1/2$ eventually. Thus $|T_2|_1-\sum c_j\le\epsilon$ implies that its off-support absolute sum is $O(\epsilon)$. The left and right Grams are within $O(\epsilon)$ of the diagonals obtained by keeping only the matching entries of $T_2$. Those diagonal squares tend to distinct positive $c_j^2$ on the top block, with the other left entries zero. The eigenvector equations for eigenvalue $c_j^2$ give $O(\epsilon)$ on every other coordinate of its two singular vectors by the fixed gaps. The positive coordinates at $j$ then tend to one with errors $O(\epsilon^2)$. Consequently $R_2=I+O(\epsilon)$ and $L=\operatorname{diag}(I,O)+O(\epsilon)$ with $O$ orthogonal and tending to identity. Indeed the last block has Gram $I+O(\epsilon^2)$ by orthogonality, so use its polar factor.

Set $R=R_1^\top$ and $J_0$ the inclusion of the centered vertex space $E=\mathbf1^\perp$ into $\mathbb R^n$. Let $V=O|_E$. Then $T_1$ differs from $(aR,bVDR)$ stacked vertically by $O(\epsilon)$. The [entrywise estimate](../dependence/README.md#geometry-at-the-endpoint) gives
$$
 (a-nb)(|R|_1-s)+b(|VD|_1-2s) \le O(\epsilon).
$$
Both terms are nonnegative. For $R\to I$, the total diagonal deficit from one is at most the sum of squares of off-diagonal entries, by normalization of each column. Hence $R-I=O(\epsilon)$.

For $U=V-J_0$, let $H$ be the absolute sum of $UD$ outside the incidence support. Since $DD^\top=n I$ on $E$, the unchanged signs on the support and the isometry identity give
$$
 |VD|_1-2s= H+\langle D,UD\rangle
             = H-\tfrac n2\|U\|_F^2.                                \tag{2}
$$
Locally $H\ge c_0\|U\|_F$ for some $c_0>0$. Otherwise normalize a sequence of nonzero $U\to0$ to unit Frobenius length and take a limit $Z$. The derivative of the isometry identity gives $\langle z,Zz\rangle=0$ on $E$. Row $i$ of $Z$ annihilates each $e_j-e_l$ avoiding $i$, so it equals a multiple $\alpha_i$ of coordinate $i$ on $E$. Testing $e_i-e_j$ gives $\alpha_i+\alpha_j=0$ for all distinct indices. Thus all vanish, contradicting unit length. This proves $U=O(\epsilon)$. In particular the two exterior space projectors differ from those of $W,S$ by $O(\epsilon)$, since the only bottom weight directions lie in $E$.

We have $T_i=C_i+O(\epsilon)$ and the sum of all nonnegative second moment surpluses over the absolute means is $O(\epsilon)$. Every variance tends to $|t|-t^2$ for the corresponding original target $t$. At every target zero it is $O(\epsilon)$.

## Removing the individually available edge directions

Call an edge free if the unit row at its first-task coordinate belongs to $S$. Denote by $J_H$ the coordinate projection deleting just those free coordinates. Then $S J_H\subseteq S$. Keep the entire second block. For a channel let $Q=xy^\top$ be the full matrix of products of centers and $Q_H=x_{\rm bottom} y^\top J_H$. Use $d_{ij}(Q)=\operatorname{dist}(Q_{ij},\mathbb Z)$.

For any output $Z$ under triples the centered scalar letters are orthogonal. Their covariances with $Z$ equal the partner means times the respective variances. For $u=|x_i|,v=|y_j|$, $p=uv$, $d=d_{ij}(Q)$, projection onto these letters gives
$$
 \operatorname{Var}Z\ \ge\sum_{\rm channels}
   [v^2u(1-u)+u^2v(1-v)]
 =\sum_{\rm channels}[d(1-d)-u(1-u)v(1-v)].                          \tag{3}
$$
The summand is at least $2p^{3/2}(1-\sqrt p)\ge d^{3/2}/2$ by considering $p\le1/2$ and $p\ge1/2$ separately. Thus the distance sum at a target zero is $O(k^{1/3}\epsilon^{2/3})=o(1)$ by Hölder. The sum over all cells and channels is $O(k^{1/3})$. Under fours the subtracted term can be dropped from the variance bound, by expanding $Z^2$ directly. Then use $O(\epsilon)$ at zeros and $O(1)$ overall.

**Small channels**, with $\max|Q_{ij}|<1/2$, have $\sum |Q_H|_1=o(1)$ over those channels. In fact for a rank-one matrix exactly in the original spaces the following bound holds for some finite $K$.
$$
 |Q_H|_1\le K \sum_{(i,j)\ \text{a bottom target zero}}|Q_{ij}|.       \tag{4}
$$
To see it, normalize the nonzero restricted matrix to absolute sum one. It has rank one, bottom column sums zero, rows in $S$ and zeros at the deleted columns. These are compact constraints with rank at most one. A limit with no forbidden entries could use just one nonfree edge, since every nonzero column uses both its endpoints and all columns are proportional. This would place that edge's unit row in $S$, a contradiction. The restriction only deletes entries, proving (4).

For the actual channels project the column and row into the original spaces. The resulting matrix differs from $Q$ by $O(\epsilon)|Q|_1$ in absolute sum. Use (4) there, then sum the errors. Small channels have $|Q_{ij}|=d_{ij}(Q)$, so the total projection error is $O(\epsilon k^{1/3})=o(1)$, or $O(\epsilon)$ with fours. The zero terms already sum to $o(1)$. This proves the assertion. Using the **full** matrix to declare a channel small is important in this step.

**Large channels.** At each retained nonzero bottom cell $(i,j)$ the sum of subtracted terms in (3) is $o(1)$. First, $\sum v(1-v)$ on large channels is bounded, by using a weight entry of magnitude at least $1/2$ in each such channel and summing (3) over all output rows of column $j$. Fix $\eta>0$. Channels with $u(1-u)\le\eta$ thus contribute at most a constant times $\eta$. There are only boundedly many others for fixed $\eta$. Each has some private magnitude at least $1/2$, so it contributes at least $\eta/4$ to the sum of (3) over all columns of row $i$.

On any sequence of those remaining channels take a limit of both center vectors. Every forbidden product is integral. The bottom weight has sum zero and has a fractional entry, hence at least two. Every nonzero private entry would have to correspond to a first-task edge joining all fractional coordinates. There is at most one such edge, and the limiting row lies in $S$. Therefore $v\to0$ at the nonfree coordinate under consideration. This makes the remaining sum vanish. Send $\eta$ to zero. With fours this entire step is unnecessary.

## Reconstruct a finite independent design

For each retained nonzero bottom cell the mean tends to $\pm b$. By the small and large channel arguments, $\sum d(1-d)\le b(1-b)+o(1)$. For $H'=\sum d$, the triangle inequality modulo one gives $H'\ge b-o(1)$, and $H'\le2b(1-b)+o(1)<1/2$ eventually. But
$$
 H'(1-H')+\sum_{\ell\ne h}d_\ell d_h=\sum d(1-d).
$$
Hence $H'\to b$ and $\max d\to b$, using monotonicity up to $1/2$ and $H'(H'-\max d)\le\sum_{\ell\ne h}d_\ell d_h$. All other distances together vanish.

Mark the largest contribution in distance for every such cell. There are only finitely many marks, allowing a subsequence with constant coincidence pattern and convergent marked restrictions $Q_H$. Round all remaining $Q_H$ to integers entrywise. The total change tends to zero by the preceding estimates, also at the target zeros. Every recurring integer matrix in this finite alphabet has rank at most one, columns summing to zero and rows in $S$ since it is the limit of restricted matrices with vanishing errors. After finitely many steps no other matrix occurs. The sum of the integer matrices is bounded because the total target and marked sums are bounded. Pass to a subsequence with constant integer sum and take one finite realization of that sum. Counts of its canceling terms need no uniform bound.

Together these limiting real and finite integer channels give the exact bottom target after deleting free edges. Restore each deleted edge with a single incidence weight and the private row $b e_j^\top$ in $S$. For the top use one unit weight per row with the corresponding row of $C$. Embed the bottom and top contributions on disjoint outputs. Each nonzero target has just one noninteger term. All channel matrices have rank at most one and entries in range. A nonzero channel factors using a column at a largest absolute entry and the corresponding row divided by that entry. This preserves the two exterior inclusions and both factors are in range. Fill out $S$ with extra bounded directions paired with zero weights. The product spans $W$ and the [orbit criterion](../network-width/README.md#contract-and-orbit) gives an invertible gauge after finite padding. Independent draws give the correct means and adjacent output values, contradicting failure of the exact test. This proves (1) and its four-wise counterpart.

## Consequences and boundary

For the [two rank-matched sources](../threewise-source/README.md#two-hyperplanes-at-five-vertices), one uses 19 channels. In the other, edges outside the circulation are free, yet the integer correction fails. This proof therefore separates the rates on **those same products, ranks and dimensions**. Replacing the actual input space by its dimension erases the distinction. Unequal second diagonal values, a strict gap $a>nb$, minimum weight rank, and a fixed source as width grows enter the proof. No claim is made for other objective functions, independent requests or charged real axes.

The [controls](check.py) test the tangent equations, the exact signed length identity and the importance of projecting away only available directions. Run at the repository root.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/axes/padding-family
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
