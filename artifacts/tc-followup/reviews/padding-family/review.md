# Simultaneous loss bounds under zero padding

**Supported.** This internal Codex review checks the complete-incidence lower bound with an arbitrary supplied private row space $S$. For a fixed source failing the finite arbitrary-padding test, write $\epsilon=\max(D_1-P,D_2-N_2)$. Every allowed width $k$ obeys $\epsilon\ge c/\sqrt{k}$ under independence in triples. Under independence in fours it obeys $\epsilon\ge c'>0$. The constants can depend on the source. The proof permits a different deterministic gauge and outer axes at every width. The reviewed README has SHA-256 `2b26d84f543eeda68a1a8647c80962703d3ea219a859e66d8ae4d62463fa9907` and its local manifest has SHA-256 `6c3aa2e123789ec87a7ff7b0ff3445a36fabe3e82a352af32448eebd372012db`. [Source](../../axes/padding-family/README.md) · [Source manifest](../../axes/padding-family/SHA256SUMS)

## Stability when both budgets move

The second nuclear floor gives $\epsilon\ge0$. At an axis limit with $\epsilon\to0$, the second matching support, the first simplex inequality and $a>nb$ force the endpoint geometry. Simple positive second singular values and the connected incidence graph preserve the two supplied spaces after restoring signed permutations. Near that limit the nuclear dual has magnitude at most $1/2$ off the matching. Thus the second off-support absolute sum is at most $2\epsilon$. The fixed singular gaps in the two Gram matrices control the top left and second right singular vectors to $O(\epsilon)$. Expanding $VD=(VDR)R^\top$ costs at most $n(\|R\|_1-s)$ because each column of $VDR$ has absolute sum at most $n$. The positive coefficient $a-nb$ then bounds the first right rotation to $O(\epsilon)$. [Endpoint geometry](../../axes/dependence/README.md#geometry-at-the-endpoint) · [Simplex review](../simplex-price/review.md) · [Stabilizer](../../axes/threewise-source/README.md#setting)

An explicit estimate independently checks the bottom turn. Let $U=V-J_0$ on the centered vertex space, represented by a matrix with centered rows. Let $H_i$ sum $|U_{ij}-U_{ih}|$ over pairs $j<h$ avoiding $i$, and $H=\sum_i H_i$. Subtract the mean of the off-diagonal coordinates in row $i$. On the centered space that row becomes $\alpha_i e_i^\top+r_i^\top$, with $r_{ii}=0$ and $|r_{ij}|\le H_i$. For $d=e_i-e_j$, the isometry gives $2\langle d,Ud\rangle=-\|Ud\|^2$, hence
$$
 |\alpha_i+\alpha_j|\le H_i+H_j+\|U\|_F^2.
$$
Three distinct indices give $|\alpha_i|\le3(H+\|U\|_F^2)/2$. Applying the triangle inequality to the diagonal and remainder yields
$$
 \|U\|_F\le (5n/2)H+(3n/2)\|U\|_F^2.
$$
When $\|U\|_F\le1/(5n^2)$, the original support signs persist and $H\ge\|U\|_F/(5n)$. Since $DD^\top=nI$ on the centered space, the exact length increase is $H-n\|U\|_F^2/2\ge\|U\|_F/(10n)$. This bounds the bottom image displacement to $O(\epsilon)$ as required. Each target-zero output then has variance $O(\epsilon)$, by subtracting the sum of absolute oriented means from its task's second moment.

A mixed-budget example uses $n=5$, $b=1/128$, $c_j=j/16$ and full private space. Take the weight $C$ and private identity. Rotate the first top row toward the positive bottom endpoint of its edge by $\tan(\gamma/2)=1/1024$. Independent scalar draws attain both oriented integer floors. The first loss changes by $-15377/16777232$ and the second by $1023/8388616$. This witnesses the possible negative first excess in the definition of $\epsilon$. [Exact check](check.py)

## Many small products and the supplied space

Centered scalar letters are pairwise orthogonal in $L^2$. Projecting the output onto their span gives the variance summands in (3). Every cross-channel covariance with a single letter uses at most three fields. For product magnitude $p=uv$ and $d=\min(p,1-p)$, the summand is $p(u+v-2p)\ge2p^{3/2}(1-\sqrt p)\ge d^{3/2}/2$. Thus at a target zero, Hölder gives $\sum d=O(k^{1/3}\epsilon^{2/3})$. This vanishes along the proposed contradiction sequence. Under four-wise independence the channel-product variances add, giving $\sum d\le2\operatorname{Var}Z$. Four fair bits conditioned on odd parity have independent triples. For the sum of the two pair products the variance attains the projection bound $1/4$, while its four-wise value is $3/8$.

The exponent matters in the distance estimate. With $k=h^2$ products of magnitude $h^{-2}$ from factors of magnitude $h^{-1}$, their distances sum to one for $h\ge2$. Their projection contributions sum to $2(1-1/h)/\sqrt{k}$. This is a test of the inequality. The separate replicated construction concerns realizable laws for the whole source.

Deleting exactly the individually available first coordinates maps $S$ into itself. For the resulting $Q_H=xz^\top$ at the original spaces, normalize $\|x\|_1=\|z\|_1=1$. Centering gives $\max_i|x_i|\le1/2$. At most one edge can leave less than $1/4$ of its mass outside the endpoints, since two such edges would put more than $1/2$ on their intersection. Let
$$
 \kappa=\min_{j\text{ a retained first coordinate}}\ 
 \min_{z\in S,\ \|z\|_1=1}\sum_{h\ne j}|z_h|.
$$
Compactness gives $\kappa>0$ because every such coordinate row lies outside $S$. Every other edge spills at least $1/4$, and every second column spills its whole mass. Thus (4) holds with $K=4/\kappa$. If all first coordinates are free, $K=1$ suffices. For a hyperplane with normal $\nu$, the inner minimum is $|\nu_j|/(|\nu_j|+\max_{h\ne j}|\nu_h|)$, attained on two coordinates. The five-vertex failing hyperplane gives $\kappa=1/5$. The check tests 34,200 restricted products and exhibits ties where two distinct edges both spill exactly $1/4$.

Projecting the full channel into the original spaces costs $O(\epsilon)\|Q\|_1$. On channels small in the full matrix, $\|Q\|_1$ sums the distances themselves. Their total is $O(k^{1/3})$ under triples and $O(1)$ under fours. All restricted signal from those channels therefore vanishes. For large channels, (3) bounds $\sum v(1-v)$ for each fixed column because some weight magnitude is at least $1/2$. Only boundedly many can have $u(1-u)>\eta$ at a given row, by the analogous bound from a private magnitude at least $1/2$. In any limit of this last group the centered bottom weight has at least two fractional entries. A nonzero private coordinate must pair both with allowed target cells, as all forbidden products have integral limits. This forces the private row onto their unique first edge. Its coordinate is individually available whenever the limiting row is nonzero. Consequently every retained private coordinate tends to zero in this group. Letting $\eta\downarrow0$ removes the subtracted term of (3) at the retained nonzero cells.

## Finite reconstruction

At a retained bottom endpoint the limiting mean is $\pm b$. Writing $H'=\sum d$, the triangle inequality modulo integers gives $H'\ge b-o(1)$. The variance argument gives $\sum d(1-d)\le b(1-b)+o(1)$, so $H'\le2b(1-b)+o(1)<1/2$. The exact difference between this sum and $H'(1-H')$ is $\sum_{\ell\ne h}d_\ell d_h$. It follows that $H'\to b$ and that all but the largest distance sum to zero. The one-cell check includes both possible limiting marks $b$ and $b-1$ at a positive target.

Mark one channel per retained endpoint and take a convergent subsequence of these finitely many restrictions. Rounding the other restricted products to integers changes their total by $o(1)$ in entrywise absolute sum. Each recurrent integer matrix is itself a limit of single restricted channels, so it has rank at most one, centered columns, rows in $S$ and entries in range. The finite alphabet leaves only recurrent matrices eventually. The bounded integer sum is constant along a subsequence. Any one finite realization on that subsequence now supplies legal integer channels, regardless of how many terms canceled elsewhere. The check constructs 16,386 integer terms whose fixed sum has a nonzero minor of order two. Keeping the terms preserves the required rank condition.

Restore the free edges using $D_j$ and $be_j^\top$, and copy the top rows of $C$, which lie in $S$. Each noninteger target then has one fractional contribution. A largest entry in each nonzero rank-one channel gives bounded factors. Adding missing private directions with zero weights completes $S$, while the target already spans the prescribed weight image. The rectangular orbit criterion yields a finite gauge for this source. Independent rounding attains both endpoint prices, contradicting failure of the supplied-space test. [Orbit criterion](../../axes/network-width/README.md#contract-and-orbit) · [Arbitrary-padding test](../../axes/threewise-source/README.md#an-integer-test-with-arbitrary-padding)

## Scope and replay

This gives a lower bound for the conditional, unclipped scalar ternary model with one shared rounded weight, free real axes and $2k(m+2s)$ bits. The proof uses a complete graph with $n\ge5$, distinct positive second singular values, $a>nb$ and minimum weight rank. The matching triple upper order has a separate construction. The values of the source-dependent constants and the prices under charged transforms, overload, vector and nested-lattice coding remain open here. [Padding plan](../../plans/padding.md) · [Upper construction](../../axes/padded-triples/README.md) · [Full OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)

Python 3.11.15 reproduced the simplex review, supplied-space endpoint, source controls and independent controls. The command checks their manifests and requires an exact transcript match for each. [Inputs](inputs.sha256) · [Output](check.txt)

~~~sh
python3.11 -B artifacts/tc-followup/reviews/padding-family/check.py --verify
~~~
