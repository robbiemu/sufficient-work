# Independent internal check of the shared-input width

**Supports.** I checked [the strengthening](../shared-capacity/sharpening.md) against the [width argument](../../axes/averaged-width.md), the [averaged contract](../../axes/averaged.md#contract) and the [gauge criterion](../../axes/finite-width.md#realizing-the-answer). The [input hashes](inputs.sha256) identify the revisions. For $0<t\le1/2$ the bounds in (1) hold and give $2t k_*(t)\to1$. The two factorizations at width 21 separate even the infima at the second floor. I found no failing case under the stated hypotheses.

## Converse

Equality in the integer lower bound forces each occupied entry to match a unit entry of the rotated polar factor. These entries form a signed partial permutation. With $E$ equal to $I_2$ or $[I_2\ 0]$ in the padded example, the restored outputs are $P_1 E,P_2v$. The common left axes diagonalize both projections on every draw in their mode. Since $\mathbb E P_1=\operatorname{diag}(1,t)$, $P_1$ fixes $e_1$ almost surely and equals $I$ with probability $t$. The second projection is $vv^\top$ with probability $t$ and zero otherwise. Its nonzero line neither agrees with nor is orthogonal to $e_1$. Thus it must occur exactly when $P_1=I$. The two cases cannot share left axes.

In an active mode $Lv$ is a signed coordinate, forcing $L$ up to signed row permutations. Likewise $LER_1^\top$ is a full two-row signed partial permutation. Right signed permutations reduce $R_1$ to $L$ on the first two coordinates and identity on the optional third. The second private sign can be absorbed separately. These operations keep every conditional adjacent law. This gives the stated $T_1$ and graph $g=(g_1,g_2)$, including a zero third component when $\eta=0$.

In (2), sign flips on an inner coordinate make $z\ge0$ while preserving both real and sampled products. Put $F=Kg_2$. For $\alpha<0$, $P=0$ and $Kd>1$ since $F>1/2$ and $d>2g_2$. For $\alpha\ge0,b\ge0$, the upper bound $P(1-b)$ follows from $P\le\alpha$. For $\alpha\ge0,b<0$, maximize with $\alpha=1$ and $P\le g_1+g_2b$. The slack to $(1+g_1-g_2)(1-b)/2$ is $(1-d)(1+b)/2$. Since $d-P\ge g_2(1-b)$, all cases give (2). Every draw has at least one positive contribution even if some are negative. Summation therefore gives $F(kd-1)\ge g_2(1+g_2)$. At $t=1/16$ the first passing integer is 10, and $p=9$.

**Strict gap.** Keep the graph equation in the chosen axes, both real product equations and all conditional scalar laws. At fixed $k$ the orthogonal axes, bounded centers and probability simplex on ternary draws are compact. After dropping rank conditions the remaining requirements are closed, since the marginal masses at center $x$ are $((-x)_+,1-|x|,x_+)$. The convex hull of the mode means and second moments is compact in finite dimension, even allowing arbitrary mixtures. At the prescribed means, equality of the sum requires both individual equalities, which the same obstruction excludes. This proves a positive sum gap for each excluded width. It gives no uniform numerical gap as $t$ varies. The second floor alone is feasible by choosing $Lv=e_1$, $G=L^\top\oplus I$, identity private axes and ordinary adjacent rounding. The rotated weight is a partial identity and all centers stay in range.

## Constructions

For the active mode, the first block gives a second-input one with probability $1/p+(1-1/p)(pd-1)/(p-1)=d$ per slot. In the second block the spare position has total nonzero probability $3g_2+2\delta\le1$. Each first-row weight there has the same sign as at the selected position. Averaging the positions gives exactly the specified weight and private centers. The last two slots have magnitudes at most $1/2$, so their two sides can be rounded on disjoint half intervals. The real contributions to the first product, in order, are
$$
\begin{pmatrix}1&1\\0&0\end{pmatrix},\qquad
\begin{pmatrix}0&-1/2-g_2-\delta\\0&1/2\end{pmatrix},\qquad
\begin{pmatrix}-\delta&-1/2+\delta\\-g_2&g_1-1/2\end{pmatrix}.
$$
They sum to $T_1$, and the graph gives $T_1 g=t e_1$. Sampled products are $I,e_1$. In the inactive mode $2tc\le1$ permits the spare-position rule. The last two slots supply $t e_2$ in the second column and $t^2e_2$ in the last. The resulting sampled products are $e_1e_1^\top,0$. In both modes the first real product is invertible, so the centers span both output coordinates and the whole input graph as required for the gauge. The restored mixture with active mass $t$ gives both losses $t(1-t)$ for $10(p+4)+1$ charged bits.

**Equal products and $\gamma$.** In the padded example set $H=\|h\|^2<1$. Intersecting either input graph with the two product row spaces sets the third coordinate to zero. Both give $\gamma^2=H/(1+H)$ and ranks $(a,b,r,q_1,q_2)=(2,3,2,2,1)$. For $\eta=0$ even $2kt=7056/7057$ rules out width 21. The signed bound above rules out 22 as well. For $\eta=1$ the full graph has normal $(-tc,-t,-1,1)$. Its two minimum squared projection lengths on the individual product row spaces are $2/(2+H)$ and $(1+H)/(2+H)$. Hence $\Gamma^2>1/2$. At both floors every occupied private axis lies in its product row space, so the full projection suffices in (W4). Normalize each projection to one at the selected coordinate. With $s=2$ its entries divided by two are in range. In the two groups the other input columns cancel because their rounded values are opposite at the selected weight position. The selected input column is displaced only in the second group, giving the required unit. This takes $8+1+12=21$ slots, or 253 bits with two modes. In (W5) a private axis may have a component outside its product row space, so this substitution needs a separate argument.

## Replay and limits

The [new replay](replay.py) uses exact rationals and quadratic extensions for $t=1/2,1/16$. It checks the three masses of every scalar in each block and constancy of sampled products for every positive-probability draw. Thus any coupling of these blocks works. For the 21-slot lift it uses normalized orthogonal projections in (W4). It constructs $G^{-1}$ by mapping the independent input columns to the prescribed centers and completing with kernel vectors. Each added vector has its own nonzero free coordinate. When the third input column is present, one free coordinate is reserved for it. The first two columns have independent weight images. This certifies invertibility, and both gauge equations are checked. At $t=168/7057$ it also enumerates signed active orientations in both shapes.

Run from the repository root with Python 3.10 or later. The local run used Python 3.15.2.

```sh
D=artifacts/tc-followup/reviews/capacity-challenge
shasum -a 256 -c "$D/inputs.sha256"
python3 -B "$D/../shared-capacity/check.py" | diff -u "$D/original.txt" -
python3 -B "$D/replay.py" | diff -u "$D/replay.txt" -
(cd "$D" && shasum -a 256 -c SHA256SUMS)
```

**Separate boundary check.** The additive four is a sufficient allowance. At $t=1/2$ the [five-slot variant](replay.py) saves one slot by using first-block second-column center $1/2$ and second-block weight center $(-1/2-g_2,g_1)$. One slot with weight $(-1/4,-2g_2)$ and input $(1/2,0,g_1/2)$ supplies the remaining real contribution while its sampled product vanishes. This new illustration needs independent review before reuse. The minimum width at $t=1/16$ remains between 10 and 13.

This checks a fixed ternary subproblem of [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) for a known pair with arbitrary joint scalar rounding, averaged product means, no clipping and free real transforms. Paid tables, unknown inputs, other rounding rules, vector codes and nested lattices remain outside the argument.
