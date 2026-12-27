# Do contacts require strict positivity?

**Proposed strengthening, awaiting independent review.** This internal Codex AI note is separate from the [audit](review.md). Use the [column-price hypotheses and notation](../../axes/column-price/README.md), including positive scales and ordinary cosines in $(0,1)$. I claim the same deterministic contacts on each face whenever (7) is nonnegative at its switch. The scalar inequality may have interior zeros.

At equality in (2), each column attains (5), $\sum_k\delta_k=F(P,P_J)=D(P)=e(N)$, and the [row and split equalities](../../reviews/dual-price/matching.md#equality-at-a-switch) apply unchanged. Thus normalized nonzero columns of $N$ form a disjoint frame. Each occupies one axis or two. In the latter case its singular value is one and exactly one of its axes lies in $J$.

For $L>1$, equality requires $\|x\|_1=L$ since the part left after applying the unit bound to $x/L$ costs at least $(1-1/L)\|x\|_1$. Thus $x$ is axial. In an exceptional column with $L\le1$, equality in the clipping bound requires $|x_j|=1$ at the exceptional entry $j$, so $L=1$ and the column is axial there. For an exceptional column with $L>1$, equality for $x/L$ likewise forces its axis to be the exceptional row.

Fix an exceptional position $(j,k)$. Then $e_j$ belongs to the image of $U$. Set $v=U^\top e_j$, $r=R^\top e_k$, $C=\operatorname{diag}(c_i)$ and $S_0=\operatorname{diag}(s_i)$. Here $\|v\|=1$, $\|r\|\le1$, and $p_j=\|Cv\|^2\in(0,1)$. Since $V^\top U=C$ and $Z^\top U=S_0$,
$$
 |G_{jk}|=|\langle Cv+S_0v,r\rangle|
 \le (\|Cv\|+\|S_0v\|)\|r\|
 \le \sqrt{p_j}+\sqrt{1-p_j}.
$$
Each exceptional row therefore belongs to a two-axis column of $N$. Summed over $J$ after subtracting one per row, the right side gives exactly $D(P)$. Equality follows throughout. Both $Cv$ and $S_0v$ are parallel to the unit vector $r$, so $c_i/s_i$ and hence $c_i$ are constant on the support of $v$, and $r=\pm v$. Since $\operatorname{diag}(d)r=U^\top x=\pm Lv$ and all scales are positive, $d_i=L$ there. Also $Pe_j/\sqrt{p_j}=Vv$ is a unit singular vector of $N$ at scale one, so $h_i=1$ there.

Every column with $L>1$ must be exceptional. Indeed, if its axis $j$ already belongs to $J$, the exceptional column $k'$ there has unit $R^\top e_{k'}=\pm U^\top e_j$ supported on a single scale. Hence $RR^\top e_{k'}=e_{k'}$ and every other column vanishes on row $j$. If $j$ lies outside $J$, then $e_j$ still belongs to the image of $U$, so $0<p_j<1$. The two-axis column of $N$ meeting row $j$ has its other axis in $J$. Both axes belong to the image of $U$, giving a nonzero vector common to the images of $U$ and $V$. This contradicts $\|U^\top V\|_{\rm op}<1$.

Finally, any positive mass at $d_i>1$ in a column with $L\le1$ gives strict slack in (5), since $(d_i-1)w_i>0$. Thus all such directions lie in the exceptional columns. The orthonormal rows $U^\top e_j$ for $j\in J$ use one joint scale and cosine group each. Within each group their number is at most its multiplicity and exhausts it for $d_i>1$ by $\sum_k R_{ki}^2=1$. This gives the stated whole-plane contacts, including $J$ empty.

## A genuine interior zero

Take physical lists $a=(39/40,1/2,9/20)$, $b=(1/2,1/2,1)$ and charges $w=(1/5,1/10,1/3)$. These are realizable with $A=I_6$ on disjoint coordinate planes because each $1+w_i$ is between $1$ and $\sqrt2$. At the two outer switches all normalized $d_i\le1$. At price one, $d=(39/20,1,9/10)$. For the first two levels (7) increases from $21/200$ at $L=1$. For the first and last, multiplying (7) by $L-9/10$ gives
$$
                 \frac{19}{20}(L-6/5)^2.
$$
At $L=6/5$ the mixture on those two levels has masses $4/19,15/19$, and (6) vanishes. The [controls](check.py) check all three switches. The proposed argument would force deterministic second spends on the price-one face to be exactly $1/10$ and $3/20$.
