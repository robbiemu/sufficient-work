# How much does the tied block determine?

**Both [tied witnesses](../tie-geometry/review.md) are supported.** On `public_relations` at $(8,8,9,9)/34$, keep all readout, input and symmetrized cross entries fixed, together with the 330 full observations. The strict orders still permit centered cosines **0.930789762914** and **0.711722547419**, truncated. Those 330 entries consist of 64 squared lengths, 256 candidate–query dots and ten query Gram entries. Keeping the other 2,016 full candidate pairs too forces **0.932148936416**.

## A single tied realization

The [collector](../../selection/qwen.py) saves $P=RR^\top$, $J=BB^\top$ and $C=RB^\top+BR^\top$. Its tied contribution is $T=P+J+C$. The negative form on $J+C$ [reproduces](check.txt), so the readout alone cannot be split off orthogonally inside $T$.

Write $M$ for the forward binary64 sum of the 52 groups. The [checker](check.py) proves positive definiteness of
$$
\begin{pmatrix}P&C/2\\C/2&J\end{pmatrix}
\quad\text{and}\quad M-T
$$
by subtracting integer outer products after scaling by $2^{192}$. The remainder has positive diagonal and strict diagonal dominance. The first matrix supplies one joint pair of readout and input arrays. The choice $RB^\top=C/2$ is a feasible completion of the saved symmetric cross term. Its skew part was unobserved. Any compatible joint realization can stay fixed since the rest uses orthogonal coordinates.

In $M-T$ eliminate the four query directions exactly. Every residual length is positive. Scaling each centered update by 64 gives coefficients 3 and $-1$. On the 58 common rows the weighted lengths [close a polygon](../../probes/completion.md), so their sum can vanish. Align rows 13, 26, 28 along one axis and rows 35, 42, 52 along that axis or against it. Only candidate off-diagonals of the remainder change. Four query dimensions and a residual plane suffice.

## New bounds on the minimum cosine

The adverse example leaves room to move the common rows. These strict brackets hold for the forward sum, the exact sum of recorded components, and the adjusted archive replacing 330 observations in each of $P,M$ with symmetrized Gram conventions.

| Fixed observations plus supplied orders | Lower | Upper | Trial $\lambda$ |
| --- | ---: | ---: | ---: |
| Entire $P,J,C$ and 330 of $M$ | 0.703907031061 | 0.703907031062 | 0.953931800 |
| 330 each of $T,M$ | 0.667774509973 | 0.667774509974 | 0.957038346 |

In the second row $J,C$ are free separately. Even a fixed readout $R$ can accompany any tied rows $E$ by taking $B=E-R$. The first row projects only $M-T$ onto its queries and keeps the whole tied contribution. In the second row project $T$ and $M-T$ separately onto their respective queries.

Let $X,Y,Z$ denote the two squared lengths and dot of these fixed or projected parts. Write the residuals of the two updates as $m+d,m-d$. In each projected block $j$ let $U_j,V_j$ sum the residual lengths in the two switched groups. Then $\|d\|^2\le W=4\sum_j(U_j+V_j)^2$. For $\rho$ equal to the listed lower endpoint set $A=2-\rho(\lambda+1/\lambda)>0$ and $s=\rho(\lambda-1/\lambda)/A$. For the full updates $x,y$, completing the square gives
$$
2x^\top y-\rho(\lambda\|x\|^2+\|y\|^2/\lambda)
=2Z-\rho(\lambda X+Y/\lambda)+A\|m-sd\|^2
-4(1-\rho^2)\|d\|^2/A.
$$
Dropping the square and substituting $W$ gives a strictly positive lower bound. AM–GM proves the lower endpoint.

For the upper endpoint oppose the switched groups in each block, attaining $W$. Their midpoint is $U_j-V_j$ on the chosen axis. Translate it to $2s(U_j+V_j)$ using the common rows. The needed shift is shorter than $3(U_j+V_j)$, within the verified polygon range. This realizes $m=sd$ and cosine
$$
\frac{Z+(s^2-1)W}{\sqrt{(X+(s+1)^2W)(Y+(s-1)^2W)}}.
$$
The checker encloses each length on a $2^{-80}$ grid and verifies the upper endpoint by squaring with positive numerator. These two certificates need no claim about an optimal trial.

## The separate measured requests

The [measured addendum](../order-directions/review.md) also reproduces. For each of the 24 ambiguous requests separately, the exact numerical 330 entries lie in the box and reselect the original mask. With the [supplied readout list](../../plans/rerank.md), the saved shift times four and opposite switches give cosines below 0.799102119981. Pointing the union along the axis and all others against it gives at least 0.960968035165. In `formal_logic` rows 2 and 18 share a residual and row 8 equals query row 67. These checks impose the recorded identities. They require neither a fixed tied block nor a simultaneous adverse realization across requests.

This internal Codex check concerns arbitrary Gram completions. Rank-one readouts, token support and shared model equations constrain actual gradients. No model or timing replay was used. [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) still needs a cutoff rule and evaluation savings. Which measured constraint on the common rows would exclude the shifted witness?

## Replay

Run at the repository root with Python 3.11.15 and the standard library. Both earlier checks matched their transcripts byte for byte.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup/reviews
for r in "$x/tie-geometry" "$x/order-directions" "$x/tied-complete"
do
  shasum -a 256 -c "$r/inputs.sha256"
  (cd "$r" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
done
~~~
