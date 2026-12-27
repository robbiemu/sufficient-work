# One exchange can reverse the entire centered update

On one dataset, two settings of the **same residual network** define the same function on every input. Every logit, hidden output presented to the head, raw head gradient, full-gradient length and the entire validation gradient agree. **All but one** candidate even have the same full gradient. Yet the first setting gives identical orders and the second has just one inversion, at the cutoff. Under that single change the cosine of the two centered updates moves from $+1$ to $-1$. The rankings are strict.

This is an information obstruction for diagnostics given the specified observations. Looking at the changing weights, observing the affected row's full response, or using more of the intermediate computation can distinguish the two settings. Both full rankings satisfy Kendall $\tau\ge1/2$ and the sets overlap by at least 15. Nothing here rules out a useful pilot for those targets.

## A binary classifier with all candidate lengths supplied

Let inputs be $(u,v,z,y)$. Form
$$
 h=(u+a(v+bz)+cz,\ y),\qquad f=w^\top h .
$$
All five real parameters $w_1,w_2,a,b,c$ are trainable. Use binary logistic cross-entropy on one logit with label zero, the same target on every row. Compare $w=(1,0)$, $a=1$, $b=\pm1$, $c=-b$. At both settings $h=(u+v,y)$ as functions, with cancellation on one residual path. Supply $u=1-v$ on every example and the query. All gradients have the common positive factor $\sigma(1)$, omitted below. In the written parameter order they are
$$
 g=(1,y,v+bz,z,z).
$$

Choose any scale $0<s\le1$. Use the following values **multiplied by $s$** for $v,z,y$. Zero-based indices agree with the replay.

| IDs | $v/s$ | $z/s$ | $y/s$ |
|---|---:|---:|---|
| Query | $1/2$ | 0 | 0 |
| 0 through 14 | $1/16$ | 0 | $1,\ldots,14,-105$ each divided by 1024 |
| 15 | 0 | $1/8$ | $1/4$ |
| 16 | $1/16$ | 0 | $1/2$ |
| 17 through 62 | $1/16$ | 0 | The 23 pairs $-(3/4+(j+23)/1024),\ 3/4+j/1024$, $1\le j\le23$ |
| 63 | $1/16$ | 0 | $1+529/1024$ |

Only row 15 changes any gradient coordinate, and its changing coordinate merely changes sign. All squared lengths including the query are between 1 and $1+3s^2$ after removing the common factor. This allows arbitrarily small relative variation. The guarantee is for every positive $s$ in real arithmetic. At zero the centered vectors vanish. This example does not assert that all candidate lengths are exactly equal to each other.

The output-only order sorts by increasing $|y|$. For a full comparison write $d=s^2$ and write $A_i=(v_i+bz_i)/(2s)$ and $B_i=(y_i^2+(v_i+bz_i)^2+2z_i^2)/s^2$. The positive scores have squared values proportional to $(1+d A_i)^2/(1+d B_i)$. Every comparison away from ID 15 retains the head order. For clarity, the three successive boundary comparisons in the desired full order have the following certificates. Subtract the cross-products of the fractions, divide by $d$, and write the resulting quadratic in the basis $(1-d)^2,2d(1-d),d^2$. The minimum of the three coefficients is positive in each case.

| $b$ | Boundaries from better to worse | Minimum coefficient per comparison |
|---:|---|---|
| $1$ | $14,15,16,18$ | $34031/1048576,\ 53/256,\ 329217/1048576$ |
| $-1$ | $14,16,15,18$ | $251119/1048576,\ 11/256,\ 284161/1048576$ |

ID 14 is the last of the common winners and ID 18 the first remaining outsider. Consequently the plus setting agrees everywhere. The minus setting exchanges just 15 and 16. Its Kendall $\tau$ is $1007/1008$.

For the two sets $S=\{0,\ldots,15\}$ and $F=\{0,\ldots,14,16\}$ put $x=\sum_{i\in S} g_i/16-\sum_i g_i/64$ and define $y'$ analogously for $F$. Then
$$
 16(x+3y')=3\sum_{i<15}g_i+2g_{16}-\sum_{i>16}g_i=0 .
$$
The special row cancels. All other rows have identical coordinates except the second. The common 15 sum to zero on that coordinate, ID 16 contributes $s/2$ and the last 47 sum to $s$. The fourth coordinate of $y'$ is nonzero. Thus $x=-3y'$ at the minus setting, whereas both selections coincide with $S$ at the plus setting.

Any diagnostic using only the shared observations (even also the 63 coincident full replies) has the same approval probability on the two settings. If wrong approval is limited to $5\%$ on every failed direction, it can approve the perfect twin with probability at most $5\%$. This is a two-instance statement. It does not itself force 64 probes when the algorithm decides which IDs to query. See the [separate minimax lower bound](finite-keys.md) for that game.

## A simpler scaling example and its exact crossing

Use the same second coordinates at $s=1$. Instead set $h=(u+ab z,y)$ and train just $w,a,b$ with the same readout, $a=t,\ b=1/t$, $t>0$. Take $u=1-z$ and $z=0$ except on ID 15, where $z=1/4$. Use the zero second coordinate and $z=0$ on the query. Either half-squared error with target zero or binary cross-entropy with label zero gives the same directions. Only the special row changes. Removing the common loss factor gives squared length $1+(1+t^2+t^{-2})/16$. It crosses ID 16 at $t=(1+\sqrt5)/2$ on the increasing branch, since $t^2+t^{-2}=3$. ID priority retains the special row on equality. Just above this point it loses by a single position. In particular the change from $t=1$ to $2$ gives exactly the same reversal. The two settings can be taken arbitrarily close to the crossing on opposite sides. Any perturbation argument must therefore account for the cutoff gap.

[Binary classifier replay](cancellation.py) · [Rational output and six Bernstein triples](cancellation.txt) · [Scaling replay](one_exchange.py) · [Scaling output](one_exchange.txt). Run each with Python 3.11 and compare stdout to the linked text. All coefficients and comparisons use exact rationals. In designing the small example the first candidate lists failed the centering assertion. Correcting the common sum to zero and the entire second-coordinate sum to $7/4$ gives the identity above.
