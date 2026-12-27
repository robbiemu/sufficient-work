# A sharp width-two limit near perpendicular lines

For products required to be correct **on average over the transmitted mode**, the [commuting projection test](averaged.md) permits two distinct oblique lines of equal length up to $1/2$. With two inner channels, the actual limit as the lines approach perpendicularity is
$$
                  \boxed{d_*=1-\sqrt7/4=0.33856217\ldots} .              \tag{38}
$$
At exact perpendicularity both separate nuclear floors are achievable for every length up to one. This discontinuity concerns *simultaneous equality*. It does not imply a discontinuity of distortion. Extra mode bits cannot repair the two-channel obstruction. The positive construction needs just one mode bit.

## Contract and exact statement

Use $A=I_2$ and two one-column inputs $B_i=d u_i$ with $u_1=e_1$, $u_2=(\rho,\sigma)^\top$, $0<\rho<1$, $\sigma=\sqrt{1-\rho^2}$ and $0<d\le1$. Both target vectors have length $d$. The [averaged contract](averaged.md#contract) supplies one common left orthogonal map, a common invertible inner map and private right signs per mode. Every transformed factor entry must lie in $[-1,1]$. Round to adjacent ternary levels with the correct scalar mean given the mode. Any joint coupling is allowed. Restore the outputs after multiplying with one shared decoded weight. Each product mean must be right unconditionally. Use expected squared errors. Install the real transforms in advance for the given pair, and charge $2(4+2+2)=16$ scalar bits including zeros plus a fixed-length index for a finite menu of modes. These assumptions allow a joint sender, no clipping, and real tables as side information.

Let $d_{\max}(\rho)$ be the supremum of lengths allowing both distortions to equal $d-d^2$ under any finite menu. The lengths that work are downward closed. Scale both input centers by a common factor in $(0,1]$ and, independently of all previous choices, keep both input decodes with that probability or replace them both by zero. This preserves adjacency and scales the two means and probabilities of unit outputs as required.

**Result.** As $\rho\downarrow0$, $d_{\max}(\rho)\to d_*$. Two modes give the same limit. More quantitatively, put
$$
                 \delta=(1+\rho)/\sigma-1,\qquad
                 t_\delta=(\sqrt{7+4\delta}-1)/2 .
$$
If $\rho\le1/12$, every feasible equality satisfies
$$
                d\le\max\{1/(3\sigma),\ t_\delta^2/2\}.                \tag{39}
$$
For the single rational pair $(\rho,\sigma)=(400,39999)/40001$, equality of the two floors is possible at $d=8/25$ and impossible at $d=7/20$. Both pass the output projection test. At $7/20$ even the *infimum* of the first loss at the second floor is strictly above the first floor. The thresholds in (38) concern the limit. We give no equality claim for the finite-angle upper bound (39).

## Why one mode must do a large amount of work

For any restored output $W$ on a target $du$, transported from an integer vector, $\|W\|^2\ge\|W\|\ge u^\top W$. The individual optimum thus requires $W$ to be zero or exactly $u$ with the latter of probability $d$. A nonzero outcome requires a unit coordinate vector before restoration. One common pair of left axes cannot contain both specified lines, so each mode can serve at most one task, even if it would use different draws for the tasks. The sum of success probabilities over tasks averages to $2d$. In some mode the active success probability $h$ is at least $2d$ and the other product vanishes identically.

Exchange the roles if needed. With consistent coordinate permutations and signs, in this mode the real transformed product and rounded product are
$$
        XY=d\begin{pmatrix}1&\rho\\0&\sigma\end{pmatrix},
        \qquad UV=\begin{pmatrix}H&0\\0&0\end{pmatrix},
        \qquad H\in\{0,1\},\quad\mathbb E H=h.                       \tag{40}
$$
Here the two private vectors form the columns of $Y$ and $V$. Sign each inner channel to have $X_{1i}=x_i\ge0$ and permute the two channels to give $\det X>0$. Put $t=d/\det X$. If $Y_{i1}=y_i$ then inversion gives
$$
 X=\begin{pmatrix}x_1&x_2\\-y_2/t&y_1/t\end{pmatrix},\quad
 Y=\begin{pmatrix}y_1&\rho y_1-\sigma t x_2\\y_2&\rho y_2+\sigma t x_1\end{pmatrix},
 \qquad x_1y_1+x_2y_2=d .                                        \tag{41}
$$
Signs of the $y_i$ are not assumed at this stage.

## The upper bound

If $d\sigma\le1/3$ there is nothing to prove. Otherwise consider the two terms of the inactive product in the second row. Their real sum is $d\sigma$ and their realized sum is always zero. If one real term is positive and the other negative, the two realized magnitudes must be equal indicators of the same event of probability $p$. The two marginal probabilities in the positive term sum to at most $1+p$, while both in the negative one are at least $p$. Since real magnitudes equal those marginal probabilities, the signed real sum is at most
$$
               (1+p)^2/4-p^2\le1/3 .
$$
With a zero term the other costs at most $1/4$ by disjointness. Thus both real terms are positive, and their individual magnitudes are at most $1/4$ since each realized term must vanish. Each is strictly above $1/12$, so each entry of the second column of $Y$ has magnitude above $1/12$. Since $|\rho y_i|\le1/12$, (41) forces signs minus and plus respectively in that column and $x_i>0$. Positivity of both terms forces $y_i>0$.

For channel $i$ write $A_i=|U_{1i}|$, $F_i=|V_{i1}|$ and $p_i=\mathbb E[A_i F_i]$. Their means are $x_i,y_i$. Write $J_i=|U_{2,3-i}|$ and $K_i=|V_{3-i,2}|$ for the **other** channel's inactive entries. Their means are $y_i/t$ and $\sigma t x_i+\eta_i$ with $(\eta_1,\eta_2)=(\rho y_2,-\rho y_1)$. All these variables are binary. We have $H=\sum A_i F_i$ and $J_iK_i=0$. On a success with $A_i=F_i=0$ the other channel supplies both active entries. The two zero cross products in (40) then force $J_i=K_i=0$. Consequently each draw obeys
$$
                  J_i+K_i+H\le 1+A_i+F_i-A_iF_i .
$$
Take expectations. Using $t x_i\le(1+\rho)/\sigma$ gives
$$
   p_i+(1/t-1)y_i+(t-1)x_i\le1-h+\rho+(1-\sigma)(1+\rho)/\sigma
                                =1-h+\delta .                         \tag{42}
$$

Put $\lambda=\min(t,1/t)$. Interchange $x_i,y_i$ in (42) when $t>1$, so the coefficient $1/\lambda-1$ is on the variable now called $y_i$. Both variables are at least $p_i$, and their products still sum to $d$. Multiply by $p_i$, sum, and use $\sum p_i^2\ge h^2/2$ to get
$$
           h^2/(2\lambda)-(1-\lambda)d\le h(1-h+\delta).
$$
Because $d\le h/2$ this implies
$$
            2d\le h\le\frac{\lambda(3+2\delta-\lambda)}{1+2\lambda}
                   \le t_\delta^2 .
$$
The last inequality is exactly $(\lambda-t_\delta)^2\ge0$ after clearing the denominator and using $2t_\delta^2+2t_\delta=3+2\delta$. This proves (39). Its limiting upper bound is $d_*$ since $1/3<d_*$.

At fixed $d>0$ there is no unresolved limit of singular inner changes here. The centers, orthogonal maps and probabilities on the finite rounded patterns lie in compact sets. Their constraints are closed, including adjacency at zero and at grid endpoints by the ternary probabilities. The prescribed transformed product has full rank, forcing both centers invertible. Every such pair is realized by taking $G=L^\top X$ in the chosen axes. All unconditional means and two second moments belong to the compact convex hull of the single-mode statistics, since finite-dimensional convex combinations can be reduced to at most seven points in six coordinates. A missing equality pair cannot be approached arbitrarily closely at fixed inputs. The second floor alone is feasible by aligning its own line and using the identity transformed weight.

## A two-mode construction

Take $t$ just below $t_0=(\sqrt7-1)/2$, set $h=t^2$, $d=h/2$ and use
$$
 X=\begin{pmatrix}1/2&1/2\\-t/2&t/2\end{pmatrix},
 \qquad
 Y=\begin{pmatrix}d&-g_1\\d&g_2\end{pmatrix},\quad
 g_1=\sigma t/2-\rho d,\qquad g_2=\sigma t/2+\rho d .
$$
These give exactly (40) for the real centers. Define $r=1-h$, $s=h-1/2$. Check the finite inequalities
$$
       0<t<1,\quad s\ge0,\quad r\le\min(t/2,g_1,g_2),
       \quad (t/2-r)+(g_j-r)\le s\quad(j=1,2).                     \tag{43}
$$
They imply the centers are in range. Use the prescribed signs and describe binary magnitudes.

* With mass $r$ activate **only** the two second-row weight entries. This is a failure.
* With total mass $r$ activate both first-row weight entries and both inactive input entries. Choose a single active input position with equal probabilities. This gives success and the inactive product cancels by opposite signs.
* For each $i=1,2$ use mass $s$ with both active entries at position $i$ and no other active entries. On this event, at the *other* position $j=3-i$, turn on the second-row weight entry on a subevent of mass $t/2-r$, or the inactive input entry on a disjoint subevent of mass $g_j-r$. Otherwise leave both off. These are absolute masses. This also gives success.

The masses sum to $2r+2s=1$. Every rounded matrix product is zero except the indicated success entry. The first weight row has marginal $r+s=1/2$ in each position, the first input has $r/2+s=d$, and the other two sets of marginals are $t/2$ and $g_j$. Thus every scalar uses its required adjacent law. The success probability is $r+2s=h=2d$. Use this mode for either active task with equal probabilities, exchanging the two lines by a reflection. Both restored means and floors follow. The prescription uses one common weight per draw and 17 bits.

As $\rho\to0$ the last two inequalities in (43) reduce in the limit to $t/2\ge1-t^2$ and $t+t^2\le3/2$. Both are strict for $t$ sufficiently close to $t_0$ from below. The first remains strict at $t_0$. Thus every length strictly below $d_*$ works for all sufficiently small positive $\rho$, by thinning if needed. This proves the limit. At the stated rational example use $t=4/5$ for the positive witness. For the negative witness $\delta=2/199$ in (39) and its upper bound is strictly below $7/20$.

## Relevance to factor reuse

This is an explicit width cost at a fixed rate for [OP4](https://arxiv.org/html/2609.05641v1#S10). At $d=7/20$ both lengths still fit the projection test $2d\le1$. A sufficiently wide representation of these products can therefore attain the pair, using more scalar fields. With correct means **given the mode**, every nonorthogonal pair of distinct lines instead fails joint equality at every positive length. Requiring only averaged means and then shrinking the inner width are separate changes. The example gives a threshold for equality and a positive gap, without a formula for the size of that gap or a runtime saving.

[Exact patterns and checks](narrow_lines.py) · [Transcript](narrow_lines.txt)
