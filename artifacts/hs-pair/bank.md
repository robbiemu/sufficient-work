# One mask for real banks with exceptional sites

The [handoff](../../records/80ffd7ef-43bd-4a1c-8122-18d78e207c60.md), sections 2 and 5 of *HS-four-directions*, suggested copying a weighted row and then tying together its output representatives. Here a single moment budget passes from row selection to the ordinary Walsh algorithm and then to the existing sign circuit. This gives linear dependence on the number of exceptional sites, permits different exceptions for each input and gives a numerical sufficient test for arbitrary block amplitudes.

Use the [aligned family](finish.md) of order $d=Bt$ without the size restriction $t^2\le k$. Both factors are dyadic. Recover relative block labels by the four-entry test at cost $O(d\log(2B))$. Read inner entries as needed at outer address zero and ignore whole output signs. Let $x_i$ be $m\ge1$ real inputs normalized individually to unit norm or zero, $\lambda=\sqrt{2\ln(4md)}$, $D=\lambda^2/2$, and $L=\lceil\ln(64md)\rceil$.

## A check on the input alone once the blocks are known

In each block $b$ retain $u_b$ sites whose $m$-component input columns are identical up to a sign. On these ordinary sites $x_{ibj}=c_{ib}\tau_{bj}$ with common $\tau_{bj}\in\{\pm1\}$. Release the remaining $t-u_b$ sites for individual signs and set $F=\sum_b(t-u_b)$. Let $f_i$ be input $i$'s squared norm on released sites. Any such split works if
$$
 \sum_i e^{D f_i}
 \prod_{b:u_b>0}
 \left(1+\frac{\cosh(\lambda u_b c_{ib})-1}{u_b}\right)
                         \ \le\ m\,e^{D+1/5}.                         \tag{1}
$$
**Result.** One sharp [HS mask](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) costs $\widetilde O(md+tF)$ deterministic charged work including setup in the [project's exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement). We need no bounded-product oracle. The calculation can use large integer registers. All scalar reads, including the unknown table's, are included.

A sufficient test is $u_b|c_{ib}|\le1/L$ for every ordinary part and input. Indeed $|\lambda u_b c_{ib}|\le1$ and $\cosh z\le1+z^2/2+z^4/20$ there by its series. Thus each factor in (1) is at most $\exp((D+1/5)u_b c_{ib}^2)$, using $\lambda^4\le4L^2$. Add the free energy.

Choose a largest class of equal columns up to overall sign by orienting at the first nonzero coordinate (use $+1$ on an all-zero column) and sorting within each block. This takes $\widetilde O(md)$ work. If each input has at most $s$ exceptions to a common sign template times its own scalar per block, the union loses at most $ms$ sites per block. The largest class therefore initially needs $F_0\le msB$ releases. Neither the template nor the scalar values nor the exceptional sets are supplied. If (1) fails, for example release every class violating the sufficient test. Each such block has more than $1/(tL^2)$ energy for some input, hence there are at most $mtL^2$ of them. We obtain
$$
       \widetilde O\left(md(1+s)+\min(dt,mt^3)\right).               \tag{2}
$$
For polylogarithmic $s$, this is near-linear when $t^3\le d$. For larger blocks the direct charge applies whenever $tF=\widetilde O(md)$. One can release only enough positions to make the simple test pass. If the initial blocks satisfy the handoff's $\|x_{ib}\|_1^2\le 2^{-17}L^{-3}$, then $u_b|c_{ib}|\le\|x_{ib}\|_1$ already suffices and no extra releases are needed. All these bounds include reading a block in full if all its sites are released.

## One inner row per retained class

In a block omit the subscript $b$, write $u>0$, $h=t-u$, and read the $h$ released inner columns as $R$. Set $G=RR^\top$. Copy an inner row $Y$ onto the ordinary sites, multiplied by $\tau$ and one still undetermined sign for the block. The coefficient at $y$ for input $i$ before the outer Walsh step is
$$
 Q_i(y,Y)=c_i(t1_{y=Y}-G_{yY}),\quad
 |Q_i|\le u|c_i|,\quad \mathbb E_Y Q_i^2=u c_i^2=:\mu_i.
$$
Indeed $tI-G$ is the Gram matrix from the ordinary sites, with square $t(tI-G)$ and diagonal $u$. The expectation uses a uniform row.

Let $w_i=u^2 c_i^2$ and $\beta_i=(\cosh(\lambda\sqrt{w_i})-1)/w_i$ at positive $w_i$, using $D$ at zero. Convexity of $v\mapsto\cosh(\lambda\sqrt v)$ on $v\ge0$ follows termwise. Its secant gives
$$
 \cosh(\lambda Q_i)\le1+\beta_i Q_i^2,\qquad
 1+\beta_i\mu_i=1+(\cosh(\lambda u c_i)-1)/u .
$$
Maintain a sum over $i,y$ of $e^{D f_i}$ times the product of actual coshes on assigned blocks and factors $1+\beta_i\mu_i$ on unassigned ones. Initially this is at most $mt\,e^{D+1/5}$. With current factors removed, call the terms $r_{iy}$. To stay within the old sum it suffices to choose a row at or below the mean of
$$
 K(Y)=\sum_y v_y(t1_{y=Y}-G_{yY})^2,\qquad
 v_y=\sum_i r_{iy}\beta_i c_i^2.
$$
The secant bound gives an upper potential of $\sum r_{iy}+K(Y)$ whose mean is exactly the previous potential.

## Charge even the search for the row

If $V=\sum v_y=0$, any row works. When $h=0$, use a minimum $v_y$. Otherwise set $H=32d^2$, $q_y=\lfloor H v_y/V\rfloor$ by comparisons. In units $V/H$, the sum of rounded scores over a set $U$ of candidate rows is
$$
 (t^2-2th)\sum_{y\in U} q_y+
 \operatorname{tr}\big((R^\top\operatorname{diag}(q)R)
                         (R^\top\operatorname{diag}(1_U)R)\big).
$$
Repeatedly take the half with smaller rounded mean. Since the whole square in the definition of $K$ is bounded by $u^2$, every rounded score after rescaling underestimates by at most $tu^2V/H$. The old potential is at least $uV$. Thus the true update grows the sum by at most a factor $1+t^2/H$. Over all blocks the extra log cost is at most $Bt^2/H\le1/32$. The resulting bound is below $mt\,e^{D+1/4}$ since $1/5+1/32<1/4$.

For either integer weight $q$ or $1_U$ in the display, evaluate
$$
 \sum_y q_y\left(\sum_{j<h}R_{yj}Z^j\right)
            \left(\sum_{k<h}R_{yk}Z^{hk}\right)
$$
with $Z$ the least power of two greater than $4tH$. The signed coefficients at $j+hk$ are the weighted Gram entries. Each has magnitude below $Z/4$. Extract in decreasing order by dividing by the current power and rounding to the nearest integer with $O(\log Z)$ comparisons, then subtract the recovered term. The lower-order tail is strictly below $1/2$ after division. Forming powers and decoding $h^2\le th$ entries and taking the trace cost $\widetilde O(th)$ per halving. The largest integers here need $O((1+h^2)\log(2d))$ bits. There is no unit-cost rounding operation. In the near-linear regime $h^2\le tF=\widetilde O(md)$, the register size here is also $\widetilde O(md)$.

Once $Y$ is fixed, read its ordinary signs, form $G_{:,Y}$ by a direct sum and store the actual $Q_i(y,Y)$ in $O(t(h+m))$ work. The non-Gram work is $O(md)$ after the layout and classes are found.

## Compose the two choices without losing the constant

Apply the [weighted Walsh moment inequality](../../lean/WalshSigns/Selection.lean) (theorem `select_moment_le`) to the $mt$ **unnormalized** vectors $(Q_{ib}(y,Y_b))_b$ with temperature $\lambda$ and weights $e^{Df_i}$. Put zero for blocks without ordinary sites. The [algorithm](../../drafts/deterministic-walsh-sign-selection.tex) returns both the common block signs and the raw Walsh outputs $L_{ip}$ at $p=(a,y)$. It multiplies the above budget by at most $B$ when converting the output average to a sum, giving
$$
             \sum_{i,p} e^{D f_i}\cosh(\lambda L_{ip})
                           \le md\,e^{D+1/4}.
$$
Its work is $O(md\log(2B))$. Fix the ordinary signs.

It remains to sign the free entries. Pad their input to length $d$ with zeros and fill all other table columns with ones. This sign table has a supplied circuit of size $O(tF+d\log(2B))$ from the measured inner columns, Walsh transforms and one shared sum on the padded sites. It need not be Hadamard. Apply [the circuit version](../kh-sprint-2026-12-19/h1/circuit.md) of [the scan proof, section 3](../kh-sprint-2026-12-19/h1/scan.md#3-a-sharp-peak-from-rounded-directions) with the same $\lambda$ and initial positive weights
$$
 W^0_{ip\sigma}=
 \frac{\exp(\sigma\lambda L_{ip}+D f_i-D-1/4)}{2md},\quad \sigma=\pm1 .
$$
Their sum is at most one. In the product invariant replace the initial $1/(2md)$ by $W^0_{ip\sigma}$ throughout. The direction uses weights divided by their sum, the survival term is unchanged, and the initial potential is still at most $1.1$. Use the padded restrictions of the already normalized inputs as the scan vectors, **without normalizing them again**. Their squared norms are $f_i\le1$. Keep that proof's own $L_{\rm scan}=\lceil\ln(128md)\rceil$ and direction constants. Thus the same multiplier bounds apply and the sum of final weights is below $1.5$. For any resulting free contribution $Z_{ip}$, the scalar exponential inequality in that proof gives
$$
 e^{\sigma\lambda(L_{ip}+Z_{ip})}\le 2md\,e^{D+1/4}W^{\rm final}_{ip\sigma}
                    <4md\,e^D=e^{\lambda^2},
$$
using $1.5e^{1/4}<2$. This is the required shared signing. If no sites are free the Walsh estimate suffices on its own. Only the existing Walsh moment lemma is cited as a Lean result. The composition here is a written argument.

## A small calculation and the dense limit

Take an order-four Walsh inner table with only column zero released. Then $G$ is all ones. The ordinary response multipliers at a candidate are 3 on its own row and $-1$ elsewhere. Their mean square over the choice is $(9+1+1+1)/4=3$, the ordinary count. For $v=(2,1,4,3)$, the four scores are $10+8v_Y$, so the second row is best. A rounded choice need not beat the true mean. For Walsh order four with columns zero and one released and $v=(515,509,511,513)$, all four rounded scores are 1020 but choosing the first gives 4104 against the mean 4096. The rounding allowance pays for this. [Finite checks](bank.py) include this tie and the weighted composition on a small bank, with exhaustive choices in place of the gradual walk.

For the [two flat inputs](profile.md) every block has at most two classes of whole bank columns up to sign. The larger class leaves exactly $g_b$ sites free. At $g_b=t/2$ in every block the price $tF=dt/2$ is already the order of scanning all inner tables. The two-input obstruction survives this method.
