# Independent check of the one-axis covariance test

**Supports.** I checked the new fixed-mean and two-bit claims in the [pinned review](../active-axis/review.md) against the [sender rules](../../lattices/menus.md) and [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The [inputs](inputs.sha256) pin its review beginning 81dca1dbe159 and manifest beginning 9d70d53f355b. The upstream replay also reproduced the eight-bit checks. This internal Codex audit focuses on the new claims.

## Fixed means

Conditional on the fixed inactive value $Z$, the active residue is uniform. The extreme menu words have conditional means $\pm(N-1)h/2$. Thus $c=\mathbb E[X\mid Z]$ lies between them. The nearest representative to $c$ over the entire residue class lies in the coarse cell since $|c|+h/2\le Nh/2$. Its error is uniform on a step about zero. Pointwise comparison gives $\mathbb E[(X-c)^2\mid Z]\ge h^2/12$ even with private randomness. Choosing that representative preserves $c$. This proves the reduction independently of the density bound.

Use the review's notation, $x=\sqrt{A_0B_0}$ and $z=\sqrt{\alpha\beta}$. After the reduction the exact excess is

$$
 (\sqrt{B_0\alpha}-\sqrt{A_0\beta})^2+z^2+2(x-\rho)z
       +2(r^\top q+\rho z).
$$

The last term is nonnegative. The maps from centered scalar functions to vectors $f\mapsto\mathbb E[Zf]$ and $g\mapsto\mathbb E[Jg]$ have products with their adjoints $H,G$. The pairing norm squared is therefore $\lambda_{\max}(H^{1/2}GH^{1/2})$, including singular cases. Minimizing the quadratic over $z\ge0$ gives the claimed gain bound. For $\rho>x$, approximate a maximizing unit pair by bounded centered normalized truncations in $L^2$. Finite second moments ensure the pairing remains above $x$ eventually. Opposite signs with amplitudes $\delta\sqrt{A_0},\delta\sqrt{B_0}$ cancel the square and give negative excess for small $\delta$ at interior means. At either endpoint the corresponding conditional mean is forced and $z=0$. This includes singleton menus.

The [independent test](check.py) uses skewed two-point laws at active means $\pm99/100$ with step two. Shifting by $1/1000$ times the standardized variables improves the loss by $10^{-12}$ just above threshold and costs $10^{-12}$ at equality. Stream independence is essential even with independent dithers. At target one, with step two, two words and independent inactive uniforms on $[-1,1]$, a common fair sign selecting both centers at $+1$ or both at $-1$ preserves the zero means and lowers $11/9$ to $8/9$. The pinned dependent-residue example separately violates local conditional uniformity.

## Two bits

At target zero set $s=4/3$, $\rho=25/12$, $p=\mathbb E X^2-s$, $q'=\mathbb E Y^2-s$ and write $r=\mathbb E[XZ]$, $q=\mathbb E[YJ]$. Direct expansion gives

$$
D-2s\rho=(\sqrt{pq'}-(\rho-s))^2+s(\sqrt p-\sqrt{q'})^2+
  2(rq+\rho\sqrt{pq'}).
$$

The conditional variance bound gives $p\ge m^2+r^2/\rho$ and $q'\ge n^2+q^2/\rho$. Every term is nonnegative for **all means**. Constant centers minimize at zero with loss $s^2+\rho^2=881/144$.

For slope $3/5$, the base active word $t\in[-2,2]$ switches to $t+4$ on a triangle of probability $3/32$ with centroid $(t,Z)=(-3/2,5/3)$ and symmetrically to $t-4$ by reflection. This gives $p=3/4$, $r=5/4$. Reversing the slope gives $q'=p$, $q=-r$. The centers have magnitude at most $3/2<2$, leaving half a unit of headroom. All terms vanish and $D=50/9$. At unit slope the center clips at two and the loss becomes $24641/3600$.

The rectangular lattice indices are two each. One row and one column cost two bits with exact public dithers. Reusing the row for two independent copies of the zero-target column costs three bits and attains the same floor on each task. The [full menu](../../lattices/menus.md) permits these choices. A [fixed invertible gauge](../../lattices/frontier.md) imposes different restrictions. General inactive laws need separate decoder and rate justification. Simultaneous attainment with conflicting column directions remains open, as does broader OP4.

## Replay

Run from the repository root with Python 3.11.15 and the standard library. [Saved output](check.txt) · [Hashes](SHA256SUMS)

~~~sh
D=artifacts/tc-followup/reviews/active-challenge
shasum -a 256 -c "$D/inputs.sha256"
python3.11 -B "$D/check.py" | diff - "$D/check.txt"
(cd "$D" && shasum -a 256 -c SHA256SUMS)
~~~
