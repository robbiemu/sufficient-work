# One arbitrary spectrum against any number of close levels

Internal Codex AI calculation for [weighted support](../../../plans/weighted-planes.md). Independent review pending.

Take real products on orthogonal reducing planes with positive priced scales $a_i,b_i$, interior ordinary angles and no extra active directions. In arbitrary common output axes and arbitrary private axes let
$$
 M=U\operatorname{diag}(a)R^\top,\qquad N=V\operatorname{diag}(b)S^\top,\qquad
 U^\top V=\operatorname{diag}(c_i),\qquad s_i=\sqrt{1-c_i^2},\quad w_i=c_i+s_i-1.
$$
The four frames have orthonormal columns, the private widths can be arbitrary, and $0<c_i<1$. Write $e(N)=\|N\|_{1,e}-\|N\|_*$ for entrywise absolute sum less nuclear norm.

**Claim.** If $\max b_i/\min b_i\le501/500$, then
$$
              e(M)+e(N)\ \ge\ \sum_i\min(a_i,b_i)w_i.               \tag{1}
$$
There is no restriction on $a$, the number of levels or the spacings within the ratio. Prices and deterministic contacts follow below.

The [spectral integral](../README.md) pays for several nearby levels. Its scalar variation estimate has an obstruction for long lists. Here the dual of the first product stays fixed. Each matched row gets a price from a single private coordinate of the second product. The resulting correction uses the variance of the private singular scales only once per coordinate. Duplicate rows incur a separate cost visible even at a flat spectrum.

## Proof of the support price

Normalize both lists by $\min b_i$ and put $\epsilon=1/500$, $B=1+\epsilon$. Use
$$
 z_i=(u_i-c_i v_i)/s_i,\quad d_i=v_i+z_i-u_i,\quad
 Y=UR^\top,\qquad G=(V+Z)R^\top,\quad Z=[z_i].
$$
The columns of $V,Z$ form an orthonormal family. Thus $\|G\|_{\rm op}\le\sqrt2$, $\|G-Y\|_{\rm op}\le1$ by $\|d_i\|^2=1-2w_i$, and $\langle G,M\rangle=\sum_i a_i(1+w_i)$. The entries of $G$ with magnitude strictly above one lie in distinct rows and distinct columns. Call these the pivots. For each use the column axis $e$ and the row axis $f$ signed so that $g=f^\top G e>1$. Write $j$ for its row index, and $J$ for the coordinate projector on all pivot rows. Set
$$
 L=f^\top M e,\quad \alpha=R^\top e,\quad \xi=V^\top f,\quad
 W_j=\sum_i(a_i-b_i)_+w_i\alpha_i^2,\qquad x_j=\|\xi\|.
$$
Let $\pi(j)$ select a largest magnitude in each row of $N$, breaking ties arbitrarily. Define the private operator, column means and standard deviations
$$
 H=I+S\operatorname{diag}(b_i-1)S^\top,\qquad
 \beta_p=H_{pp},\qquad \sigma_p=\|(H-\beta_p I)e_p\|\le\epsilon/2.
$$
The bound uses the spectral midpoint. In row $j$ put $\beta=\beta_{\pi(j)}$. Set
$$
 \kappa_i=
 \begin{cases}
 1 & c_i\le4/5,\\
 w_i/c_i=1-c_i/(1+s_i)& c_i>4/5 .
 \end{cases}
$$
Use $\kappa\alpha$ for the vector with entries $\kappa_i\alpha_i$.

Take $\theta=3/5$ and set $x=Me-Lf$, $y=M^\top f-Le$. A pivot is active in the correction if
$$
              L>\beta,\qquad \theta\|x\|+(1-\theta)\|y\|<L-\beta .
$$
At active pivots use the signed correction and reserve
$$
 C_j=\sum_i(\min(L,b_i)-\beta)_+\kappa_i\alpha_i\xi_i,\qquad
 h_j=\sigma_{\pi(j)}\big(x_j\|\kappa\alpha\|-.86\big)_+ .
$$
Else set $C_j=h_j=0$. The [local estimate](pivot.md) proves
$$
 \begin{aligned}
 gL-|L|
 &\le\beta(g-1)+W_j+C_j-h_j\\
 &\quad+\theta(\|x\|-\langle x,Ge\rangle)
 +(1-\theta)(\|y\|-\langle y,G^\top f\rangle).                    \tag{2}
 \end{aligned}
$$
This is strict for $L<\beta$, and for $L>\beta$ with a nonzero tail. When $L\le\beta$ the two tail terms can be omitted.

Off the pivots each slack $|M_{jk}|-G_{jk}M_{jk}$ is nonnegative. Replacing the tail lengths in (2) by their absolute sums uses at most a fraction $\theta$ in one pivot column and $1-\theta$ in one pivot row of each such slack. Also $\sum_j W_j\le\sum_i(a_i-b_i)_+w_i$ over pivots by distinctness of their columns. Summing (2) therefore yields
$$
 \sum_i\min(a_i,b_i)w_i-e(M)
 \ \le\ \sum_{j\ {\rm pivot}}\big[\beta_{\pi(j)}(g-1)+C_j-h_j\big].
$$
The [partner estimate](partner.md) bounds this last sum by $e(N)$, proving (1).

## Equality

At equality the partner proof forces every row of $N$ to have at most one nonzero entry. Its normalized nonzero columns are a disjointly supported singular frame $F$ for the image. Every column has at most one entry on either side of $J$, and
$$
               \sum_{j\ {\rm pivot}}(g-1)=\sum_j\|F_{j,:}\|-\operatorname{rank}N .
$$
All pivots have $L\ge\beta$. Those above $\beta$ have zero tails by strictness. No ordinary slack is consumed. At $L=\beta$ both tails vanish too since all other dual entries in the same row or column have magnitude strictly below one. Thus each pivot is a singular pair of $M$ with $f=U\alpha$, $\|\alpha\|=1$ and $a_i=L$ on its support. The vectors $\alpha$ are orthonormal.

For each pivot $0<x_j^2=\sum_i c_i^2\alpha_i^2<1$, so it meets a two-entry column of $F$. Every such column meets exactly one pivot. The bounds
$$
 g=\sum_i\alpha_i^2(c_i+s_i)\le x_j+\sqrt{1-x_j^2}
$$
sum after subtracting one to equality by the preceding display. Strict concavity gives constant $c_i$ on each support. Projecting $f$ onto $\operatorname{im}V$ now identifies $V\alpha$ up to sign as that normalized column of $N$. Consequently the $b_i$ on the same support have a common value $\beta_{\pi(j)}\le L$.

Full use of the $W_j$ requires the span of the $\alpha$ to contain every coordinate with $a_i>b_i$ since all $w_i$ are positive. Counting these orthonormal vectors in each common scale and ordinary cosine group therefore assigns to the second product precisely the strict $a_i>b_i$ and a subset of the ties. Each corresponding column contributes $b_iw_i$. Equality in (1) fixes the remaining first excess. This classifies cost pairs and allows rotations within repeated joint groups.

## Budgets

Use the [shared-factor model](../../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula) with unpriced product operator norms at most one, a common orthogonal output change, private orthogonal input changes and one common invertible inner change. Round adjacently in range to ternary values with one reused weight draw. Require correct scalar and product means conditional on any supplied mode. Subtract $\|C_t\|_*-\|C_t\|_F^2$ from expected squared Frobenius loss on product $C_t$ to get excess $E_t$. Integer outputs obey $z^2\ge|z|$, so each excess dominates its oriented entrywise excess.

For unpriced spectra $A_i,B_i$ apply (1) to $a=A,b=\rho B$ at every price $\rho>0$. The ratio is invariant. In $(E_2,E_1)$ coordinates start at $(0,\sum_i A_i w_i)$ and add $(B_iw_i,-A_iw_i)$ in decreasing order of $A_i/B_i$. Interpolate between successive points and continue at zero first excess. A negative second budget is infeasible. These support bounds are attained by aligning one task on each plane and isolating each private singular column. The [shared partial identity](../../../../tc-overnight/shared/theory/nuclear-axes.md#simultaneous-nuclear-minima-in-all-dimensions) extends the output axes inside the shared image first and scales the common kernel basis to stay in range. Charge $2k(m+n_1+n_2)$ scalar bits for shared weight size $m\times k$ and private widths $n_t$, plus one supplied bit for mixing neighboring assignments at an unconditional budget. This gives the exact conditionally randomized minimum.

Deterministic contact on a declining face requires an assignment as above, including subsets at ties. This also holds for limiting costs. A positive supporting price forces both oriented entrywise bounds to converge to the same contact, and compactness of the outer axes gives a limiting orientation at equality in (1).

## Example and boundary

For eleven planes indexed from $0$ to $10$ take $A_i=(11-i)/12$, $B_i=(5000+i)/10000$ and alternate cosine-sine pairs $(3,4)/5,(7,24)/25$ starting with the first. The second ratio is $501/500$. At price one the first five planes pay on task two and the remaining six on task one, giving $(E_2,E_1)=(52521/62500,27/50)$. The central squared level has a gap sum above $3.5$ in the [earlier test](../README.md), beyond its $17/5$ threshold. This proof uses the same angle and column estimates independently of the number of gaps.

At a pivot with $c_i=3/5$, a pure singular direction $\alpha=e_i$, $a_i=b_i=1+\epsilon$ and $f=u_i$, using a trial price $\beta=1$ would miss $\epsilon w_i$. The term $C_j$ gives $\epsilon c_i$, since $f^\top v_i=c_i$. The difference is the discarded square $\epsilon\|u_i-z_i\|^2/2$. This calculation explains the positive part and the cap at $L$ in the correction. The actual price is the column mean, which equals its singular scale on an isolated private coordinate.

The correction can be negative. In the [replay](check.py) let $\alpha=(3,4)/5$, $b=(1,1+\epsilon)$, $S=I$, $L=2501/2500$ and both first scales equal $L/\cos\gamma$ for $\tan(\gamma/2)=10^{-4}$. Use $c_1=3/5$ and $c_2=\sin\phi$ for $\tan(\phi/2)=10^{-5}$. The row axis $f=\cos\gamma\,U\alpha-\sin\gamma\,n_2$ uses the second perpendicular partner in the notation of the [local proof](pivot.md). Its second $V$-component is negative while the first determines $\beta=1$. Only the second term in $C_j$ survives. The local proof keeps this sign through the square identity.

The ratio is sufficient. In the distant-pivot comparison the unused common-price margin must cover both $\epsilon$ and $\epsilon/2$. Can a larger interval be obtained by changing the row and column fractions and sharpening that comparison? General (1), the deterministic values between contacts and the [full OP4 criterion](../../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here.

## Replay

The [checker](check.py) uses rational operations with square-root bounds for examples and constants. The proofs give the general estimates. From the repository root run with assertions enabled.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/layer-partner/weighted
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
~~~
