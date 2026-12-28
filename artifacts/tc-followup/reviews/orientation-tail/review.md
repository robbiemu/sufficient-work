# Conditional tails for two centered gradient updates

The 64-row example approaches the Cantelli bound at every fixed dimension. Its complete head and full rankings can be strict, with both cutoff gaps bounded away from zero. Identical orientation laws give a different sharp limit near an antipodal pair. The fourth-moment theorem holds. Counting disjoint edges repairs the final estimate for its isotropic variant. The results concern the centered full-gradient cosine of two selected sets conditional on specified observations. [Statements reviewed](../../probes/sharp.md) · [Orientation model](../../probes/orientation.md) · [Pair diagnostics](../../probes/orientation-test.md)

## What the conditional model buys

Fix the observed projections, each residual length, and all information used to choose the sets and the trial scale $\lambda$. Given these observations, the positive-length directions are independent and centered. Write $K_i$ for their conditional second moments. The assumed overlap satisfies $\operatorname{tr}(K_iK_j)\le 1/d$ for distinct rows. Every pair dot $s_{ij}=u_i^\top u_j$ has conditional mean zero and second moment $\operatorname{tr}(K_iK_j)$. Two different dots have covariance zero. For edges with a shared vertex this follows by integrating their two independent endpoints given that vertex.

The centered linearized margin is $Q=\sum_{i<j}a_{ij}s_{ij}$ with $a_{ij}=2J_{ij}r_ir_j$. Put $S=\sum a_{ij}^2=V_1$. The true margin has mean $\mu$ and variance at most $S/d$. At $\rho\ge0$, a positive margin gives $2Z>\rho(\lambda X+Y/\lambda)\ge2\rho\sqrt{XY}$, and forces both norms positive. For $\mu>0$, Cantelli bounds failure by $S/(S+d\mu^2)$, including zero variance. A score reversal or tie uses its linear score difference directly.

The nonnegative threshold matters for the general AM–GM statement in the model note. For query $(1,3)$ take candidates $(1,0),(-1,3)$ and head coordinate one. The head and full winners differ, and their centered updates are negatives with squared norm $13/4$. Reveal both coordinates. At $\rho=-1/2$ and $\lambda=4$ the margin is $13/32>0$ with zero variance and actual cosine $-1$. All the positive-threshold tests here use $\rho=4/5$.

## A fixed cutoff gap at every dimension

For query $(1,1,2)$, use 15 common winners $(t,t,t)$, 47 common losers $(-t,0,0)$, and contenders $(p,t,0)+u,(p,0,t)+v$. The head takes the first two coordinates. The unit vectors $u,v$ occupy another $d$ coordinates. The head picks the first contender and full picks the second. With $x=(p+46t)/2$ the visible centered sums are $(x,12t,11t),(x,11t,12t)$, and the hidden sums are $(3u-v)/4,(3v-u)/4$. Writing $s=u^\top v$ gives

$$
 X=Y=x^2+265t^2+(10-6s)/16,\qquad
 Z=x^2+264t^2+(-6+10s)/16 .
$$

Both norms are positive. The cosine is below $4/5$ precisely when $s<-a$, where $a=(8x^2+2080t^2-35)/37$. Draw $u$ uniformly from a regular unit simplex and independently draw $v$ uniformly from its negatives in the same span. Both have mean zero and second moment $I/d$. The dots equal $-1$ with probability $1/(d+1)$ and $1/d$ otherwise. All projections, lengths, orders and memberships used above are deterministic under this law. At $p=6-48t,\ t=1/1000,\ d=64$, the predicted cosine is $0.896041860$, the adverse cosine is $0.799885154$ and the risk is $1/65$ against an upper bound $0.015422277$.

The following family preserves both ranking gaps even as the bound becomes sharp. Fix

$$
 t=22/219,\quad x_*=553/219,\quad p=94/219-2\epsilon,\qquad
             0<\epsilon\le1/100 .
$$

Here $x=x_*-\epsilon$ and $x_*^2+260t^2=9$. Thus $a=1-8(2x_*\epsilon-\epsilon^2)/37$ increases to one. Number the winners by $i=1,\ldots,15$ and add $it/1000$ to coordinate two. Number the losers by $j=1,\ldots,47$ and add $(15/47)jt/1000$ there. Each centered sum shifts by zero since $3\sum_{i=1}^{15}i=(15/47)\sum_{j=1}^{47}j$. Both winner scores strictly decrease with their positive shift and both loser scores strictly increase. Writing the shift as $yt$, the common winner score numerators are $2+y,4+y$ and their row norms are proportional to $\sqrt{1+(1+y)^2},\sqrt{2+(1+y)^2}$ respectively. All common winners have head score above $0.99$ and full score above $0.93$. The common losers have negative scores. The contenders lie strictly in between.

The exact cutoff gaps are $(p+t)/\sqrt{2(p^2+t^2)}-1/\sqrt2$ in the head and $t/\sqrt{6(p^2+t^2+1)}$ in full. Both decrease in $p$ throughout the displayed interval. Their minima at its upper endpoint exceed $3/25$ and $7/200$ respectively. At every fixed $d$, the ratio of actual risk to the bound is $(1+da^2)/(d+1)$ and tends to one. The adverse centered cosine tends to $4/5$ from below. At the endpoint that draw meets the threshold. [Exact ranks, margins and gap checks](check.py) · [Transcript](check.txt)

## Fourth moments and shared vertices

Assume $\mathbb E s_e^4\le\kappa/d^2$ for each contributing edge, always under the same conditional law. Set $w_e=|a_e|$, $H=\sum w_e^4$, and let $L,D$ sum $w_e^2w_f^2$ over unordered pairs of distinct edges with one or zero common endpoints respectively. Then $S^2=H+2L+2D$. A vertex occurring once in a product of four dots makes its expectation zero. The surviving multigraphs have one quadruple edge, two double edges, a triangle with a doubled edge, or a simple four-cycle. Their multiplicities are $1,6,12,24$. Hölder bounds each absolute expected product by $\kappa/d^2$.

Sum $w_e^2w_fw_g$ over triangles with a distinguished doubled edge to obtain $T\le L$ by $2w_fw_g\le w_f^2+w_g^2$. For each set of four vertices let $p,q,r$ be its three products of opposite edge weights, allowing absent edges to have zero weight. Its unoriented four-cycles sum to $pq+pr+qr\le p^2+q^2+r^2$. Thus the full cycle sum $C\le D$. The absolute coefficient sum is at most $H+18L+30D\le15S^2$. Markov at $|Q|\ge\mu$ gives (14).

For $K_i=I/d$ the expectations of two double edges and a simple four-cycle are $1/d^2$ and $1/d^3$. Integrating the vertex opposite a doubled edge gives $\mathbb E s_e^3/d$ for its triangle. Cauchy–Schwarz bounds its magnitude by $\sqrt{\kappa}/d^{5/2}$. Consequently

$$
 d^2\mathbb E Q^4
 \le \kappa H+(6+12\sqrt{\kappa/d})L+(6+24/d)D
 \le \max\{\kappa,\,3+6\sqrt{\kappa/d},\,3+12/d\}\,S^2 .
$$

This implies the stated isotropic factor for $d\ge1,\kappa\ge1$. In the pinned proof, substituting $2L\le S^2-H$ in the displayed trace estimate leaves $\kappa+6/d$ as the coefficient of $H$ after expressing the result in $H$ and $S^2-H$. The per-four-vertex inequality recovers the missing term. With one edge and independent signed basis draws in dimension 16, $d^2\mathbb E Q^4=16$ for unit edge weight, attaining the $\kappa$ coefficient. The independent replay enumerates 256 joint draws for a dense four-row signed simplex example and reconstructs its fourth moment $28355/27$ using all four graph types. [Replay](check.txt)

## One pair with and without identical laws

For any independent isotropic pair let $q=ds^2$. Its expectation is one. The polynomial $q^k-kq+k-1$ is nonnegative on $q\ge0$ and increases past one. Under $\mathbb E q^k\le\kappa$ this proves (15) at $da^2>1$. For $k=2$, Cantelli applied to $q$ adds $\kappa-1$ to $(da^2-1)^2$ in the denominator. For $\kappa=1$, strict convexity forces $q=1$ almost surely. The asymptotic leading constant in the pinned example takes odd $d\to\infty$ and $a\uparrow1$. The following fixed-dimensional refinement specifies the first marginal.

Fix $u$ uniform on the vertices $h_0,\ldots,h_d$ of the unit regular simplex. For every independent unit $v$ in its span the $q_i=d(h_i^\top v)^2$ sum to $d+1$. If $a^2\ge(d-1)/(2d)$, at most one $h_i^\top v$ can be below $-a$, because $\|h_i+h_j\|^2=2(1-1/d)$. Write $z=da^2>1$. When a bad vertex exists, convexity applied to the remaining $d$ entries gives

$$
 \sum_i q_i^k\ge z^k+d[1+(1-z)/d]^k .
$$

The right side increases in $z>1$. On every other draw the sum is at least $d+1$. The conditional chance of choosing a bad vertex, when one exists, is $1/(d+1)$. Hence

$$
 \Pr(s<-a)\le\min\left\{\frac1{d+1},\,
 \frac{\kappa-1}{z^k+d[1+(1-z)/d]^k-d-1}\right\}.
$$

For odd $d\ge3$, a balanced sign vector in the simplex hyperplane gives $q_i=1$ for all $i$. A negative simplex vertex gives one $q_i=d$ and $d$ entries $1/d$. Both uniform laws have mean zero and second moment $I/d$. Put $R=(d^k+d^{1-k})/(d+1)$ and mix in the negative simplex with probability $\min\{1,(\kappa-1)/(R-1)\}$. This attains the limiting upper bound at every fixed such dimension as $a\uparrow1$. For example, $d=3,k=2,\kappa=2$ gives adverse mass $3/16$, compared to $1/5$ from ordinary fourth-moment Cantelli at the limit. The limit counts the atom at $s=-1$. A strict test at $a=1$ has zero failures. The fixed-dimension optimum uses the prescribed first simplex marginal. [Balanced signs and exact moment checks](check.py)

For each fixed $\kappa>1$, eventually the mixture has adverse mass $(\kappa-1)/(d^k+d^{1-k}-d-1)$. Dividing by (15) gives $(z^k-kz+k-1)/(d^k+d^{1-k}-d-1)$, which tends to one as odd $d\to\infty$ and $a\uparrow1$. In the panel above $\mu=37a/20$ and $V_1=(37/20)^2$. Thus already one edge shows that order $d^{-2}$ in (14) is sharp with a positive margin bounded away from zero. The optimal universal multi-edge constant remains open here.

For independent **identically distributed** centered isotropic directions,
$\mathbb E s^3=\sum_{ijk}(\mathbb E[u_i u_j u_k])^2\ge0$, with subscripts here indexing coordinates. Consequently $\mathbb E[s^2(1-s)]\le1/d$, giving $\Pr(s<-a)\le1/[da^2(1+a)]$ for $0<a<1$. Taking $(s-h)^2(1-s)$ and $h=(1-a)/(da-1)$ for $d>1,\ a>1/d$ improves this to

$$
 \Pr(s<-a)\le
 \frac{d-1}{d(1+a)(da^2-2a+1)} .
$$

Indeed the numerator expectation is at most $h^2+(1+2h)/d$ and the polynomial is at least $(a+h)^2(1+a)$ on the adverse tail. Independent uniform draws from the signed orthonormal basis have an atom of mass $1/(2d)$ at $-1$ and all their other dots are nonnegative. This attains the fixed-dimensional limiting bound, including $d=1$ by the binary sign law. Conditioning those same draws on $s=-1$ leaves both individual laws uniform on the signed basis and makes their directions opposite with certainty. Conditional independence of the **joint** law is essential.

## Pair diagnostics on the two transfer banks

With $m=\binom n2$ and $l=\lfloor n/2\rfloor$, every edge has chance $l/m$ of appearing in an independent uniform maximum matching. Given the vectors, its expected sum of squared dots is $lA$, where $A$ is the all-pairs average. Jensen bounds the exponential moment of $lA$ by that of the matched sum. Within each fixed matching the disjoint pairs are independent, are bounded by one, and have means at most $1/d$. The chord inequality and the optimized exponential bound give $\exp[-l\,\mathrm{KL}(a\Vert1/d)]$ for $1/d<a<1$. Signed dots have pairwise zero covariance, giving the stated two-sided bound for their mean $B$. For a fixed average over overlapping panels, Jensen on their exponential moments and Cauchy–Schwarz on their variances preserve these bounds. A conditional interpretation for the whole collection requires the hypotheses after conditioning on the collection's declared observations.

If $K_i=I/d$, incident **squared** dots have zero covariance too, because each conditional square expectation given its common unit vector is $1/d$. Thus $\operatorname{Var}(A)\le(\kappa-1)/(d^2m)$, taking $\kappa=d$ for a bound from isotropy alone. At $a>1/d$ Cantelli gives

$$
              \Pr(A\ge a)\le
   \frac{\kappa-1}{\kappa-1+m(da-1)^2}.
$$

It also applies to a fixed panel average by Cauchy–Schwarz. Uniform signed basis draws in two dimensions give pairwise uncorrelated squares, yet all three edges of a triangle have square one with probability $1/4$ while the product of their probabilities is $1/8$. Choosing the first basis axis with probability $3/4$ instead leaves the directions centered and increases the covariance of two incident squares to $3/64$. Their mean square is $5/8$, satisfying the weaker trace hypothesis at effective dimension $8/5$. [Finite matching and covariance checks](check.txt)

The replay computed the query projection by a four-by-four inverse, checked positive residual lengths and positive pivots after subtracting $10^{-9}I$ from the normalized residual Gram, and recomputed both full and partial rankings from the local block Grams. All 192 proposed-versus-full comparisons matched the stored decision at cosine $0.8$ and at risk $0.05$ for each of the two dimensions. The table uses 16 fixed panels per model and $m=2016$ per panel. [Independent replay](panels.py) · [Output](panels.txt) · [Defined experiment](../../plans/query-policy.md)

| Pythia | Mean $A$ | Mean $B$ | Matching tail at 1024 | Signed two-sided tail at 1024 | Isotropic squared tail at 1024 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 70M | 0.011937003 | 0.042680470 | 0.544743329 | 0.000265920 | 0.004012205 |
| 160M | 0.009234303 | 0.046863539 | 0.669834345 | 0.000220566 | 0.007046794 |

At $d=64$, both observed squared averages fall below $1/d$. The signed two-sided bounds are $0.004254721$ and $0.003529062$. The 70M bank's 96 comparisons yielded 52 and 54 releases at $d=64,1024$ respectively. The 160M bank yielded 15 and 22. All released comparisons reached $0.8$ on these banks. The statistics were examined after earlier outcomes, share panels and queries, and describe model fit on this fixed collection. The stronger squared tail tests exact conditional isotropy. The matching and signed bounds allow row-specific second moments with bounded trace overlaps.

## Scope and replay

The construction isolates one residual pair at the actual 64-by-16 cutoff and realizes an adverse centered update at a strict one-row exchange. Typicality for a pretrained checkpoint or a training trajectory requires evidence about the conditional orientation law. Partial-head decisions, labels and cached gradients can carry directional information beyond the four query dots. An empirical test uses the candidate Gram as its outcome. Conditioning the theorem on that entire outcome would require a new justification of its hypotheses. The tied readout proxy in the local Qwen study also differs from an orthogonal head projection. This review replayed the two transfer banks. The 2,040 Qwen comparisons are outside its measured results. No exact cutoff or paid probe count follows from these conditional angle laws. A follow-up is to predeclare the conditioning information and test the signed and squared diagnostics on new panels before applying them to releases. [LESSER framing in the local report](../../../tc-overnight/reports/selection.md) · [Archived Qwen choices](../../span/README.md) · [T settlement criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)

This internal Codex review used Python 3.11.15 in the checkout at `8e0069e1566e73d77940a5c363b619a09b0ceaa7`. The input manifest pins the working-tree revision and the 32 transfer Grams. The finite examples use exact rationals and deterministic enumeration. The transfer replay uses floating-point stored Grams and checks numerical decisions. [Pinned inputs](inputs.sha256) · [Review manifest](SHA256SUMS)

~~~sh
set -e
set -o pipefail
review=artifacts/tc-followup/reviews/orientation-tail
probes=artifacts/tc-followup/probes
shasum -a 256 -c "$review/inputs.sha256"
python3.11 -B "$probes/sharp.py" | cmp - "$probes/sharp.txt"
python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
python3.11 -B "$review/panels.py" | cmp - "$review/panels.txt"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
~~~
