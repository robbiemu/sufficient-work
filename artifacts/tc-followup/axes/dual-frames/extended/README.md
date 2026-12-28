# Several distinct small sines among large angles

Internal Codex AI investigation for [weighted support](../../../plans/weighted-planes.md). Independent review pending. This extends the [one-extra-cosine argument](../README.md), which remains pinned. A finite arithmetic correction to its replay appears below. The argument here uses the same [checked mixed-cosine result](../../../reviews/flat-rows-check/review.md) and [scalar test](../../flat-rows/README.md#reduction-to-one-row).

**Claim.** For real subspaces of arbitrary ranks and every orthonormal basis,
$$
 D(S)+D(T)\ge F(S,T)
$$
with the definitions in the [earlier note](../README.md). Allow any number of paired ordinary cosines in $[0,3/5]\cup\{1\}$ and any further pairs with sines satisfying
$$
 0<s_i\le\sigma\le 10^{-4},\qquad
 |s_i-s_j|\ge 16\sigma^3 \quad\text{whenever }s_i\ne s_j .               \tag{1}
$$
Only these further pairs enter (1). There is no lower bound on their smallest positive sine. In particular, given any finite positive list, multiplying all entries by the same sufficiently small factor produces an admissible list of extra sines, including repetitions. This permits arbitrarily many distinct extra angles.

The new idea is to integrate the second cap over subsets ordered by sine. At large row lengths this makes the remaining coefficients nearly linear in the cosines. At small row lengths the cost of passing a threshold is covered by the variance of the sines.

## Setup

Use the row variables $e,p_i,X_i,Y_i,Q_i,x,y,z,t$ from the earlier note, with $H$ now the sum of **all** extra planes. For $I$ a subset of their indices let $h_I=\sum_I p_i$, $Q_I=\sum_I Q_i$. For $0<k_i<1$ with $W_i=c_i(1+k_i^2)-2k_i>0$ form
$$
 A=\left(\left(\frac{X_i-k_i Y_i}{\sqrt{W_i}}\right)_{i\in I},e_0\right),
 \quad B=\left(\left(\frac{Y_i-k_i X_i}{\sqrt{W_i}}\right)_{i\in I},e_0\right),
 \quad M_I=\mathcal B(A,B)-Q_I-(1-h_I).
$$
Here $e_0$ contains the coordinates orthogonal to the planes of $I$. As before $\sum_e AB^\top=I_{\rm frame}$ and $\sum_e M_I\ge0$. The unit cap gives $M_I\le h_I-Q_I$. Use the original right hand side of [(2)](../../flat-rows/README.md#reduction-to-one-row) with **both** additional charges
$$
 \lambda M_* + \mathcal L,
 \quad \mathcal L=\int_0^\sigma g'(r) M_{I_r}\,dr,
 \quad g(r)=r-\beta(1-\sqrt{1-r^2}),\quad \beta=.500001,\quad \lambda=.76.
$$
Use all extra planes with $k_i=1-\sqrt{s_i}$ in $M_*$. For $I_r=\{i\in H:s_i\le r\}$ use $k_i=1-2s_i$. In both constructions $W_i=(1-k_i)^2-(1-c_i)(1+k_i^2)$, positive since $1-c_i\le .501s_i^2$. Also $0<g'(r)\le1$. Thus the summed charges have the desired sign. The cap from the original right hand side is still called $J$ and its thresholds remain $\min(c_i,.25)$.

## Rows with $z\ge .01$

Write $h=h_H$. For $h=0$ the additional charges vanish. In this section only, normalize the $H$ component to unit length, so $\sum_H p_i=1$ and the $X_i,Y_i,Q_i$ on $H$ are now normalized. Keep $x,y,z,t$ and the charges themselves unscaled. Put
$$
 a=\|X\|,\quad b=\|Y\|,\quad d=\langle X,Y\rangle,\quad
 n=ab-d,\quad l=a+b,\quad q=\sum_H Q_i,\quad \delta_i=p_i-Q_i.
$$
Then $n\le\|X-Y\|^2/2\le\sigma^2$, $|q-d|\le\sigma^2$, and
$$
 -(1-c_i)p_i\le \delta_i\le1.01p_i .
$$
Indeed $-(1-c_i)p_i/2\le X_iY_i\le(1+c_i)p_i/2$. The two extra charges satisfy
$$
 M_*/h\le\min(1-q,1.02\sigma),\qquad
 \mathcal L/h\le\sum_H(g(\sigma)-g(s_i))\delta_i\le1.01\sigma.           \tag{2}
$$
For the first inequality sum the bound from $\|A+B\|^2/4$ in [(1) of the earlier note](../README.md#a-tilted-pair) componentwise, obtaining $1.02\sum s_i p_i$. For the second integrate the cap bound $M_{I_r}\le h_{I_r}-Q_{I_r}$ with the original unscaled masses.

Use the [same split and outside estimates](../README.md#rows-with-zge-01), overriding the original split by $\mu=.23$ when $z\ge1.95$ and $q<1$. Let $E=(a-x)^2/(2x)+(b-y)^2/(2y)$. The slack on $H$ divided by $h$ is at least
$$
 l+.74 E-.126 n-\mu-d-(1-\mu)q-\sum_H s_i\delta_i
                  -(\lambda M_*+\mathcal L)/h.                          \tag{3}
$$
Indeed the original arithmetic-geometric mean loss is bounded by $.251$ times $n/2+(ya-xb)^2/(4t)$ since every $(.25-\mu)/c_i\le .251$ and the individual terms are squares. The square term is at most $E$.

The [quadratic endpoint test](../README.md#rows-with-zge-01) now gives the lower bound
$$
 P(l)-4\sigma,\qquad P(l)=l-\mu-(2-\mu)l^2/4+.37(l-z)^2/z.
$$
Use $d\le l^2/4$, $q\le d+\sigma^2$, (2) and the bounds on $n,\delta_i$. The same endpoint margins exceed $4\sigma$. At $l=2$, $z\le1.95$ the lower bound $.37(.05)^2/1.95$ suffices. For $q\le.98$, $l^2=(a-b)^2+4ab\le 4q+10\sigma^2<(1.99)^2$ as needed. This leaves $z\ge1.95$ and $q>.98$.

### Large lengths at near contact

Let
$$
 C=\sum c_i p_i,\quad L=1-C,\quad d_i=c_i-C,\quad
 V=\sum d_i^2p_i,\quad D=\sum d_i\delta_i,\quad U=\sum d_i^2\delta_i .
$$
All sums in this step are on $H$. Put $m=d-\beta D=Cq-(1+\beta)D$, $v=|q-1|\le.02$. The cap choices in (2) turn (3) into at least
$$
 l-1-m+[\mu+\lambda+g(\sigma)+\beta L-1](q-1)-.126 n.                  \tag{4}
$$
In fact $s_i-g(s_i)=\beta(1-c_i)$, the reason for this density. Since $0\le g(\sigma)+\beta L\le\sigma$, the bracket times $q-1$ is at least $.0099v$.

We prove
$$
 l^2-(1+m)^2\ge n-v^2-.002v .                                        \tag{5}
$$
This suffices because $3\le l+1+m\le5$ by $d\ge q-\sigma^2$, $l\ge 2\sqrt d$ and $|D|\le3L$. Thus $l-1-m\ge .2n-v(v+.002)/3$ in (4).

Using $a^2+b^2=1+\sum c_i^2(p_i-2\delta_i)$ gives
$$
 l^2-(1+m)^2
 = V+2n-C^2v^2+
 [A_0+2(1+\beta)C(q-1)]D-(1+\beta)^2D^2-2U,
 \quad A_0=2\beta-2(1-\beta)C .
$$
The choice of $\beta$ ensures $4\cdot10^{-6}\le A_0\le4.1\cdot10^{-6}$ because $L\le\sigma^2$. Also
$$
 \sum |d_i|p_i\le2L,\qquad |D|\le3L,\qquad |U|\le1.01V,\qquad
 V\le2\sigma^2 L.
$$
If $v\ge L/100$, the total possible loss from the terms with $D,U$ is at most
$$
 3(4.1\cdot10^{-6}+4v)L+27L^2+4.04\sigma^2 L\le .002v,
$$
proving (5).

Now $v<L/100$. Then $\sum |\delta_i|\le v+2L$ by the negative bound on $\delta_i$, giving $D^2\le3\sigma^2 V$ by Cauchy–Schwarz. We check
$$
 V+A_0D-2U\ge .99V-.01n .                                            \tag{6}
$$
This proves (5), since the remaining mixed term costs at most $12Lv$.

Swap the two frames if needed so $a\ge b$, and set $R=b/a$, $t_i=Y_i-RX_i$. We have
$$
 R\ge d\ge q-2L,\qquad 1-R\le 3L,\qquad \sum t_i^2=2Rn.
$$
For the second inequality on $d$ use $|q-d|\le\sum (1-c_i)p_i/c_i\le 2L$. Define
$$
 G(u)=1+R^2-2Ru,\quad
 f(u)=1-\frac{R(1-u^2)}{uG(u)}
 =1-\frac{1+u}{2u}\frac{2R(1-u)}{G(u)}.
$$
The plane identity $s_i^2 p_i=X_i^2+Y_i^2-2c_i X_iY_i$ yields
$$
 \delta_i=f(c_i)p_i+\frac{(R^2-1)X_i t_i+R t_i^2}{c_i G(c_i)}.
$$
At $C$, $|f(C)|\le9L$ since $G(C)\ge 1-C^2\ge L$ and $f(C)\le (1-R)^2/G(C)$, $f(C)\ge-L/(2C)$. Subtract $f(C)p_i$ from $\delta_i$ in $A_0D-2U$. The subtracted part contributes $-2f(C)V$.

* If $1-c_i<L/2$, then $d_i>L/2$ and $0<A_0-2d_i\le A_0$. Here $\delta_i-f(C)p_i\ge -10L p_i$. The contribution $d_i(A_0-2d_i)(\delta_i-f(C)p_i)$ is at least $-20 A_0 d_i^2 p_i$.
* On the remaining indices $G(c_i)\ge 1-c_i^2\ge\max(L/2,|d_i|)$. Throughout the interval between $C$ and $c_i$ we have $|f'|\le80$. Indeed the derivative of the second fraction in the last expression for $f$ has magnitude $2R(1-R)^2/G^2\le72$. Consequently the sum on these indices of $|d_i|\,|\delta_i-f(C)p_i|$ is at most
$$
 80V+13\sqrt{2Vn}+4n\le100(V+n),
$$
using $1-R^2\le6L$, $X_i^2\le p_i$. Multiply by $|A_0-2d_i|\le4.2\cdot10^{-6}$.

Together these bounds give (6), closing the large rows.

## Rows with $z\le .01$

Return to the actual, unscaled components. Assume $h>0$. Define
$$
 D_c=\sum_H c_i X_iY_i,\quad B_0=\sum_H s_i p_i,\quad
 A_0'=\sqrt{\sum_H s_i^2 p_i}=\sqrt h\,\rho,\quad
 V_s=h\rho-B_0,\quad E_s=\sum_H(s_i-\rho)^2p_i=2\rho V_s .
$$
Write $m_0$ for the active mass outside $H$, $u=\min(\|X\|,\|Y\|)$ and $w=\max(\|X\|,\|Y\|)$. The [small-row argument](../README.md#rows-with-zle-01) starts with
$$
 z^2\ge (A_0')^2+2(t+D_c)+.4m_0,\qquad |D_c|\le uw\le t.
$$

For either tilted pair let $k$ denote $1-\sqrt\rho$ or $1-2\rho$ respectively. Bounding the cap by $\|A/\sqrt k+\sqrt k B\|^2/4$ or its reversal gives
$$
 M_I+Q_I\le \frac{(1-k)^2}{4k}(1-h_I)
 +\sum_I \frac{((1+k)(1-k_i)X_i+(k-k_i)(Y_i-X_i))^2}{4k W_i}.        \tag{7}
$$
Use the order with the smaller total projection on $H$ in the first term of each square.

* For $M_*$, $W_i\ge.999s_i$. The first squared term alone divided by $4k W_i$ is at most $1.002X_i^2$. The second alone costs at most $(s_i-\rho)^2p_i$ by $(X_i-Y_i)^2\le 2(1-c_i)p_i$ and $|k-k_i|=|s_i-\rho|/(\sqrt{s_i}+\sqrt\rho)$. Bounding a square of a sum by $1.02$ and $51$ times the individual squares gives
$$
 M_*\le 1.03u^2-Q_H+.26\rho(1-h)+51 E_s.
$$
We still have $M_*\le1.02 B_0$ by the componentwise argument for (2).
* For $M_{I_r}$, $W_i\ge2.99s_i^2$. The two separate bounds are $1.35 X_i^2$ and $2(s_i-\rho)^2p_i$. Multiplying by two and using $|Q_I|\le1.01t$ yields
$$
 M_I\le4t+4E_s+2\rho^2(1-h_I).
$$
Also the symmetric bound $\|A+B\|^2/4$ gives $M_I\le4t+\sum_I s_i^2 p_i$, since $(1-k_i)^2/W_i\le1.34$, $\sum_I(X_i^2+Y_i^2)\le \sum_I s_i^2 p_i+2t$ and $\sum_I |X_iY_i|\le t$. Hence
$$
 M_I\le4t+4E_s+2\rho^2\min(h_I,1-h_I)
$$
by $s_i^2\le2(s_i-\rho)^2+2\rho^2$.

For $h\le1/4$ we have $B_0\le z/2$. Use $\mathcal L\le4\sigma t+\sigma^2 B_0$ and $M_*\le1.02 B_0$. The old pre-cap charge is at most $B_0+2m_0+1.76 t$, and $J\le t$. Thus the total fits under $1.8B_0+2m_0+3t\le z$ as before.

For $h>1/4$ integrate the last bound using $\min(v,1-v)\le2v(1-v)$. This gives
$$
 \mathcal L\le4\sigma t+4\sigma E_s+
 4\rho^2\left(\sigma h(1-h)+\sum_{i<j} p_i p_j|s_i-s_j|\right).
$$
Indeed each split pair contributes its gap to the integral of $h_I(h-h_I)$ with weight $p_i p_j$. By (1),
$$
 4\rho^2\sum_{i<j}p_i p_j |s_i-s_j|
 \le\frac{\sum_{i<j} p_i p_j(s_i-s_j)^2}{4\rho}
 =\frac{(h\rho+B_0)V_s}{4\rho}\le V_s/2 .
$$

The old bound on $J$ is now $t/2+Q_H/8+m_0/2$ if $u\le w/2$, or $uw/(8\min_H c_i)+Q_H/8+1.5m_0$ otherwise. This uses the same arithmetic-geometric mean ratios as before. The resulting product terms have coefficients
$$
 (1+c_i-s_i-.125-\lambda)/c_i
$$
within $.001$ of $1.115 c_i$. Use $u^2\le t/2$ in the first case and $u^2\le t$ in the second. Since $1/(8\min_H c_i)+1.03\lambda<.91$, the entire proposed charge is at most
$$
 B_0+4m_0+1.115D_c+.92t+.21\rho(1-h)+.51 V_s .
$$
Here $(51\lambda+4\sigma)E_s\le .01 V_s$, and $.26\lambda\rho+4\rho^2\sigma h\le.21\rho$. Finally
$$
 z-B_0\ge \rho\sqrt h(1-\sqrt h)+V_s+(t+D_c)/z+m_0/(5z).
$$
The first term is at least $\rho(1-h)/3$, and $1.115D_c+.92t\le 1.115(t+D_c)$. This pays the charge. As before use continuity for vanishing projections. The comparison follows by summing over axes.

## Why a gap of cubic order appears

For this particular proof, dropping the gap condition fails at a single row. Take two extra planes with $0<s_1<s_2\le10^{-4}$ and $\Delta=s_2-s_1\le s_1^3/2$. Place mass $1/2$ on each of $u_1^\perp,u_2^\perp$. Then $X=0$, both $Q_i=0$, and the old row slack is
$$
 \sqrt{(s_1^2+s_2^2)/2}-(s_1+s_2)/2
 \le \Delta^2/(8s_1)\le \Delta s_1^2/16.
$$
The full tilted cap contributes a nonnegative correction because its subtracted amount is zero. The integral has zero charge below $s_1$ and nonnegative charge above $s_2$. In between, $I_r=\{1\}$. Write $k=1-2s_1$, $T=s_1^2/W_1\in[1/4,1/2]$. In the selected plane the scaled projections are $(-k,1)\sqrt{T/2}$ up to common sign, and the inserted component has squared norm $1/2$ on both sides. Thus the correction before capping is
$$
 \frac{\sqrt{(1+k^2 T)(1+T)}-1-kT}{4}
 =\frac{(1-k)^2 T}{4(\sqrt{(1+k^2 T)(1+T)}+1+kT)}
 \ge s_1^2/12 .
$$
Capping at one would leave a correction of $1/2$. Since $g'\ge .99$, the integral exceeds the old slack. This excludes the unchanged row proof for these angles. The small-angle inequality by itself is [already known](../../../reviews/common-coordinates/review.md).

## Consequence, correction and checks

For the [weighted target](../../../plans/weighted-planes.md) the [leading-line comparison](../../../reviews/leading-charge/review.md) now permits any number of extra reducing angles under (1) when each positive singular list is constant except for at most one larger entry. The row bound handles the two full images at each price. Higher thresholds with at most one line on one side use the earlier comparison. The integral therefore gives (P), hence the [conditional polygon](../../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula) with the original scalar fields and one mode bit in the stated ternary model.

Take the four cosine-sine pairs $(3,4)/5$, $(5,12)/13$, $(N^2-1,2N)/(N^2+1)$ for $N=20000,200000$. The two small sines differ by over $.00008$, above the required $16\cdot10^{-12}$. For scales $(1,1/2,1/2,1/2)$ and $(1/2,3/4,1/2,1/2)$ the support at second price $4/3$ is $4/15+2/13+\sum_N(N-1)/(N^2+1)$. Taking $N=20000,20001$ instead still passes. Taking $N=20000,20000.00001$ gives the obstruction just proved. Is there a way to replace the linear gap cost of separate thresholds by a quadratic one? General (P), deterministic interiors and the full OP4 criterion remain open here.

**Correction to the pinned [earlier replay](../check.py).** On the second obstruction row in the [earlier note](../README.md#why-the-complementary-pair-alone-stalls) the first complementary component on plane two is $\sqrt{d\epsilon}$, where $d=3/5$. The old code incorrectly used $\sqrt{\epsilon/d}$ in a lower bound. The lower bound on the squared norm product is $d\epsilon(1-\epsilon)s^2/c$. Using $.35s\sqrt\epsilon$ for the resulting correction lower bound at $\epsilon=10^{-24}$ works for both examples. On the first row their deficits exceed $(1-h)/16$, where $h=2c/(1+c)$, and each necessary subset can save at most $1-h$. Hence the needed total weight exceeds $1/16$. On the second row $.35s\sqrt\epsilon/16$ exceeds $\epsilon/s$, already an upper bound on the slack. The [corrected replay](check.py) checks both comparisons and reproduces the failure of $.45$.

The rational replay checks these examples, finite constants and scalar identities. The general result is analytic. Run from the repository root.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/dual-frames/extended
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
~~~
