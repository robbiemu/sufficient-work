# An adaptive power lower bound for joint degree-two Gram certificates

There exist exact sign Hadamards of every sufficiently large order $d=4^b$ on which the all-ones H1 input requires
$$
  \Omega\!\left(\frac{d^{25/24}}{(\log d)^{1/6}}\right)
$$
scalar probes to certify a mask using **degree-two sum of squares from both Gram identities, sign squares and the observed signs**. This holds for arbitrary adaptive probes, arbitrary computation and any mask. The same obstruction holds even if the allowed normalized peak is a sufficiently small absolute constant times $d^{1/12}/(\log d)^{1/3}$, much larger than $\sqrt{2\ln(4d)}$.

A deterministic selector could exploit integrality or other information beyond this certificate class. No lower bound on unrestricted sign selection follows. The witnesses below are unit vectors giving exact first and second moments. They need not come from any distribution over scalar sign tables.

## Proof idea and provenance

Combine the small four-column sums in [spread.md](spread.md) with the moment construction of [moments.md](moments.md) and its [uneven load version](moments_load.md). The earlier degree-two argument for arbitrary adaptive patterns stops at $\Omega(d\log d)$. Simply knowing four-column sums had previously excluded sparse triangular or one-target certificates. The new step is to condition the joint construction on **asymmetric** heavy strips and use a weighted restricted norm to interpolate all remaining probes simultaneously. One axis has few known lines and the other has few remaining probes per line. A bound using just the four sizes loses a positive power of $d$ in the mixed term.

Here is a more general hypothesis sufficient for the proof. Let $A$ be a sign Hadamard, $H=A/\sqrt d$, and let $n$ be an integer tending to infinity with $d$, with $n\le d^{1/4}$. Suppose
$$
  \|H_{R,C}\|_{\rm op}\le 2(|R|/d)^{1/4}
       \quad (|C|\le n,\ R\text{ arbitrary}).                     \tag{1}
$$
Only this orientation is needed. By the fourth-power estimate (2) of [spread.md](spread.md), at every sufficiently large $d=4^b$ one can take $n=\lfloor c d^{1/4}/\log d\rfloor$ for a fixed $c>0$. Indeed for a unit $n$-sparse vector $x$, that estimate gives $\sum_i |(Hx)_i|^4\le4/d$. Apply Cauchy on $R$. The cited construction is existential and uses a partial spread. The remainder is deterministic for every table satisfying (1).

Fix $\delta=2^{-32}$ and $\lambda=n^{1/3}$. For any set of at most $\delta d n^{1/6}$ observed positions and any mask $s\in\{\pm1\}^d$ we construct a unit vector $e$ and unit vectors $v_{ij}$ satisfying
$$
\begin{aligned}
 v_{ij}&=A_{ij}e\quad\text{on observations},\\
 \sum_j\langle v_{ij},v_{kj}\rangle&=d\,{\bf1}_{i=k},
 &\sum_i\langle v_{ij},v_{il}\rangle&=d\,{\bf1}_{j=l},\\
 \left|\sum_j s_j\langle e,v_{pj}\rangle\right|&>\lambda\sqrt d
       \quad\text{for some }p.
\end{aligned}                                                       \tag{2}
$$
As in [moments.md](moments.md), these first and second moments respect the given quadratic equalities, the observed linear equalities multiplied by affine functions, and positivity on affine squares. A violating first moment also violates the second-moment bound by Cauchy. Thus (2) rules out the indicated certificate for a peak at most $\lambda$ even after any transcript on this table. If $\|As\|_\infty>\lambda\sqrt d$, use $v_{ij}=A_{ij}e$. Otherwise assume $\|As\|_\infty\le\lambda\sqrt d$.

## Asymmetric strips

Set
$$
 l=n^{5/6},\qquad h=\delta d n^{-5/6},\qquad
 a=\delta d n^{-2/3},\qquad
 \kappa=2(a/d)^{1/4}=2\delta^{1/4} n^{-1/6}.
$$
Give away all rows with more than $l$ observations and all columns with more than $h$. These sets $R,C$ have sizes at most $a,n$ respectively. Put $I=R^c,J=C^c$. In $I\times J$ the remaining observed set $\Omega$ has row degrees at most $l$, column degrees at most $h$, and $|\Omega|\le nh$. Note $h\le a$, $l\le n$, $lh=\delta d$, and $al=nh=\delta d n^{1/6}$. All these size bounds can be used as real numbers. Specify the actual signs times $e$ on the strips. Write
$$
 A=\begin{pmatrix}D&V^\top\\ U&B\end{pmatrix}.
$$
By (1), $\|D\|_{\rm op}\le\kappa\sqrt d$, so $U^\top U=dI-D^\top D$ and $V^\top V=dI-DD^\top$ have least eigenvalue at least $d/2$ when nonempty. Let $P_0,Q_0$ project onto the column spaces of $U,V$, and put $P=I-P_0,\ Q=I-Q_0$. Empty spans have zero projectors. Then
$$
 \|P_0 e_i\|\le\sqrt{2n/d},\qquad
 \|Q_0 e_j\|\le\sqrt{2a/d}.                                          \tag{3}
$$
In addition
$$
 \|(P_0)_{T,:}\|_{\rm op}\le\sqrt2\kappa\quad(|T|\le h),
 \qquad
 \|(Q_0)_{S,:}\|_{\rm op}\le\sqrt2\kappa\quad(|S|\le n).              \tag{4}
$$
For example, $U(U^\top U)^{-1/2}$ has orthonormal columns, and $U_{T,:}$ has operator norm at most $\kappa\sqrt d$ by (1) since $|T|\le a,|C|\le n$. The other bound uses $V_{S,:}^\top=A_{R,S}$.

The identities $BV=-UD^\top$, $B^\top U=-VD$ give $PB=BQ$ and
$$
 B=M_0+PBQ,\qquad M_0=P_0 BQ_0.
$$
Thus $(PBQ)(PBQ)^\top=dP$ and $(PBQ)^\top(PBQ)=dQ$. Also $M_0M_0^\top=dP_0-UU^\top$, so $\|M_0\|_{\rm op}\le\kappa\sqrt d$. Using (3),
$$
 \|M_0\|_{\max}\le 2\kappa\sqrt{an/d}=4\delta^{3/4}.
$$

## Simultaneous interpolation

For every matrix $Z$ supported in $\Omega$, let $G=\|Z\|_{\max}$. By the degree bounds $\|Z\|_{\rm op}\le\sqrt{lh}\,G$. Equations (3) and (4) give
$$
 \|P_0 Z\|_{\max}\le 2\kappa\sqrt{nh/d}\,G,\qquad
 \|ZQ_0\|_{\max}\le 2\kappa\sqrt{al/d}\,G.
$$
For the first estimate use $\|P_0 Z_{:,j}\|\le\sqrt2\kappa\sqrt h\,G$ and pair with $P_0e_i$. The row version uses $l\le n$.

The crucial estimate for the product of both projections uses the column degrees $c_j$. For $v\in\operatorname{ran}Q_0$,
$$
 \|Zv\|^2
 \le lG^2\sum_j c_j|v_j|^2
 \le lhG^2 \max_{|S|\le n}\|v_S\|^2
 \le 2lhG^2\kappa^2\|v\|^2.                                       \tag{5}
$$
Indeed $0\le c_j/h\le1$ and $\sum_j c_j/h\le n$, so one may put all the weight on the $n$ largest squares. The last inequality uses (4). Taking $v=Q_0 e_j$ and using (3) for both endpoints gives
$$
 \|P_0 ZQ_0\|_{\max}\le 2\sqrt2\,\kappa\sqrt{anlh}\,G/d
                  =4\sqrt2\,\delta^{5/4}G.
$$
Without the factor $\kappa$, the elementary bound grows like $n^{1/6}$. Combining the three terms,
$$
  \|Z-PZQ\|_{\max}\le 14 \delta^{3/4}\|Z\|_{\max}.                  \tag{6}
$$

Let $E$ extend coordinates on $\Omega$ by zeros, $\mathcal S X=PXQ$, and $K=E^\top\mathcal S E$, using Frobenius inner products. By (6), $\|I-K\|_{\infty\to\infty}\le14\delta^{3/4}<1/2$. Since $K$ is symmetric, $K$ is positive definite and both the infinity and operator norms of $K^{-1}$ are at most two. Put
$$
 Z=EK^{-1}E^\top(B-M_0),\qquad M_1=M_0+PZQ.
$$
Then $\|Z\|_{\max}\le3$, $\|Z\|_{\rm op}\le3\sqrt{\delta d}$, $M_1=B$ on $\Omega$ and $\|M_1\|_{\max}$ off $\Omega$ is at most $46\delta^{3/4}$. Omit the $E$ terms for empty $\Omega$.

## Planting the peak

The projection onto those $X=PXQ$ that vanish on $\Omega$ is
$$
 \Pi=\mathcal S-\mathcal S EK^{-1}E^\top\mathcal S.
$$
Thus $0\le\mathcal S-\Pi\le2\mathcal S EE^\top\mathcal S$. For any free coordinate vector $f$ off $\Omega$, (3) yields
$$
  1-\langle f,\Pi f\rangle\le 6(a+n)/d.                            \tag{7}
$$
Indeed $1-\langle f,\mathcal S f\rangle\le2(a+n)/d$ and $E^\top f=0$. Taking partial traces, summing out the second or first coordinate respectively, gives
$$
 0\le dP-\operatorname{Tr}_J\Pi\le(a+n+2l)P,\qquad
 0\le dQ-\operatorname{Tr}_I\Pi\le(a+n+2h)Q.                        \tag{8}
$$
For the first use $\operatorname{Tr}_J\mathcal S=(d-|R|-|C|)P$ and
$\operatorname{Tr}_J(\mathcal S EE^\top\mathcal S)=P\operatorname{diag}_i(\sum_{j:(i,j)\in\Omega}Q_{jj})P\le lP$.

For any $p\in I$ put $X=e_p s_J^\top$. Then
$$
 \|(I-\mathcal S)X\|_F^2
 \le2n+\|Q_0s_J\|^2
 \le2n+4a\lambda^2+4\kappa^2 n .
$$
Indeed $V^\top s_J=(As)_R-Ds_C$ and $\|Q_0s_J\|^2\le(2/d)\|V^\top s_J\|^2$. Also $\|E^\top X\|^2\le l$. Therefore
$$
 \|(I-\Pi)X\|_F^2\le5\|(I-\mathcal S)X\|_F^2+4l\le20\delta d+o(d).
$$
Set $Y=\Pi X$, so $\langle X,Y\rangle=\|Y\|_F^2\ge3d/4$ for sufficiently large $d$. Equation (7) gives $|Y_{ij}|\le1+\sqrt{6(a+n)}$ at every free cell.

Take $M=M_1\pm(2\lambda/\sqrt d)Y$, choosing the sign to increase the absolute row score including the fixed columns. Its magnitude is at least $3\lambda\sqrt d/2$. We have $M=B$ on $\Omega$ and $M=M_0+N$ with $N=PNQ$. The bounds are
$$
 \|N\|_{\rm op}/\sqrt d\le3\sqrt\delta+2\lambda/\sqrt d,\qquad
 \max_{\rm free}|M_{ij}|\le46\delta^{3/4}+2\sqrt{6\delta}+o(1).
$$
The second uses $a\lambda^2/d=\delta$ and $n\lambda^2/d=o(1)$. As $M-B=P(M-B)Q$, all cross equations with the fixed strips hold for these means.

## Exact positive covariance

For completeness the correction in [moments.md](moments.md) applies as follows. On the bulk coordinate space seek $W\succeq0$, $W=\Pi W\Pi$, with
$$
 \operatorname{diag} W=(1-M_{ij}^2)_{ij},\quad
 \operatorname{Tr}_J W=dP-NN^\top,\quad
 \operatorname{Tr}_I W=dQ-N^\top N.
$$
The last two are $BB^\top-MM^\top$ and $B^\top B-M^\top M$. The target triple $(\xi,F,G)$ is compatible, meaning $\xi$ vanishes on $\Omega$, its row and column sums give the diagonals of $F,G$, and $F=PFP,G=QGQ$ are symmetric. This is true of every triple from a symmetric $W=\Pi W\Pi$.

Start with $W=\Pi$. By (7), (8) and the mean estimates, the residual triple has size $\rho=\max(\|\xi\|_{\max},\|F\|_{\rm op}/d,\|G\|_{\rm op}/d)<1/100$ for large $d$. For a compatible residual use
$$
 T=\operatorname{diag}(\xi)+F_{\rm off}\otimes I_J/|J|+ I_I\otimes G_{\rm off}/|I|
$$
where the subscript removes the diagonal. It realizes the residual before compression and has operator norm at most $9\rho$ since $|I|,|J|\ge d/2$. Add $\Pi T\Pi$ to $W$. At a free cell the new residual is at most $2\|T\|_{\rm op}\sqrt{6(a+n)/d}$ by (7). The new first partial-trace residual is at most $2\|T\|_{\rm op}\sqrt{d(a+n+2l)}$. Indeed $U_0=P\otimes I_J\ge\Pi$ is a projection, the first partial trace of $U_0TU_0$ is $F$, and for any unit $x$ use Cauchy on the vectors $(U_0-\Pi)(x\otimes e_j)$ and $(U_0+\Pi)(x\otimes e_j)$. Their squared norms sum over $j$ to at most $a+n+2l$ by (8) and $4d$, respectively. The other residual uses $h$ in place of $l$. Since $a+n+h+l=o(d)$, the new size is at most $\rho/2$ for large $d$.

Iterating gives an exact limit differing from $\Pi$ by operator norm at most $18/100$, supported in its range and hence positive semidefinite. Realize it as a Gram matrix of vectors orthogonal to $e$, then add $M_{ij}e$ at each bulk cell. The diagonal ensures unit length and zero residual vectors on $\Omega$. The two partial traces and fixed-strip identities give (2).

## Example, limitation and next test

For squared coordinates $(9,4,1,1)$, degree caps $h=3$ and $n=2$, and degrees $(3,1,2,0)$, the middle step of (5) reads $33\le39$. Degrees $(3,3,0,0)$ give equality. Thus the same small-set projection estimate that controls a single sparse vector controls the weighted load of every probe pattern at once. No random probe order is used.

A general sign Hadamard need not satisfy (1). In Walsh order $d=2^k$, take $C$ a subspace of size $32$, $R=C^\perp$. Then $\|H_{R,C}\|_{\rm op}=1>2(1/32)^{1/4}$. Nor does a vector solution at degree two imply an actual scalar completion. A next question is whether additional low-degree identities, in particular degree-four Gram constraints, eliminate this joint obstruction.

## Finite checks

Run `python3 -B joint_gram_check.py` here. It checked 41,721 weighted inequalities and used exact rationals for a Walsh order-16 interpolation with three known rows, two known columns and four bulk observations. The four coefficients of $Z$ were $-80/63,8/7,-8/7,-80/63$. All 14 column tests for the weighted step in (5) passed.

For a separate exact example take $A=W_{64}$ and $s_j=(-1)^{j_{\rm low}\cdot j_{\rm high}}$ using the two groups of three bits. Observe all 64 diagonal signs. Set $M_{ii}=A_{ii}$, $M_{0j}=s_j/2$ for $j>0$, and all other entries zero. Start a covariance with diagonal $1-M_{ij}^2$. For distinct rows $a,b$ divide $-(MM^\top)_{ab}$ equally over the correlations at shared columns $j\notin\{a,b\}$. For distinct columns $a,b$ divide $-(M^\top M)_{ab}$ over shared rows $i\notin\{0,a,b\}$. Put all other off-diagonal entries at zero. These two sets of pairs are disjoint. The exact check found zero covariance on observed coordinates, minimum diagonal-dominance slack $1/4$ on the free coordinates and all 4,032 off-diagonal Gram equations (each unordered pair once per axis) satisfied. The true peak is $8$ in unnormalized units, while the planted first-moment score is $65/2$, strictly above $\sqrt{128\ln(256)}$. This demonstrates the covariance mechanism at a small order. It does not test the asymptotic constants or give a scalar completion.
