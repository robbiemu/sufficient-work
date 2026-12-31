# Choosing the sign law to handle correlations inside blocks

Use the [initial two-table call](whole.md) with $U=KH^\top$,
$\lambda=\ln(100d)$, $\gamma=\tau^2/(256\lambda)$ and
$a^2=s_0/(MW_N)$. Partition the row indices into blocks of size at
most $m$. Write
$$
        U=L+V,\qquad L=\operatorname{blockdiag}(U_{GG})_G .
$$
The following conditions suffice for a **complete common reply with
zero errors** at all sufficiently large orders.

* $m$ and $r\ge1$ are at most polylogarithmic in $d$, with
  $a^2r\lambda=o(1)$.
* $\|L\|\le 1-1/r$ in operator norm.
* $\alpha=\max_{i,j}|V_{ij}|\le d^{-\xi}$ for some fixed $\xi>0$.

Every block can contain large diagonal entries and short cycles. A
change of sign probabilities sums the visits inside each block before
we estimate the cost of returning to a previously visited block.
The proof chooses a witness for the pair and gives no cost bound for
finding flags on one unknown table.

## A centered matrix on each block

Put $t=1-\gamma$. On each block $G$ independently choose a diagonal
sign matrix $D_G$ with probability
$$
                 2^{-|G|}\det(I-tD_G L_G).
$$
The determinant is positive by continuity from $t=0$ and invertibility
throughout the interval. Its uniform mean is one since every
nonconstant term of the expansion uses a nonempty set of distinct
signs. Assemble $D$ and define the block diagonal matrices
$$
 F=(D-tL)^{-1},\qquad B=FD=I+tFL,\qquad Q=I-t^2L^\top L .
$$
Differentiating the uniform mean of the determinant in the entries
of $L_G$ gives $\mathbb E F_G=0$. Indeed in direction $Z$ the
derivative is the determinant times $-t\operatorname{tr}(F_G Z)$.
In particular $\mathbb E B=I$. Also
$$
       F^\top Q F=DF+F^\top D-I,\qquad
       \mathbb E F^\top Q F=I
$$
by $DF=I+tLF$. We have $\gamma I\preceq Q\preceq I$ and
$\|F\|=\|B\|\le 1/\gamma$. The better bound $\|B\|\le r$ will be
used only for the final standard-basis variances.

## Expanding across distinct blocks

Write $\|T\|_*=(\mathbb E\|T\|_F^2/d)^{1/2}$, and put
$\|T\|_Q=\|Q^{1/2}T\|_*$. The full inverse is
$$
        Z=(I-tDU)^{-1}=(I-tFV)^{-1}B .
$$
We approximate it by a finite expansion. No convergence of the
geometric series in $tFV$ is assumed.

Start separately with $T_0=I$ and $T_0=tFL$, since their sum is $B$.
We will also use the same estimates starting with $T_0=F$.
In every subsequent multiplication on the left by $tFV$ keep only
products that use a new block of $F$. Call the result $T_{k+1}$,
and write $E_k=tFV T_k-T_{k+1}$ for the discarded terms.
Here $k$ counts the factors $V$. Group $T_k=\sum_S T_{k,S}$ by
the set of blocks of $F$ already used. The sets have size $k$ for
the start $I$, and $k+1$ for the other starts. For example the
initial term $F$ splits into its individual blocks, each with a
singleton set.

Each group depends only on those blocks and is linear and centered
in each of their random matrices with the others fixed. Distinct
sets are therefore orthogonal in mean square, also after any
deterministic left or right multiplication. Except for the start
$I$, the rows of a group are supported on the union of $S$.
For starts $F$ and $tFL$ the columns are supported there too.
Write $P_S$ for projection onto this union.

For an output block $G$ the retained terms use $S$ avoiding $G$.
Average first over $F_G$, using $\mathbb E F_G^\top Q_G F_G=I$,
then use orthogonality of the different $S$. This gives
$$
 \begin{aligned}
  \|T_{k+1}\|_Q^2
   &=\frac{t^2}{d}\sum_S \mathbb E\|(I-P_S)VT_{k,S}\|_F^2\\
   &\le t^2\|VT_k\|_*^2
   \le t^2\left(1+\frac{2(k+1)m\alpha}{\gamma}\right)\|T_k\|_Q^2 .
 \end{aligned}
$$
For the last inequality use
$V^\top V=I-L^\top L-L^\top V-V^\top L$ and
$I-L^\top L\preceq Q$. On each nonempty group the cross term
uses only $P_S V P_S$, of norm at most $(k+1)m\alpha$ by its
entries. For $T_0=I$ the cross term has zero trace since $V$
vanishes inside the blocks.

For the discarded terms, first bound the norm of the outer $F$
by $1/\gamma$ pointwise. Orthogonality over the sets then gives
$$
      \|E_k\|_*
       \le \frac{t}{\gamma}
           \left(\frac1d\sum_S\mathbb E\|P_S VT_{k,S}\|_F^2\right)^{1/2}
       \le \frac{(k+1)m\alpha}{\gamma}\|T_k\|_* .
$$
Set $q=\lceil 30\ln(d)/\gamma\rceil$. Through step $q$ the factor
in the squared norm recurrence is at most $1-\gamma$ eventually.
All three starts have $\|T_0\|_Q\le 1/\gamma$, so
$\|T_k\|_*\le\gamma^{-3/2}e^{-k\gamma/2}$ for $0\le k\le q$.
For each start,
$$
 (I-tFV)\sum_{k=0}^{q-1}T_k
          =T_0-T_q-\sum_{k=0}^{q-1}E_k .
$$
Since $\|(I-tFV)^{-1}\|\le 2/\gamma$ by the formula for $Z$,
the sum of the expansions starting from $I$ and $tFL$ differs
from $Z$ in $\|\cdot\|_*$ by at most
$(d^{-15}+\alpha)\operatorname{polylog}(d)$.

## Diagonals and the physical reply

For any orthonormal basis of flat vectors $b$, every group with
nonempty $S$ satisfies
$$
      |b^\top T_{k,S}b|^2
          \le \frac{(k+1)m}{d}\|T_{k,S}b\|^2 .
$$
Average over the basis and use orthogonality over $S$. Summing
the resulting root mean square bounds over the two expansions
shows that the diagonal of $Z$ in the basis of columns of $H$
differs from one by at most
$(d^{-1/2}+\alpha)\operatorname{polylog}(d)$ in root mean square
over the basis and the sign law.

In the standard basis the terms with no $V$ sum to $B$. With
start $tFL$ every later term has zero diagonal because the first
and last blocks of $F$ are distinct. With start $I$, the term
with $k\ge1$ factors of $V$ is the term with $k-1$ factors for
start $F$ multiplied by $tV$ on the right. Each such group $A_S$
before the final multiplication has column support in $S$, so
$$
               |e_i^\top A_S V e_i|^2
                   \le km\alpha^2\|e_i^\top A_S\|^2 .
$$
The same summation gives root mean square error at most
$(d^{-15}+\alpha)\operatorname{polylog}(d)$ from the diagonal of $B$.

Use the [covariance](whole.md#a-covariance-with-bounded-peaks)
$C=Z+Z^\top-I=(1-t^2)ZZ^\top$, of norm at most $2/\gamma$.
There is a sign choice where the sum of both mean squared diagonal
errors for $C$ is smaller than every fixed inverse log power, by
averaging. Here the targets are one in the $H$ basis and the
diagonal of $B+B^\top-I$ in the standard basis, the latter bounded
above by $2r$. Thus $\operatorname{tr}C=(1+o(1))d$. Among both
lists together only $o(\gamma d)$ variances exceed their respective
upper bounds $1.05$ and $2r+0.05$.

As in the covariance proof, project off the span of $C^{1/2}b$
for all exceptional vectors $b$, obtaining covariance
$X=C^{1/2}P C^{1/2}$ with trace loss $o(d)$. The bound
$(I-DU)X(I-DU)^\top\preceq 4\gamma I$ persists. A centered
Gaussian $y$ of covariance $X$ therefore admits all of
$$
 \|y\|^2\ge0.9d,\qquad \|H^\top y\|_\infty\le1.6\sqrt\lambda,\qquad
 \|y\|_\infty\le3\sqrt{r\lambda},\qquad
 \|(I-DU)y\|_\infty\le\tau/4 .
$$
Indeed the same variance and tail bounds apply, with
$9r/(4r+0.1)>1$ for the standard basis. With
$v=(10a/9)H^\top y$ the two test peaks are
$O(a\sqrt{r\lambda})=o(1)$. The [packet length, input and
residual boxes and common flag rule](whole.md#from-the-draw-to-all-physical-bits)
apply unchanged.

## Example and boundary

Take $H$ normalized Walsh and $K=H\operatorname{diag}(s)$, where
the column signs independently have mean $1/2$. Each diagonal of
$U$ equals the sample mean. Each off-diagonal entry has mean zero
by row orthogonality. The bounded sign tail bound and a union
bound over $d^2$ entries give simultaneous deviations
$O(\sqrt{\ln d/d})$ with probability tending to one. Singleton
blocks and $r=3$ suffice, although the [short-cycle test](cycles.md)
sees a large loop at every vertex. In this family one could also
use a vector supported on the unchanged columns.

At order four with one column negated each singleton has $L_G=1/2$.
For instance at $t=1/2$ the positive sign has probability $3/8$
and $F_G$ takes values $4/3$ and $-4/5$, of mean zero. Under fair
signs its mean would be $4/15$. As $L_G$ approaches one the
positive-sign variance target $(1+tL_G)/(1-tL_G)$ can grow large.
This explains the restriction on the blocks. The argument does
not establish a common word for arbitrary pairs.
