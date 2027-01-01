# A constant gap for a comparison of masks far from every copied row

For the [aligned dense pair](profile.md) consider making one common choice between two distributions of inner signs by comparing their expected weighted squared loads. Even under a promise that the **better choice beats the unrestricted mean by a fixed fraction and the wrong choice more than doubles it**, a fixed list of product queries followed by a quadratic comparison can be expensive. The two possible choices each retain a distribution of public Walsh signs. Every word under consideration differs from either orientation of every full inner row of $A$ on a constant fraction of each disagreement class.

The unknowns are $B$ independent raw sign Hadamards $Q_b$ of order $n$. Allow one fixed list of products in either orientation through arbitrary sign Hadamards of any orders affine in the entries of the $Q_b$ together. Each lift must be valid on the whole independent family. The query vectors can be arbitrary real vectors. Allow fixed direct probes too. The decision bit is a single threshold of an arbitrary polynomial of degree at most two in all the answers, with a fixed tie rule. Products cost their order, direct probes cost one. The unknown inputs occur only in the queried tables. Public data and computation of the fixed coefficients can be arbitrary.

**Result.** For $n=16h^5$ and all large dyadic $h$, the comparison below requires charge $\Omega(Bn\sqrt h)$. At inner width $t=2n$ and the scale $B\asymp t\log^6 t$ this is $\widetilde\Omega(d^{1+1/20})$, where $d=Bt$. Correctness is needed only under the stated promise, even just when every $Q_b$ is obtained by signing the rows and columns of a public Walsh matrix. This is a lower bound on a way of using products, including joint quadratic comparisons across blocks. It is not a scalar-probe bound for arbitrary algorithms.

## The comparison

Write $h=2^p$ and let $P$ be raw Walsh of order $n$, $P[x,j]=\chi_j(x)$ with binary indices and addition $+$. Choose $h$ frequencies $H$ in the first $3p$ bits, with all unordered pair sums of distinct elements different. Greedily avoid the previously chosen points and all sums of three distinct previous points. Fewer than $h^3$ points are forbidden at each choice. Let $g$ be the next unit bit. Choose a public sign $r$ depending only on the remaining $2p+3$ bits, with
$$
            \mathbb E r=\theta=2\sqrt{h/n}=1/(2h^2),\qquad
            |\mathbb E r\chi_j|\le1/2\quad\text{for all }j .
$$
Indeed use $(-1)^{x_1x_2}$ on two of the remaining bits times a sign of mean $h^{-2}$ on the others. The first factor has every Fourier coefficient of modulus $1/2$, and the dyadic mean of the second is available at these sizes.

In a block suppress $b$. The raw inner table and relative sign action on inputs are
$$
 A=\begin{pmatrix}R&Q^\top\\R&-Q^\top\end{pmatrix},\qquad
 R=P^\top\operatorname{diag}(r),\qquad D=\operatorname{diag}(\chi_g,\chi_g).
$$
Orthogonality is immediate from the two halves. The two flat inputs disagree on exactly half the sites. Define the weighted squared cost using the two responses $Az/(2n)$ and $ADz/(2n)$. Give each position of each response the positive weight $\zeta=h/(100n)$. Add one to the weights on top-half rows $H$ in the first response and $H+g$ in the second. The mean for a uniformly random unrestricted signing is
$$
                        \mu=2\zeta+h/n .
$$
Indeed each response has squared norm one and every squared coordinate has expectation $1/(2n)$.

Choose one common $\epsilon\in\{\pm1\}$. In each block draw $j$ uniformly in $H$ and take
$$
                      z=(P[:,j],\epsilon P[:,j]).
$$
We compare expectations only. On each disagreement class and the first column half, the absolute correlation of this word with any inner row is at most $1/2$, normalized on those sites. Fixing the bit of $g$ leaves the Walsh spectrum bound on $r$ unchanged. Thus the distance from any signed row on each class is at least $n/8$ among its $n$ positions.

Let $F_\epsilon$ denote the expected cost averaged over the blocks for this choice. Promise that one choice has $F_\epsilon\le0.9\mu$ and the other has $F_{-\epsilon}>2\mu$. Return a choice costing at most $2\mu$. The promise would also permit the ordinary requirement of keeping the mean from increasing.

## Test inputs with controlled Fourier coefficients

Take $Q=\operatorname{diag}(a)P\operatorname{diag}(b)$ for sign vectors. Use the same signs $b_i=b_{i+g}=v_i$ for $i\in H$, leaving the others free. Write $\widehat a_k=n^{-1}\sum_x a_x\chi_k(x)$ and $U_{ij}=\widehat a_{i+j}$ for $i,j\in H$. On each of the two measured sets, the public part has restricted matrix $\theta I$ in units of $n$, since the nonzero differences in $H$ use only the first bits. The private part has restricted matrix $\operatorname{diag}(v)U$ in the same units. Hence the single-block mean is
$$
                f_\epsilon=2\zeta+
        \frac1{2h}\|\theta I+\epsilon\operatorname{diag}(v)U\|_F^2 .       \tag{1}
$$
Negating the whole $Q$ interchanges the two costs. We call a test positive when $v$ has at most $\delta h$ negatives for $\delta=1/1024$ and
$$
             \|\theta I-\operatorname{diag}(v)U\|_F
                      \le 1.3h/\sqrt n .                               \tag{2}
$$
Then $f_-<0.85\mu$, $3.5\mu<f_+<15\mu$, by the triangle and reverse triangle inequalities since $2\theta\sqrt h=4h/\sqrt n$.

Let $K$ be the distinct nonzero pair sums in $H$, $E$ the span of the Walsh characters of $K\cup\{0\}$. Choose any real $q$ on $K$ with $\|q\|_2\le\sqrt h/32$, any $u\perp E$ with $\|u\|_\infty\le1/4$, and set
$$
                m=\theta\left(\mathbf1+\sum_{k\in K}q_k\chi_k\right)+u .   \tag{3}
$$
This has $\|m\|_\infty\le1/2$ eventually by Cauchy and $|K|<h^2$. For independent signs $a_x$ of means $m_x$, (2) holds with probability $1-o(1)$ **uniformly** in all these choices and the permitted $v$.

Indeed the squared Frobenius distance in (2) with $U$ replaced by its mean is at most
$$
           \theta^2(4\delta h+2\|q\|_2^2)\le(24/1024)h^2/n .
$$
The noise has squared norm $Z=\sum_k w_k\widehat{(a-m)}_k^2$ with $w_0=h$, $w_k=2$ on $K$ and zero otherwise. Its expectation is at most $h^2/n$. Its variance is $O(h^2/n^2)$. Indeed the quadratic matrix on the independent centered variables $a-m$ is $P\operatorname{diag}(w)P^\top/n^2$, of squared Frobenius norm $(h^2+4|K|)/n^2$. The diagonal and unordered off-diagonal terms are pairwise uncorrelated by centering and independence, and each variable has absolute value at most two. Thus $Z\le1.25h^2/n$ with probability tending to one. Adding square roots proves (2).

## A successful comparison forces many good linear functionals

Take the odd part of the decision polynomial under negating all the $Q_b$. Choose its sign so the resulting linear readout is strictly positive when the minus orientation is required and the opposite input requires the plus orientation. A fixed tie rule ensures strict positivity. If $R_*$ is the charge, the affine product Gram argument below gives matrices $L_b$ with readout $\sum_b\langle L_b,Q_b\rangle_F$ and budgets $R_b$ satisfying
$$
       \sum_b R_b\le R_*,\qquad
   L_b=\text{matrix of rank at most }6R_b/n
                  +\text{matrix on at most }7R_b\text{ entries}.          \tag{4}
$$
The proof uses the validity of each lift over all independent raw Hadamards, irrespective of the correctness promise on the comparison.

Call a block good when $\langle L_b,Q_b\rangle_F>0$ on every positive test. If at most $B/1024$ are good, take the negative of a positive test there, and a failed positive test everywhere else. Tests exist by (3). The minus cost averages at most $(0.85+15/1024)\mu<0.9\mu$ and the plus cost exceeds $3.5(1-1/1024)\mu>2\mu$. The globally negated tuple interchanges the costs. Yet the linear readout is nonpositive, impossible. So more than $B/1024$ blocks are good.

## What the tests require in a good block

Suppress the block index. On the $h$ selected columns form
$$
   N[:,j]=L[:,j]+\chi_g\odot L[:,j+g],\qquad
   V[:,j]=P[:,j]\odot N[:,j]\quad(j\in H).
$$
By (4), $N$ is the sum of a rank-at-most-$12R_b/n$ matrix and a matrix supported on at most $7R_b$ entries. Averaging the free signs of $b$ on the remaining columns shows
$$
                           a^\top Vv>0
$$
for every positive test. Consequently
$$
                           m^\top Vv>0                                \tag{5}
$$
for every (3) and every allowed $v$. To justify strictness, write $y=Vv$, which cannot vanish because there are positive tests. For $X=(a-m)^\top y$, independence and centering give $\mathbb E X^2\ge3\|y\|^2/4$ and $\mathbb E X^4\le C\|y\|^4$ by expanding the fourth power. Thus $\mathbb E|X|\ge (\mathbb E X^2)^{3/2}/(\mathbb E X^4)^{1/2}\gtrsim\|y\|$. Its negative part has half this expectation. Cauchy gives $\Pr(X<0)\gtrsim1$, which intersects (2). If $m^\top y\le0$ this contradicts positivity.

Write $d_j=\widehat{V[:,j]}_0$ and $D_0=\sum_j d_j$. We use (5) three ways. All implicit constants below are absolute.

1. For all allowed $v$, $d^\top v>0$, hence $D_0>0$ and any $\delta h$ or fewer positions have sum of their $d_j$ strictly less than $D_0/2$. Partitioning the positive positions into sets of size at most $\delta h$ shows $\|d\|_1=O(D_0)$.
2. Use $u=0$ and minimize over $q$ in (3). Then
$$
             \|\widehat{(Vv)}_K\|_2\le32\, d^\top v/\sqrt h
                                           =O(D_0/\sqrt h).
$$
Choose $v$ uniformly with exactly $\delta h$ negatives. Its second moment is bounded below by $c I$ for an absolute $c>0$, since the eigenvalue on constants is $(1-2\delta)^2 h$ and on the complement is $4\delta(1-\delta)h/(h-1)$. Squaring and averaging gives
$$
                \sum_{j\in H}\|\widehat{V[:,j]}_K\|_2^2=O(D_0^2/h).
                                                                    \tag{6}
$$
3. Set $q=0$ and vary $u$. By finite-dimensional norm duality,
$$
              \operatorname{dist}_1(Vv,E)\le4n\theta\,d^\top v
                                                     =O(n\theta D_0).
$$
Indeed distance to a linear subspace in $\ell_1$ is the supremum of the pairing over its annihilator in the $\ell_\infty$ unit ball. This follows also by the dual linear program for minimizing absolute deviations. Take $v$ all positive and then with just coordinate $j$ flipped. Subtracting gives $G_j\in E$ for each $j$ with
$$
                          \|V[:,j]-G_j\|_1=O(n\theta D_0).           \tag{7}
$$
Every normalized Fourier coefficient therefore changes by $O(\theta D_0)$.

## Why the rank and sparse entries do not suffice

Fix the decomposition of $N$ above into $U_0+S$. For some large absolute constant $A_0$, at least $c_0h$ columns simultaneously satisfy
$$
 d_j\ge D_0/(4h),\qquad
 \|G_j\|_2\le A_0\sqrt n D_0/h,\qquad
 |\operatorname{supp} S[:,j]|\le A_0 R_b/h .                          \tag{8}
$$
To see this, discard columns where $|d_j|$ or $\|\widehat{V[:,j]}_K\|_2$ exceeds $A D_0/h$, or the sparse count exceeds $A R_b/h$. By step 1, (6) and the support bound, at most $\delta h$ are discarded for a large constant $A$. On the rest, (7), Parseval and $\sqrt{|K|+1}\,\theta=O(h^{-1})$ give the norm bound for a larger $A_0$. The remaining sum of $d_j$ exceeds $D_0/2$. Since every remaining value is at most $A D_0/h$, at least $h/(4A)$ of them reach $D_0/(4h)$.

Suppose $R_b\le c_* n\sqrt h$ with a small enough absolute $c_*>0$. Choose $\ell=\lfloor\sqrt h\rfloor$ columns satisfying (8). Delete rows meeting any nonzero sparse entry there, and rows where $|V[x,j]-G_j[x]|>D_0/(32h)$ on any selected column. The first deletions cost at most $A_0 c_* n$ rows, the second $O(\ell n h\theta)=o(n)$ by (7). Thus by choosing $c_*$ small the deleted fraction is at most $1/(1024 A_0^2)$ for large $h$.

On the retained rectangle the columns of $U_0$ have norm at most $(A_0+1)\sqrt n D_0/h$ since $N=U_0$ there. Their respective inner products against the restricted public $P[:,j]$ are at least $nD_0/(8h)$. Indeed $\sum_x G_j[x]\ge nD_0/(4h)-O(n\theta D_0)$ by (7) and (8). The deleted part of this sum has magnitude at most $nD_0/(32h)$ by Cauchy and (8), and the error on the retained part costs at most another $nD_0/(32h)$.

Use Frobenius inner product on this rectangle. With $k$ the rank of $U_0$ restricted there,
$$
         \frac{\ell nD_0}{8h}\le\langle P,U_0\rangle_F
           \le \sqrt{nk}\,\|U_0\|_F
           \le (A_0+1)\sqrt{nk}\sqrt{n\ell}\,D_0/h .
$$
The middle bound follows by projecting $P$ onto the column space of $U_0$, since any submatrix of $P$ has operator norm at most $\sqrt n$. Thus $k\ge\ell/(64(A_0+1)^2)$, contradicting $k\le12R_b/n$ for sufficiently small $c_*$. Every good block therefore costs $\Omega(n\sqrt h)$. This proves the claim.

## What linear functionals can be read out

Use the [affine product Gram lemma](../hs-transcripts/affine-lift.md#a-gram-matrix-with-two-repeated-off-diagonal-patterns). For clarity the needed consequence is proved here. After transposing if necessary, write each product as
$$
                  c+\sum_b V_b\operatorname{vec}(Q_b),
$$
in row-major order. Its squared norm is constant. The ranges of the $V_b$ are orthogonal, so $\sum_b r_b\le D_*$ for $r_b=\operatorname{rank} V_b$. For one block the Gram has form
$$
                 G=V_b^\top V_b=S\otimes I+I\otimes T+E,              \tag{9}
$$
for symmetric zero-diagonal $S,T$ and diagonal $E$.

To verify these statements, independently sign the rows and columns of each $Q_b$ and compare nonconstant sign characters in the squared norm. Distinct-block pairs give the range orthogonality. A same-block pair with two distinct row and two distinct column labels can contribute only with the other diagonal of that rectangle. Permuting columns realizes both relative signs of the two terms by row balance, so each coefficient vanishes. For two distinct row labels with the column label shared, the inner products indexed by this shared column are orthogonal to every balanced sign vector by column permutations. They must be constant across the columns. The transpose calculation gives the other factor of (9).

Let $k$ be the maximum rank of an off-diagonal minor $S[I,J]$ with $I,J$ disjoint. Then $kn\le r_b$ by (9), restricting the first tensor factor to those sets. Choose an invertible such minor of size $k$ and form
$$
             S[:,J]S[I,J]^{-1}S[I,:] .
$$
Use zero for $k=0$. This agrees with $S$ off the diagonal outside rows $J$ and columns $I$, by adjoining one row and column and using maximality. Restoring those rows and columns increases rank by at most $2k$. We have found a completion $S'$ matching $S$ off the diagonal with rank at most $3r_b/n$. Obtain $T'$ similarly. Thus $G-S'\otimes I-I\otimes T'$ is diagonal of rank at most $7r_b$.

Any linear functional of the answers has coefficient vector on $Q_b$ in $\operatorname{range}(V_b^\top)=\operatorname{range}(G)$ for this product. By (9) and its completion, unvectorizing gives a matrix of rank at most $6r_b/n$ plus a matrix with at most $7r_b$ nonzeros. Add over the list and count each direct probe as one sparse term. Consequently there are numbers $R_b\ge0$ summing to at most the charge, such that every linear readout has coefficient matrices of the form
$$
                  L_b=U_b+F_b,\qquad
         \operatorname{rank} U_b\le6R_b/n,\qquad
         |\operatorname{supp} F_b|\le 7R_b .                          \tag{10}
$$

## A randomized comparison within this model

For any actual private tables there is a short randomized test in the same product and readout model. The promise of a gap is enough. Let $M_{b,\epsilon}$ have $h$ columns, each the two full responses from the word with the respective $j\in H$, stacked after multiplying each coordinate by the square root of its public weight. Then
$$
                     F_\epsilon=(Bh)^{-1}\sum_b\|M_{b,\epsilon}\|_F^2 .
$$
For each repetition draw independent uniform signs $\xi_b$ of length $h$. Estimate the cost by $(Bh)^{-1}\sum_b\|M_{b,\epsilon}\xi_b\|^2$ for both choices. The estimate is unbiased. For a single matrix $M$ the centered expression before normalization is
$$
         \|M\xi\|^2-\|M\|_F^2=2\sum_{i<j}(M^\top M)_{ij}\xi_i\xi_j .
$$
Its variance is at most $2\|M^\top M\|_F^2\le2\|M\|_F^4$. Thus the variance for either cost is at most twice its mean squared. The average of 256 independent repetitions has relative error at most $1/4$ on both costs with probability at least $3/4$ by Chebyshev and a union bound. On this event the smaller estimate is correct because $1.25\cdot0.9<0.75\cdot2$. The readout is one quadratic threshold.

The products in one repetition use the two signed Walsh combinations $P[:,H]\xi_b$ and $P[:,H+g]\xi_b$ as query vectors for $Q_b^\top$. Their entries are integers of magnitude at most $h$. Compute the public and queried combinations by ordinary Walsh transforms and linearity. Thus $O(Bn)$ product charge suffices at the stated success probability. Ordinary row sums on column-signed copies of the transposed tables simulate each product in $O(\log n)$ calls by binary splitting and differences. The remaining work is $\widetilde O(Bn)$. This randomized comparison does not choose a final deterministic HS mask.

## A boundary and what remains open

For example set $a=r$ and $v$ all positive. Then $U=\theta I$, so (1) gives $f_-=2\zeta$ and $f_+=2\zeta+8h/n$. Negating $Q$ reverses these. The masks remain far from every copied row on both disagreement classes.

Run `python3 -B artifacts/hs-pair/comparison.py` to check the formulas for both orientations on small signed Walsh inputs. At $h=2,4$ the endpoint ratios are $1/51$ and $401/51$. A separate eight-coordinate example checks the noise expectation and variance by enumerating all sign choices. These finite examples do not test the asymptotic charge.

On the signed Walsh orbit alone, one physical row and column of $Q$ determine it. A nonlinear procedure can therefore decide this comparison on that orbit by reconstruction. The hard tests above do not force superlinear scalar reads. The lower bound requires the single quadratic threshold and a fixed list of products of lifts valid on the full independent domain. A selector could choose other distributions, adapt its probes, evaluate nonlinear functions of its answers or avoid this comparison altogether. This leaves unrestricted dense selection and HS open.
