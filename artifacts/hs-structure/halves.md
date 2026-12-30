# Directions from the two supplied halves

Let $A$ be a raw sign Hadamard of any even order $d=2k$, with $H=A/\sqrt d$.
Let $J$ be $k$ input positions and $R$ be $k$ output positions.
Write $P_S$ for the diagonal indicator of a set, $D=I-2P_R$ and
$C=H^\top D H$. Thus $C^2=I$ and every diagonal entry of $C$ is zero.
Use zero padding off $J$. We seek
$$
 \|v\|_\infty\le1,\qquad \sqrt2\|Hv\|_\infty\le1,\qquad
 \|v\|^2\ge k/\mathrm{polylog}(2d),\qquad
 v^\top C v\ge-2\nu\|v\|^2.                                      \tag{1}
$$
Here $0<\nu\le1$ is inverse polylogarithmic. For a unit flat input on $J$
and uniform weights on $R$, the tests in the [motion request](../hs-transcripts/motion.md#paying-for-a-list)
are $\sqrt2 H_{p,J}$, and $kQ=2H_{R,J}^\top H_{R,J}-I=-C_{J,J}$.
This explains the $\sqrt2$ in (1).

**Result.** For every fixed $H$ and any fixed $J$, one deterministic rule
gives (1) for all but a $d^{-h}$ fraction of the halves $R$, for any
fixed $h\ge1$ at sufficiently large $d$. The same rule has this bound
for every fixed $H,R$ as $J$ varies. It uses at most two bounded forward
products and $O(d)$ other work. On success it puts $\Omega_h(d/\log d)$
inputs exactly on faces. An additional six products give a separate
test for individual instances. We exhibit a family where it works with
large absolute row sums of $HP_JH^\top$ and many singular values of
$H_{R,J}$ away from both zero and one.

## Two attempts with sparse signs

Number positions from zero. Put
$$
 L=\lceil\ln(2d)\rceil,\qquad
 m=\left\lfloor d/(8(h+4)L)\right\rfloor .
$$
Use sufficiently large orders so $1\le m\le k/2$. For the particular
$\nu$ in the motion request, $m\ge\lfloor k\nu/4\rfloor$ at large orders.
Both attempts use just $m$ nonzeros, each of magnitude one.

1. Pair the outputs consecutively. At the $i$th position of $J$ in
   increasing order, for $0\le i<m$, use $v_j=D_{2i,2i}D_{2i+1,2i+1}$.
2. Pair inputs $i$ and $i+k$ for $0\le i<k$. Take the first $m$ positions
   of $J$ in the half containing more positions of $J$, preferring the first
   half on ties. At a chosen $j$ use $v_j=2\,1_{\{\pi(j)\in J\}}-1$,
   where $\pi(j)$ is its partner in the other half.

Check each candidate using $b=Av$. Accept if
$$
                 2\max_p b_p^2\le d,\qquad b^\top D b\ge-\nu m d .
$$
These integer products and the scans to form and check the candidates
include all observations. There is no sampling by the algorithm.

### Varying the outputs

Fix $H,J$. In the proof alone draw all $D_{pp}$ as independent fair signs.
The first attempt uses independent fair signs on its support. The probability
of violating the peak is at most $2d\exp(-d/(4m))$ by the sign tail bound,
since every output has squared coefficient norm $m/d$.

Condition on **all** pair products $s_i=D_{2i,2i}D_{2i+1,2i+1}$, including
those unused by the candidate. This fixes $w=Hv$. The first sign in
each pair is still independently fair. Hence
$$
              w^\top D w=\sum_{i=0}^{k-1} D_{2i,2i}
                                  (w_{2i}^2+s_i w_{2i+1}^2).
$$
On the peak event the sum of squared coefficients is at most
$2\|w\|_\infty^2\|w\|^2\le m$. The probability of missing the score
there is at most $\exp(-\nu^2m/2)$.

### Varying the inputs

Fix $H,R$. First give each input independent membership probability $1/2$.
Consider each side of the input split separately. Expose membership on
that side only. If it has at least $m$ members, the second attempt for
this side has a fixed support with independent fair signs from the other
side. The same peak estimate applies.

For its score write $Q_0$ for the principal submatrix of $C$ on the
support and $z$ for the $m$ signs. For a uniform random subset $U$ of
the support independent of $z$,
$$
              z^\top Q_0z=4\,\mathbb E_U z_U^\top (Q_0)_{U,U^c}z_{U^c}.
$$
Each distinct ordered pair occurs with probability $1/4$ and the diagonal
vanishes. Apply Jensen to the exponential at parameter $t$. Given $U,z_U$,
the linear form on $z_{U^c}$ before multiplication by four has squared
coefficient norm at most $m$ because $\|Q_0\|_{\rm op}\le1$. Consequently
$\mathbb E_z\exp(tz^\top Q_0z)\le\exp(8t^2m)$, giving lower tail at
$-\nu m$ at most $\exp(-\nu^2m/32)$. Union bound over the two sides before
choosing the fuller one.

For either proof, conditioning on exactly $k$ members costs a factor at most
$d+1$ since the central binomial probability is maximal. The relevant
attempt thus fails on at most a fraction
$$
       (d+1)\big(4d\exp(-d/(4m))+2\exp(-\nu^2m/32)\big)\le d^{-h}
$$
at large orders. In particular the argument needs no independence of the
two attempts.

## Two columns with opposite scores

Partition $C$ into blocks $B=C_{J,J}$, $W=C_{J,J^c}$ and $B'=C_{J^c,J^c}$.
Take $j$ first in $J$ and $q$ first in $J^c$, or any other chosen pair.
Try
$$
 x=P_J C e_j,\qquad y=P_J C e_q,\qquad
 s(t)=t^\top C t+\nu\|t\|^2,\qquad
 M(t)=\max(\|t\|_\infty,\sqrt2\|Ht\|_\infty).
$$
If $s(x)+s(y)\ge\nu/2$, take $t$ with larger $s$. If also
$M(t)\le K/\sqrt d$ for a known polylogarithmic $K$, return $v=t/M(t)$.
Indeed $s(t)\ge\nu/4$ gives $\|t\|^2\ge\nu/8$, hence
$\|v\|^2\ge\nu d/(8K^2)$ and the stronger score with $\nu$ in place
of $2\nu$ in (1). This test alone need not certify many coordinates of
magnitude at least $1/2$. That count can also be checked directly.

For each source $i=j,q$ obtain $A e_i$, $c=A^\top D A e_i$ and
$b=A P_J c$. The arguments have integer magnitudes at most $d$.
Use $t=P_J c/d$ and $Ht=b/(d\sqrt d)$. Thus both columns cost four
forward and two transpose products with $O(d)$ other work.

The score test holds for **every** choice of the pair if $B$ has at
most two eigenvalues. In the nonzero case write them as $a,-b$ with
$a,b>0$ by trace zero. The spectrum of $B'$ is the negative of that
of $B$, including multiplicities. Indeed $B'W^\top=-W^\top B$ and
$WW^\top=I-B^2$, so $W^\top$ pairs the interior eigenvalues with
their negatives, with the reverse injection from $W$. The endpoint
multiplicities then follow from equal sizes and zero traces. Now
$B^2=(a-b)B+abI$ and the corresponding identity for $B'$ give
$$
 \|x\|^2=ab,\qquad \|y\|^2=1-ab,\qquad
 x^\top C x=(B^3)_{jj}=(a-b)ab,\qquad
 y^\top C y=(B'^3-B')_{qq}=-(a-b)ab .
$$
For the last equality use $W^\top B W=-(I-B'^2)B'$.
If $B=0$, $W$ is orthogonal and the sum of shifted scores is again $\nu$.
These identities do not imply the bound on $M$.

### An exact small check

Use normalized order-16 Walsh in binary dot-product order and take
$$
       J=\{0,1,2,3,4,6,8,9\},\qquad R=\{0,1,2,3,4,5,8,10\}.
$$
For illustration set $m=2$ independently of the asymptotic formula.
Both sparse rules give $e_0+e_1$. Its transform is $1/2$ on the even
positions and zero elsewhere. Five of those eight positions belong to $R$,
giving score $-1/2$. The two columns $j=0,q=5$ instead give
$$
 \begin{aligned}
  4x&=(0,-1,-1,0,-2,0,1,0,-2,1,0,0,0,0,0,0),\\
  4y&=(-1,-2,0,1,-1,0,0,0,1,0,0,0,0,0,0,0).
 \end{aligned}
$$
Their squared norms are $3/4,1/2$ and their scores are $1/8,-1/8$.
Here $M(x)=1/\sqrt2$, so $\sqrt2 x$ works with squared norm $3/2$.

### Large row sums and mixed singular values

Write $n=2^{2s}$ with $s$ positive and even. Take normalized Walsh
$H=W_2\otimes W_n$. On binary labels $(a,b)$ of $s$ bits each, use
$$
 q(a,b)=(-1)^{a^\top b},\qquad r(a,b)=(-1)^{a^\top K b},
$$
where here $K$ has binary diagonal blocks
$\left(\begin{smallmatrix}0&1\\1&1\end{smallmatrix}\right)$.
Use diagonal signs $D=(1,-1)\otimes q$ and $2P_J-I=(1,-1)\otimes r$.
Both halves are exact. The three signs $q,r,qr$ have Walsh transforms
of magnitude one everywhere, since $I,K,I+K$ are invertible and
summing over $a$ fixes $b$. In particular $\sum r=\sqrt n$.

Then $C$ exchanges the two first-bit classes, applying
$T=W_n^\top\operatorname{diag}(q)W_n$ between them. A column of $T$
is a translate of $q/\sqrt n$, thus a character times that vector up
to a sign. Each attempted column after restriction lies in just one
first-bit class. Its score is zero, and its nonzero entries number
$(n\pm\sqrt n)/2$ with magnitude $1/\sqrt n$. Its transform has peak
at most $1/\sqrt{2n}$, by writing the restriction as $(1\pm r)/2$
and using the transforms of $q,qr$. Thus scaling by $\sqrt n$ gives
that many tight input coordinates.

In this example $HP_JH^\top$ is half the identity plus half a first-bit
exchange with inner entries of magnitude $1/\sqrt n$. Its absolute row
sum is $(1+\sqrt n)/2$. Also
$$
            \operatorname{tr} B^2=(n-1)/2,\qquad
            \operatorname{tr} B^4=3(n-1)/8 .
$$
Indeed the off-diagonal block of $B$ restricts $T$ to $r=+1$ rows and
$r=-1$ columns. Write $n_\pm=(n\pm\sqrt n)/2$. Its row Gram has
diagonal $n_-/n$ and off-diagonal magnitudes $1/(2\sqrt n)$, since
the product of two distinct translates of $q$ is a nonconstant character
up to sign and $r$ has flat transform. Double its trace and its squared
Frobenius norm respectively to get the formulas. Thus the sum of
$\lambda^2(1-\lambda^2)$ over eigenvalues of $B$ is $(n-1)/8$.
A linear number have $\lambda^2(1-\lambda^2)\ge1/16$, so the corresponding
squared singular values $(1-\lambda)/2$ of $H_{R,J}$ stay away from
zero and one.

## A shared failure

For Walsh take $J,R$ both the first half. Both sparse rules give constant
signs on the first $m$ positions, so their peak is $m/\sqrt d$, unbounded
with the prescribed $m$. The matrix $C$ is minus the first-bit exchange.
Thus $x=0$ and $y$ is one signed coordinate, which cannot give the
required length within the cube. This is a failure of the rules on an
easy transform. For $k$ a power of four one may put the inner sign $q$
above on the first input half, giving peak $1/\sqrt2$ and score zero.

The slice counts leave worst-case pairs open. We check the quadratic
directly, without a bound on distance to a low spectral space. Neither
the product cost on raw supplied tables nor the later nonuniform
requests of the walk are settled here. In particular this does not
settle [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).
