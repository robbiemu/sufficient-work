# When a circulant beats every Walsh mask on a planted layer

At width 128 one shared sign mask gives squared relative error below
$0.000017$ on all 5,500 held-out scalar outputs. Every Walsh mask gives
error at least one on each of them. The bank is designed around the
circulant's correlations. This comparison changes the transform, so the
choice among masks for a fixed Hadamard in [H2](../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md)
remains open. The [benchmark plan](bench-plan.md) specifies the separate
cost test. The finite proof needs no asymptotic premise.

## A one-bit weight and a four-bit activation

Let $C$ be invertible with columns $v_i/\sqrt N$, $v_i\in\{\pm1\}^N$.
Apply $CD_s$ to the activation and $C^{-\top}D_s$ to the weight, with
the same diagonal sign mask $D_s$. This preserves the original dot
product before quantization. Use $w=e_0$, so the reference output is
$x_0$. Write $b=C^{-\top}e_0$. Quantize each weight coordinate to its
nearest value in $\{\pm1/\sqrt N\}$. Write $q$ for the result on $b$.
When $b$ has no zero entries, as in both finite comparisons, the
quantized weight for any mask is $s_0q$ and a global sign flip
preserves the prediction. If $b$ has zeros, fix $s_0=1$ and resolve
ties toward the positive level.

On the activation use one group with step $9/70$ times the absolute
maximum, round to nearest with ties to even, clip to $[-7,7]$ and
multiply back. Map zero to zero. This is the activation policy of the
[earlier planted bank](../h-geometry/bank.md). Here the useful triples
are selected by correlations with the **quantized inverse weight**.
Use coordinatewise products in
$$
 \lambda_i=q^\top v_i/\sqrt N,\qquad
 R_{ijk}=q^\top(v_i v_j v_k)/\sqrt N .
$$

For distinct nonzero $i,j,k$, take
$$
 x=-t e_0+(5e_i+5e_j+6\tau e_k)/16,\qquad
 0<|t|\le 9/280,\quad \tau\in\{\pm1\}.
$$
Set $A=s_i v_i$, $B=s_j v_j$, $D=\tau s_k v_k$. Suppose all four
patterns of these three signs up to common negation occur among the
coordinates. The raw peak $P=\sqrt N\|CD_s x\|_\infty$ lies between
$1-|t|$ and $1+|t|$. The raw magnitudes below omit the term $-ts_0v_0$.
The codes include it.

| $(A,B,D)$ | Raw magnitude | Code |
| --- | ---: | ---: |
| $(+,+,+)$ | $1$ | $7$ |
| $(+,+,-)$ | $1/4$ | $2$ |
| $(+,-,+)$ | $3/8$ | $3$ |
| $(-,+,+)$ | $3/8$ | $3$ |

Indeed for each magnitude $a$ the endpoints
$(a\pm9/280)/((9/70)(1\mp9/280))$ both round and clip to the listed
code. Opposite patterns negate the codes. Thus the integer code vector is
$(9A+9B+11D-ABD)/4$. Taking the actual quantized dot product gives
$$
 \widehat y=\frac{9P}{280}
 \left[s_0(9s_i\lambda_i+9s_j\lambda_j+11\tau s_k\lambda_k)
             -\tau s_0s_is_j s_k R_{ijk}\right]. \tag{1}
$$
Small linear terms let the cubic term decide the output.

## The width-128 calculation

Use $N=128$, $V=\sqrt N C$ and $v_i(u)=a_{(u-i)\bmod N}$. Set $a_u$
to $+1$ for a zero bit and $-1$ for a one bit of the following integer,
counting from the least significant bit at zero.

~~~text
0x4a3500296e72d94ccf9c364782abf20e
~~~

This word came from a search reducing squared periodic autocorrelations
with $a_{-u}=(-1)^u a_u$. Its properties can be checked directly.

* Solve $V^\top z=128 e_0$ over the rationals, for instance by
  fraction-free elimination followed by back substitution. Clear
  denominators to $z=p/d$, $d>0$. The integer checks are
  $V^\top p=128d e_0$ and
  $345d < 1000p_u a_u < 1733d$ for every $u$.
  Circular shifts of this identity supply all columns of a right
  inverse of $V^\top$. Thus $b=z/\sqrt{128}$ and $q=v_0/\sqrt{128}$.
* Exactly 87 nonzero indices have $v_0^\top v_i=0$. On all nonzero
  shifts the absolute inner product is at most 12. Among the 87 indices,
  enumerate $i<j<k$ with $v_0^\top(v_i v_j v_k)=16$. There are 5,587.
  Hence $\lambda_i=\lambda_j=\lambda_k=0$ and $R_{ijk}=1/8$.
* Scan those triples in lexicographic order, keeping a triple for
  calibration whenever its incidence vector increases the binary rank.
  There are 87 kept and 5,500 remaining. The remaining vectors also have
  rank 87. Including index zero in every incidence vector adds a column
  equal to the binary sum of all the others. Of the 5,500 remaining
  triples, exactly 65 have $i\mathbin{\mathrm{XOR}}j\mathbin{\mathrm{XOR}}k=0$.

Every pattern of $(v_0v_i,v_0v_j,v_0v_k)$ occurs. To see this, multiply
the three pattern indicators $(1\pm v_0v_\ell)/2$ and average.
The linear means vanish, each pair mean has absolute value at most
$12/128$, and the triple mean is $16/128$. The frequency is at least
$(1-3\cdot12/128-16/128)/8>0$. Thus **every** mask has peak $P=1+|t|$.
For instance, the first held-out triple $(1,8,125)$ has all three pair
means zero. The eight patterns occur 18 or 14 times each, according to
the sign of their product.

Set $t=9/2240$ for the whole bank and plant
$\tau=h_0 h_i h_j h_k$ for one hidden sign vector $h$. Equation (1)
gives the exact ratio
$$
 \frac{\widehat y}{x_0}=(1+t)\tau s_0s_i s_j s_k.
$$
The squared relative error is $t^2$ on agreement and $(2+t)^2>4$ on
disagreement. Read $\tau$ from the sign of the largest activation entry
in absolute value. With $s_0=1$, solve the 87 calibration equations
$s_i s_j s_k=\tau$ over binary exponents. They are consistent because
$s_i=h_0h_i$ is a solution. Their span determines every held-out
product. With this fixed split and no side information about $h$, all
87 bits are needed to guarantee agreement on the entire held-out set.
Its full rank gives $2^{87}$ possible label strings.

For a uniform random mask the 5,500 disagreement indicators are pairwise
independent fair bits, since two distinct nonzero binary incidence
vectors are independent over the binary field. The count has mean 2,750
and variance 1,375. Even with hindsight, the probability that any of
$L$ uniform draws has at most a fraction $p<1/2$ disagreements is at
most $L/(5500(1-2p)^2)$ by Chebyshev and a union bound. A fixed plain
mask can agree perfectly for some hidden vectors. The probability
bound concerns random draws and makes no timing claim.

## The Walsh reference and two limits

For normalized Sylvester–Walsh in binary index order the same policy
gives $q=v_0/\sqrt N$, all three linear terms zero and $R_{ijk}$ equal
to the indicator of XOR zero. Pairwise orthogonality ensures the four
patterns up to common sign, since $(v_i v_j,v_i v_k)$ is uniform.
On 5,435 held-out rows every Walsh mask therefore predicts zero. On
the other 65 the absolute prediction divided by $|x_0|$ is $8P$,
at least $8(1-t)$. Both cases exceed the 1% squared relative error
gate. The support selection strongly favors the chosen circulant.

* **Inconsistent labels.** The held-out triples $(1,39,93)$,
  $(1,17,105)$, $(1,39,105)$ and $(1,17,93)$ have incidence sum zero.
  Give their labels product $-1$. Every mask then fails on at least
  one. Any three are independent, so the minimum failed fraction on
  these four is exactly $1/4$.
* **Two entries.** The chosen circulant fails for every mask on
  $x=2e_0+68e_1$. Both raw magnitudes 70 and 66 occur since the
  two columns are independent. Each gives code magnitude seven at
  step nine. The reconstructed activation is
  $63s_1 v_1/\sqrt N$, whose quantized output is zero since
  $\lambda_1=0$. The reference is two. The same failure holds for
  Walsh, and for any invertible normalized sign matrix with the
  compensated weight kept at full precision.

## Conditional supply of large banks

Assume [Eriksson's Theorem 1, AIRR v1, pp. 1–2](https://airr.science/papers/ARR-2026-75WS8EBMVT80ZAJD/ARR-2026-75WS8EBMVT80ZAJD-v1.pdf).
For each sufficiently large odd $N$, sample the asserted polynomial on
the $N$th roots of unity. Its normalized moduli are the singular values
of the corresponding sign circulant $C$ by Fourier diagonalization.
They lie in $[1-\eta,1+\eta]$ with $\eta=o(1)$. The rest of the
argument needs only this singular value condition on a normalized
sign matrix.

Fix $s_0=1$. Since $Ce_0$ itself lies on the binary grid,
$$
 \|q-Ce_0\|_2 \le 2\|C^{-\top}e_0-Ce_0\|_2=o(1).
$$
The last estimate follows from the singular value decomposition.
Consequently $\|\lambda-e_0\|_2=o(1)$. With $c=10^{-4}$, the set
$G$ of nonzero $i$ with $|\lambda_i|\le c/\sqrt N$ omits $o(N)$
indices. All distinct column inner products after normalization are
$o(1)$ uniformly since $\|C^\top C-I\|=o(1)$. The four triple patterns
up to common negation therefore have frequencies $1/4+o(1)$.

For each $i\in G$, the matrix
$$
 (R_{ijk})_{j,k}=C^\top\operatorname{diag}(\sqrt N q v_i)C
$$
has singular values in $[(1-\eta)^2,(1+\eta)^2]$ because the middle
factor is a sign diagonal. Its rows have squared norm at least
$(1-\eta)^4$. Columns outside $G$ carry a total of $o(N)$ squared
mass, uniformly in $i$. Thus all but $o(N)$ rows have some $k\in G$
with $|R_{ijk}|\ge1/(2\sqrt N)$. Indeed any row missing this threshold
has mass at most $1/4$ on $G$, costing more than $1/2$ outside $G$ for
large $N$. For distinct $i,j\in G$ the chosen $k$ differs from both,
since $R_{iji}=\lambda_j$ and $R_{ijj}=\lambda_i$.

This supplies at least $(1-o(1))N^2/6$ unordered triples. Use all
qualifying triples and set **row-dependent** $t=9R_{ijk}/280$.
We have $|R_{ijk}|\le1$. In (1) the linear terms change the ratio
$\widehat y/x_0$ by at most $58Pc$. The squared relative error is
below $0.0015$ on agreement and above $3.84$ on disagreement, using
$|P-1|\le9/280$. As before, a basis of at most $N-1$ calibration
equations determines the rest for planted labels.

In fact the rank is $N-o(N)$. Assign each index in $G$ its vector of
values across a basis of the binary nullspace of the triple equations
on $G$. If the nullity is $r$, choose $r$ independent such vectors.
Their pair sums are distinct. All but $o(N^2)$ pairs of indices extend
to a qualifying triple, in which case the sum is an existing index
vector. Hence $\binom r2\le N+o(N^2)$ and $r=o(N)$.

The target magnitudes lie in $[9/(560\sqrt N),9/280]$ and depend on
the chosen matrix. This conditional construction gives no calibration
time bound, algorithm to find the asserted word, or conclusion about
unplanted data.
