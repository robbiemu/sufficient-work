# A linear comparison can leave a large product of sign choices

Let $A$ be any known sign Hadamard of dyadic order $d$. The supplied
table is $A\operatorname{diag}(\sigma)$ for unknown column signs
$\sigma$. For the single input $\mathbf1$ the [HS criterion](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
requires a mask $s$ with
$$
 \|A\operatorname{diag}(s)\sigma\|_\infty\le B,
 \qquad B=\sqrt{2d\ln(4d)} .
$$
The algorithm is deterministic. Its only observations are bits,
each comparing a real linear form of $\sigma$ with a threshold. It
can choose every coefficient, threshold and tie convention using
all earlier replies. Computation between queries is free.

**At least $\Omega(d/\ln d)$ comparisons are necessary.** This also
holds for comparing the magnitude or square of a real linear form,
even with arbitrary precision. Reading the $d$ individual signs is
an upper bound in this model. This restricted family already permits
near-linear raw access, so the bound gives no obstruction to unrestricted HS.

## A product inside one transcript

Fix $b$ disjoint blocks of $n$ signs each, with $bn\le d$. Set any
remaining signs to $+1$. We can even allow queries of the form
$$
             \sum_{j=1}^b f_j(\sigma_j)\ge a
$$
where $\sigma_j$ denotes the whole $j$th block and each local score
$f_j$ is arbitrary. A strict comparison also works.

Start with every local cube $X_j=\{\pm1\}^n$. At a query take a
median $m_j$ of $f_j$ over the **current** $X_j$, counting each word
once. If $\sum_j m_j$ passes the comparison, keep only the words
with $f_j\ge m_j$ in every block. Otherwise keep the words with
$f_j\le m_j$ in every block. At least half of each set remains.
Every combination gives the chosen reply, including when the sum
of medians equals the threshold, because the same tie convention
decides the median comparison. This preserves all previous replies.
Consequently a tree of depth $q$ has a leaf containing a product
$\prod_j X_j$ with
$$
                L_j=\log_2(2^n/|X_j|)\le q
$$
in every block. Fix the output $s$ of this leaf.

For example, on two blocks of two signs take each score to be its
block sum. Both medians are zero. With cutoff zero and equality
accepted, the three words $++,+-,-+$ in each block give nine
combinations that pass. With equality rejected the three words
$--,+-,-+$ in each block give nine combinations that fail.

## Width of a large part of a cube

Let $R$ be a uniform row of $A\operatorname{diag}(s)$ and $R_j$ its
restriction to block $j$. For every fixed $z\in\mathbb R^n$ column
orthogonality gives
$$
         \mathbb E|\langle R_j,z\rangle|
         \le(\mathbb E\langle R_j,z\rangle^2)^{1/2}=\|z\|_2 .
$$
For a nonempty $X\subseteq\{\pm1\}^n$ of loss
$L=\log_2(2^n/|X|)$, write $w_X(r)$ for the maximum of
$\langle r,x\rangle$ over $X$ minus its minimum. We claim
$$
       \mathbb E\, w_X(R_j)
       \ge \sqrt{2n/3}-4(nL\ln 2/2)^{1/4}.                    \tag{1}
$$

Couple a uniform cube word $U$ to a uniform word $x$ of $X$.
Given the prefix of $x$, let $p_i$ be the conditional probability
that its next sign is positive. At step $i$ draw a fresh uniform
number in $[0,1]$ and compare it with $1/2$ and $p_i$ to generate
$U_i$ and $x_i$. Thus the expected number of disagreements is
$\sum_i\mathbb E|p_i-1/2|$. With natural logarithms,
$$
 \sum_i\mathbb E\big[p_i\ln(2p_i)+(1-p_i)\ln(2(1-p_i))\big]
      = L\ln 2 .
$$
Indeed along any realized word the product of conditional
probabilities is $1/|X|$. The bracket is at least $2(p_i-1/2)^2$
by its second derivative $1/[p_i(1-p_i)]\ge4$, with endpoints by
continuity. Cauchy–Schwarz bounds the expected number of disagreements
by $\sqrt{nL\ln 2/2}$. Hence
$\mathbb E\|U-x\|_2\le 2(nL\ln 2/2)^{1/4}$.

Take an independent copy $(V,y)$ and choose the row independently.
Conditional on the row, $Z=\langle R_j,U-V\rangle$ is a sum of $2n$
independent fair signs. Its second moment is $2n$ and its fourth
moment is $2n+6\binom{2n}2\le12n^2$. By Hölder,
$\mathbb E|Z|\ge(\mathbb E Z^2)^{3/2}/(\mathbb E Z^4)^{1/2}
\ge\sqrt{2n/3}$. Now $w_X(R_j)\ge|\langle R_j,x-y\rangle|$.
Subtract the two coupling errors using column orthogonality to
obtain (1).

## One row defeats the output

Set $t=bn$ and let $\bar L=b^{-1}\sum_j L_j$. The range of a row
response on a product has width exactly $\sum_j w_{X_j}(R_j)$.
The fixed signs outside the blocks contribute a constant. By (1)
and concavity the average width over rows is at least
$$
       \sqrt{bt}\left(\sqrt{2/3}-
                 4(\bar L\ln 2/(2n))^{1/4}\right).
$$
For $\bar L\le n/4096$ the parenthesis exceeds $1/3$. If
$bt\ge128d\ln(4d)$ the average then exceeds $2B$. Some row has
two attainable responses more than $2B$ apart, so at least one
violates the peak bound. It is legal to choose all block maxima
or all block minima for that row because every combination follows
the same transcript.

For the linear lower bound take $t=d$ and $b$ the least power of
two at least $128\ln(4d)$. For sufficiently large dyadic $d$ this
divides $d$. Thus $q>n/4096=\Omega(d/\ln d)$. A comparison of
$|u|$ or $u^2$ with a public cutoff is a function of at most two
linear comparisons when $u$ is affine linear. This proves the same
order of lower bound for those observations.

## Which quadratic comparisons does this cover?

All query choices below may depend on earlier replies.

* **Combining comparisons.** A query that is any Boolean function
  of at most $r$ permitted linear comparisons requires at most $r$
  median steps. Thus $q>n/(4096r)$. This covers comparing two
  affine scores and also comparing their magnitudes or squares,
  since $u^2-v^2=(u-v)(u+v)$. Test each factor for strict positivity
  and strict negativity to include ties. A query that depends on
  only $r$ individual signs can instead fix those signs by keeping
  a more frequent value each time. Its total loss over the blocks
  is at most $r$, giving $q>d/(4096r)$ if every query has this form.
* **A fixed interaction graph.** Suppose every off-diagonal monomial
  in every permitted quadratic is an edge of a fixed graph with an
  independent set of size $a$. Fix the signs outside $t$ vertices
  of that set, with $t$ the largest power of two at most $a$. Every
  comparison becomes linear. Take the least power of two
  $b\ge128d\ln(4d)/t$. Whenever $t^2\ge128d\ln(4d)$ we have $b\le t$
  and obtain $q>t/(4096b)=\Omega(a^2/(d\ln d))$. For maximum degree
  $\Delta$ a greedy independent set has size at least $d/(\Delta+1)$,
  since each choice removes at most $\Delta+1$ vertices.
* **Changing interactions.** Use $t=d$ and the linear proof's
  partition. If at most $h$ coordinates meet all the cross-block
  quadratic terms of the current query, fix those signs first, each
  time keeping a more frequent value on its current block. This costs
  at most $h$ bits of total loss. Every remaining term lies inside a
  block or is constant. The median step costs at most $b$ further
  bits, so $q>d/(4096(b+h))$. The covering coordinates can change
  at every query.
* **Bounded integer projections.** A query can use any function
  of $r$ linear forms with integer coefficients of magnitude at most
  $K$, including a quadratic comparison of those forms. In each
  block keep a most frequent vector of the $r$ local sums. This costs
  at most $r\log_2(2nK+1)$ bits per block. Thus for $r,K\ge1$ and
  the linear proof's partition we need
  $q>n/(4096r\log_2(2nK+1))$. This includes some dense interactions
  even when the projections change adaptively.

An arbitrary real quadratic comparison can couple two whole blocks.
For example take the bit $1_{\{\langle x,y\rangle\ge0\}}$ with
$x,y\in\{\pm1\}^n$. At odd $n\ge3$ no monochromatic product has
both factors of size at least $2^{n-1}$. For a positive product a
fixed $x$ admits exactly half of the $y$'s, so all retained $x$'s
would have to admit the same half. Distinct $x,x'$ have different
halves. On their differing coordinates let $y$ agree with $x$,
and on the common coordinates balance matches and mismatches to
within one. If only one coordinate differs, the common count is
even and the balance is exact. Thus the two inner products have
opposite signs. Negating $y$ handles the negative product.
This defeats the one-bit median step for unrestricted quadratics.
Their adaptive query complexity remains open here.
