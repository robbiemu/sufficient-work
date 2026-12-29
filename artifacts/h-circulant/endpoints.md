# The fixed-order peak can fail at the Fourier endpoints

The [two-endpoint construction](phase.md#put-two-endpoints-on-each-fourier-circle)
starts with an **unweighted sign word**, then selects one of two unit
multipliers at each nonreal frequency pair. Even endpoint signs satisfying
the constant discrepancy guarantee can defeat **every** input sign mask
on one vector. The size of the relative entry error at which this becomes
possible is sharp up to constant factors.

Write $D_s=\operatorname{diag}(s)$, $\lambda=\sqrt{2\ln(4md)}$ and
$\zeta_d=(\ln\ln d)/\ln d$.

* **Obstruction.** For every sufficiently large prime $d\equiv3\bmod4$
  there is a sign word $a$ with sampled radial error
  $\epsilon=(1+o(1))\zeta_d^2$ and a single input $x$ with
  $\lceil(\ln d)^2\rceil$ ones and all other entries zero. For every
  $\epsilon\le e\le2\epsilon$ there are endpoint signs of constant
  discrepancy giving a real orthogonal circulant $Q$ such that
  $$
    \max_j|\sqrt d\,Q_{j0}-a_j|=O(\zeta_d),\qquad
    \min_{s\in\{\pm1\}^d}\|QD_s x\|_\infty
        \ge (1+10\zeta_d)\lambda\|x\|_2/\sqrt d
        \quad (m=1).
  $$
* **Sufficient flatness.** Put $L_m=\ln(4md)$. For any fixed $c<1/4$
  and all sufficiently large $md$, every real $d\times d$ matrix $Q$
  with $\sqrt d\max_{pj}|Q_{pj}|\le1+c(\ln L_m)/L_m$ admits a shared
  mask meeting $\lambda\|x_i\|_2/\sqrt d$ on every vector of any given
  bank of size $m$.

These are existence results. The obstruction concerns some balanced
endpoint choices. It does not force the output of the specific
[deterministic balancing algorithm](balance.md), or rule out choosing
phases using the input. No sign word with a uniform bound on the full
circle or with Eriksson's reflection rule is assumed or produced here.
The dimensions form an infinite subsequence, since $4$ times the product
of any finite list of primes $3\bmod4$, minus one, has a new prime
factor $3\bmod4$. The peak formula is used at these odd widths as a
benchmark. These matrices are outside [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

## Why there is a positive margin

For a sum $S$ of independent fair signs with real coefficients of squared
sum one, and a standard normal $G$,
$$
 \mathbb E(S-b)_+^3\le \mathbb E(G-b)_+^3
 \quad\text{for every real }b .
$$
Indeed $u\mapsto ((v+\sqrt u)_+^3+(v-\sqrt u)_+^3)/2$ is convex on
$u\ge0$. It is affine for $\sqrt u\le |v|$ and has second derivative
$3(u-v^2)/(8u^{3/2})$ above that range, with matching first derivatives
at the join. Condition on all other variables and use Jensen's inequality
on the square of a centered normal of the same variance to replace one
signed summand. Repeat for every summand.

For $t\ge2$ take $b=t-1/t$. Markov's inequality gives
$$
 \Pr(S\ge t)\le t^3\mathbb E(G-b)_+^3
 \le \frac{t^3e^{-b^2/2}}{\sqrt{2\pi}}
       \int_0^\infty u^3 e^{-bu}\,du
 \le C t^{-1}e^{-t^2/2}.
$$
The integral is $6/b^4$. Under the sufficient flatness hypothesis each
output on each nonzero input has standard deviation at most
$(1+c(\ln L_m)/L_m)\|x_i\|_2/\sqrt d$ under a uniform mask. At
$t=\lambda/(1+c(\ln L_m)/L_m)$, summing both tails over the nonzero
outputs gives failure probability $O(L_m^{2c-1/2+o(1)})=o(1)$.
This argument supplies no running time for finding the mask.

## A supply of blocks covering the masks

For the obstruction abbreviate
$$
 L=\ln d,\quad \zeta=\zeta_d,\quad k=\lceil L^2\rceil,\quad
 \rho=L^{-12},\quad q=\frac{(1+\zeta^2)\sqrt d-1}{d-1}.
$$
All indices are cyclic with representatives from $-(d-1)/2$ through
$(d-1)/2$. Let $\chi$ be the quadratic character, zero at zero.
It is odd since a square root of $-1$ would have order four. Write
$F_{\ell j}=d^{-1/2}\omega^{\ell j}$ for the unitary DFT with
$\omega=\exp(-2\pi i/d)$. The nonzero modes of $F\chi$ have modulus
one. Multiplying the index by a nonzero residue changes the sum by
at most a sign, the DC sum vanishes, and Parseval gives total energy
$d-1$.

Partition the positive half into consecutive blocks of length $k$,
leaving fewer than $k$ unused positions. Independently select each
block with probability $\rho$. On selected blocks place independent
fair signs $b_j$. Define three real words with value zero at zero.

* On positive indices $g_j=b_j$ in selected blocks and $g_j=\chi(j)$
  elsewhere. Extend $g$ by odd reflection.
* On positive indices $h_j=b_j$ in selected blocks and $h_j=0$
  elsewhere. Extend $h$ by even reflection.
* Independently draw $D_j\in\{0,1\}$ of mean $q$ at each positive
  index. Extend $D$ by even reflection.

The sign word for the endpoint construction is
$$
 a_0=1,\qquad a_j=(1-D_j)g_j+D_j\quad(j\ne0).
$$
Call a selected block untouched if all its $D_j$ vanish. With
probability $1-o(1)$ every $s'\in\{\pm1\}^k$ has some untouched
block starting at $u$ with
$$
 \sum_{r=0}^{k-1} b_{u+r}s'_r\ge (1-12\zeta)\sqrt{2k\ln(4d)}. \tag{1}
$$
Indeed, conditional on selection, the probability of this correlation
for a fixed $s'$ is at least $c_0 L^{23}/d$ for an absolute $c_0>0$.
To see this, round the right side of (1) up to the next integer $w$
of parity $k$, allowing equality. The probability of just that sum is
$$
 2^{-k}\binom{k}{(k+w)/2}
 \ge c_1 k^{-1/2}\exp(-w^2/(2k)-O(w^4/k^3))
$$
by Stirling's bounds and the expansion
$((1+t)\ln(1+t)+(1-t)\ln(1-t))/2=t^2/2+O(t^4)$ at $t=w/k$.
Here $w^2/(2k)=L-24\ln L+O(1)$ and $w^4/k^3=O(1)$. There are
$\Theta(d/k)$ independent blocks and $(1-q)^k=1-o(1)$. Thus the
probability of missing any mask is at most
$2^k\exp(-\Omega(L^9))=o(1)$.

## Sampled flatness and the cost of correcting DC

Write
$$
 Fg=iY,\qquad Fh=H,\qquad Fa=X+iZ
$$
with $Y,H,X,Z$ real. The first two identities use the two different
reflections. The following estimates hold jointly with (1) with
probability $1-o(1)$.

1. At most $2\rho d$ indices have $h_j\ne0$, and
   $\|H\|_\infty=O(\sqrt{\rho L})$. The count follows by concentration
   of the binomial block count. Conditional on the selected locations
   satisfying that count, each $H_\ell$ is a sum of independent signs
   times coefficients bounded by $2/\sqrt d$. Hoeffding's inequality
   and a union bound give the estimate.
2. Uniformly on $\ell\ne0$,
   $$
    \big||Y_\ell|-1\big|
      =O(\rho+k/\sqrt d+\sqrt{\rho kL}+kL/\sqrt d)=o(\zeta^2).
   $$
   The expectation of $Fg$ equals $(1-\rho)F\chi$ up to error
   $O(k/\sqrt d)$ from unused positions. Relative to $F\chi$, the
   changes are independent across blocks, each of magnitude at most
   $4k/\sqrt d$ and zero unless selected. The sum of their variances
   is $O(\rho k)$. Bernstein's inequality and a union bound give the
   claimed deviations.
3. Uniformly on $\ell\ne0$,
   $$
    |X_\ell|+|Z_\ell-Y_\ell|=O(d^{-1/4}\sqrt L),\qquad
    X_0=1+\zeta^2+O(d^{-1/4}\sqrt L).
   $$
   Conditional on $g,h$, $X=F(D+\mathbf e_0)$ where $\mathbf e_0$
   is the coordinate vector at zero. Its mean is $(1-q)/\sqrt d$
   off DC and $1+\zeta^2$ at DC. The mean of $Z$ is $(1-q)Y$.
   Each centered sum over positive $j$ has summands bounded by
   $2/\sqrt d$ and variance sum $O(q)=O(d^{-1/2})$. Again apply
   Bernstein's inequality and a union bound.

In particular the largest sampled radial deviation is at DC and is
$\epsilon=(1+o(1))\zeta^2$. A further estimate will allow precise
entrywise control. In the next expression the quotient is zero at DC,
and products of frequency vectors are pointwise.
$$
 \left\|F^*(H X/Z)\right\|_\infty=O(\sqrt\rho\,L). \tag{2}
$$
First replace $Z$ by $Y$. Conditional on $g,h$ as above,
$F^*\operatorname{diag}(H/Y)F$ has operator norm $O(\sqrt{\rho L})$
and kills constants. It acts on $D+\mathbf e_0$, whose mean is
$q\mathbf1+(1-q)\mathbf e_0$. In each output the sum of squared
coefficient magnitudes on the independent $D_j$ is $O(\rho L)$,
since pairing positions at most doubles the squared row norm.
Apply Hoeffding's inequality to real and imaginary parts and union
bound over outputs. This gives (2) with $Y$. Restoring $Z$ changes
the vector by at most
$$
 \|H\|_2\max_{\ell\ne0}|X_\ell(1/Z_\ell-1/Y_\ell)|
 =O(\sqrt{\rho d}\,d^{-1/2} L)
$$
in Euclidean norm by estimates 1–3 and unitarity. This proves (2).
Fix a realization satisfying all these conclusions. No conditioning
on the covering event was needed in proving the estimates.

## Fractional endpoint choices

Fix $e$ in the stated range. In the [endpoint formula](phase.md#put-two-endpoints-on-each-fourier-circle)
put $\lambda_\ell=X_\ell+iZ_\ell$, $v_\ell=\lambda_\ell/|\lambda_\ell|$,
$r_\ell=|\lambda_\ell|/(1+e)$, and $w_\ell=\sqrt{1-r_\ell^2}$.
Temporarily allow a real variable $t_\ell\in[-1,1]$ in place of
the endpoint sign for $\ell=1,\ldots,(d-1)/2$. Use
$$
 t_\ell=-\frac{24\zeta H_\ell}{w_\ell\operatorname{Im} v_\ell}.
$$
Indeed $w_\ell=\Theta(\zeta)$ and $|\operatorname{Im}v_\ell|=1-o(1)$
uniformly by estimates 2 and 3, so $\|t\|_\infty=o(1)$. For such a
frequency the multiplier correction to $\lambda_\ell/(1+e)$ is
$$
 i v_\ell w_\ell t_\ell
     =24\zeta H_\ell(1-iX_\ell/Z_\ell).
$$
Use its conjugate on the mate, which gives the same formula there,
and set the DC multiplier to one.

For any choices $t$ write $f(t)$ for $\sqrt d$ times the first
column, namely $F^*$ applied to the multipliers. The displayed choices
give, uniformly in $j$,
$$
 f_j(t)=\frac{a_j}{1+e}+24\zeta h_j+
           O(d^{-1/2}+\zeta\sqrt\rho\,L). \tag{3}
$$
This follows from (2), with a $d^{-1/2}$ allowance for DC. The
opposite reflections explain the gain on a selected untouched pair.
For example if $(g_j,g_{-j})=(1,-1)$ then $(h_j,h_{-j})=(1,1)$.
The correction increases the first magnitude and decreases the second.
Only the positive half is needed in (1).

## Round much more accurately on the selected blocks

We give the elementary rounding detail because a uniform $O(\zeta)$
entry error in (3) could overwhelm the correlation gain. Let $A$ be
any real matrix with $d$ rows, at most $d$ columns, and entries at most
$1/\sqrt d$ in absolute value. Mark at most $2\rho d$ rows. For every
$t$ in the cube there are signs $\sigma$ such that
$$
 \|A(\sigma-t)\|_\infty=O(1),\qquad
 \max_{j\ {\rm marked}}|(A(\sigma-t))_j|=O(\sqrt\rho\, L). \tag{4}
$$

First sign an arbitrary subset of columns starting at zero. While
$n>1024\rho d L$ columns remain, give them independent random signs.
For each row record its sum rounded to the nearest multiple of a bin
width. Use $d^{-2}$ on marked rows and
$16\sqrt{(n/d)\ln(2d/n)}$ elsewhere.

Each marked record has at most $6L$ bits of entropy for large $d$
since the range is $[-\sqrt d,\sqrt d]$ before rounding. For an
ordinary record let $J$ be the signed bin number and
$\alpha=n/(2d)\le1/2$. The sign tail bound gives
$\Pr(|J|\ge h)\le2\alpha^{32h^2}$ for integers $h\ge1$.
Comparing its distribution with probabilities proportional to
$\alpha^{8|j|}$ on the integers bounds its entropy in bits by
$$
 \log_2\frac{1+\alpha^8}{1-\alpha^8}
   +8\log_2(1/\alpha)\mathbb E|J|
 \le4\alpha^8+32\alpha^{32}\log_2(1/\alpha)
 \le\alpha/16.
$$
The comparison follows from nonnegativity of relative entropy.
The joint entropy is at most the sum, below $n/16$. Hence some
record occurs on at least $2^{15n/16}$ signings, since the largest
probability is at least two to the negative entropy. The Hamming
ball of radius $\lfloor n/4\rfloor$ has fewer than $2^{0.82n}$
elements by the binomial bound. Two signings in that record differ
on at least $n/4$ coordinates. Their half difference signs those
coordinates and is zero elsewhere, with every row sum bounded by
its bin width.

Repeat on the remaining columns. Ordinary widths sum to $O(1)$
since $n$ decreases geometrically and
$\sqrt{x\ln(2/x)}=O(x^{1/4})$ on $(0,1]$. Marked widths sum to
$O(Ld^{-2})$. At the stopping size independent signs give a
simultaneous bound $O(\sqrt\rho\,L)$ on all remaining sums by a
union bound. This proves the two discrepancy estimates from zero
on every subset.

Now round $(1+t)/2$ to a dyadic grid of spacing at most $d^{-3}$.
At grid spacing $2^{-r}$, change all entries with odd numerator by
$\pm2^{-r}$ using the subset signing just proved. They stay in
$[0,1]$ and lie on the next coarser grid. Continue to integers.
The spacings sum to at most one, and returning to $[-1,1]$ doubles
the errors. The initial grid costs $O(d^{-5/2})$ per row. This
proves (4).

## Complete the obstruction

Use (4) on the matrix of [the phase construction](phase.md#put-two-endpoints-on-each-fourier-circle),
$$
 A_{j\ell}=d^{-1/2}\operatorname{Re}
       \left(i v_\ell \frac{(1+e)w_\ell}{2\sqrt e}\omega^{-j\ell}\right),
 \qquad f(\sigma)-f(t)=\frac{4\sqrt e}{1+e}A(\sigma-t).
$$
The entries obey the required bound since $|\lambda_\ell|\ge1-e$.
Mark the support of $h$. Equation (3) gives $\|At\|_\infty=O(1)$
by subtracting the base term and DC adjustment and dividing by
$4\sqrt e/(1+e)$. Thus $\|A\sigma\|_\infty=O(1)$. The multipliers
now have modulus one and conjugate symmetry, proving exact real
orthogonality. We have $\|f(\sigma)-a\|_\infty=O(\zeta)$ and, on
each untouched positive block,
$$
 f_j(\sigma)=\big((1+e)^{-1}+24\zeta\big)b_j+
              O(d^{-1/2}+\zeta\sqrt\rho\,L).
$$

Take $x_{-r}=1$ for $0\le r<k$, zero elsewhere. For any input sign
mask set $s'_r=s_{-r}$ in (1). Output $u$ uses exactly that block
because $Q_{u,-r}=f_{u+r}(\sigma)/\sqrt d$. With $\lambda=\sqrt{2\ln(4d)}$
the peak divided by $\lambda\sqrt{k/d}$ is at least
$$
 \big((1+e)^{-1}+24\zeta\big)(1-12\zeta)
 - O\left(\frac{\sqrt k}{\lambda}
          (d^{-1/2}+\zeta\sqrt\rho\,L)\right)
 =1+(12+o(1))\zeta.
$$
This proves the claim. The margin also survives any further perturbation
of size $o(\zeta/\sqrt L)$ per **relative** entry, including the
[rational orthogonal realization](phase.md#a-charged-construction-for-arbitrary-lengths)
with the same endpoint signs and scale. Allowing a shared permutation
changes which positions enter the sum and removes this argument.
