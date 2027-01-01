# Adaptive repair up to the minimum trade size

Let $A$ be a raw sign Hadamard of order $n$ with scalar entry access. As in
[one-batch repair](repair.md), suppose we can deterministically produce
a linear circuit for a sign table $B$ in $\widetilde O(n)$ charged work,
including reads, constants, wires and outputs. Use the
[exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement) including
large integer registers and [circuit transposition](../kh-sprint-2026-12-19/h1/circuit.md#the-only-matrix-dependent-codes).
Write $m=|\{(i,j):B_{ij}\ne A_{ij}\}|$ for the unknown distance and
$\ell=\lceil\ln(4n)\rceil$.

**Result.** If $m<n$, deterministically recover the changes and an exact
circuit for $A$ in $\widetilde O(n)$ work including adaptive probes. This
also holds for $m\le n$ if $B$ is not Hadamard. There is no restriction
on the changes per line.

More generally, for $m\le(1+1/\ell)n$ the algorithm either recovers $A$
or returns a sign Hadamard circuit $C$ obtained by correcting fewer than
$2n/\ell$ confirmed errors of $B$. In this second case $C=A$ or
$n\le\operatorname{dist}(C,A)\le(1+1/\ell)n$. **One supplied discrepancy
between $C$ and $A$ suffices to finish** in the same work bound. Finding
the first discrepancy or certifying equality in this alternative remains
open here.

After exact recovery the [circuit theorem](../kh-sprint-2026-12-19/h1/circuit.md)
gives the sharp shared [HS mask](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
for any bank of $b\ge1$ real rows in $\widetilde O(bn)$ including setup.
The hypothesis on producing $B$ remains substantive.

## First probes and a stopping rule

Scale the differences in [one-batch repair](repair.md) by one half. Put
$$
 D=(B-A)/2,\quad S=\operatorname{supp}D,\quad
 G=(BB^\top-nI)/2=DA^\top+BD^\top,\quad H=(B^\top B-nI)/2,
 \qquad W=GB=BH .
$$
Thus $D_{ij}=B_{ij}=-A_{ij}$ on $S$. Denote row and column supports by
$S_i,S^j$, their sizes by $e_i,f_j$, and the squared row norms of
$G,H$ by $g_i,h_j$. The predictor gives circuits for $G,H,W$ without
further probes of $A$.
Since $\|B\|_{\rm op}\le\sqrt n+2\sqrt m$ and $\|D\|_F=\sqrt m$,
$$
 \|G\|_F=\|H\|_F=O(n),\qquad \|W\|_F=O(n^{3/2}).
$$
Equality follows by cycling the trace.

Whenever at least $2n/\ell$ distinct changes have been confirmed, patch
them and finish by [one-batch repair](repair.md#an-observable-set-containing-all-the-errors)
with $\eta=1/\ell$. At most $(1-1/\ell)n$ remain. Count only changes
actually probed, keeping a sorted list to remove duplicates. Use the
first alternative in any tie and round short integer parameters by
comparisons.

1. Run the two tests there with $\eta=1/\ell$, even if their completeness
   hypothesis is unavailable. Probe all cells with
   $|W_{ij}|\ge n/(2\ell)$ or $g_i h_j\ge n^3/(4\ell^5)$.
   Let $T$ be the confirmed changes and $t_i,s_j$ their row and column counts.
2. Also probe all cells with $t_i h_j\ge n^2/\ell$ or $g_i s_j\ge n^2/\ell$.
   Call the union of confirmed changes $T_+$. Patch $T_+$ to get $C$,
   retaining the original circuit as well.

The first two lists have sizes $O(n\ell^2)$ and $O(n\ell^5)$ by the norm
bounds. The extra lists have total size $O(|T|\ell)$ by summing each
product over the square. Use [packed interval queries and sorted prefixes](repair.md#extracting-the-two-lists)
for enumeration and comparisons. Here and below a sparse patch adds
one scalar term per change.

Test both Grams of $C$ by packed squared row norms. If $C$ is Hadamard,
the [minimum distance](../kh-sprint-2026-12-19/h1/local.md#exact-identities-and-encoding)
between different Hadamards is $n$ or more. Indeed for $F=(C-A)/2$,
$nF=-CF^\top A$, whose entries are bounded by the number of changes.
Thus $C=A$ under either exact recovery promise above, since a non-Hadamard
$B$ needed at least one patch to become Hadamard. Otherwise return the
stated alternative. If a discrepancy is supplied, restart with $B=C$,
keeping the earlier corrections separately. Count the stopping threshold
afresh from this new predictor. Now $G=H=W=0$ and the discrepancy
gives an affected row $p$ and column $q$.

If $C$ is not Hadamard, each Gram has a nonzero off-diagonal entry.
For each, apply the Gram residual to a unit vector at a line of positive
squared norm. Read both actual lines of a resulting nonorthogonal pair
and compare with $C$ by unit-vector products. At least one must still
have a change. This gives a residual affected row $p$ and column $q$,
possibly at unrelated positions. From now on use the **original** $B$
in this case. The distinction matters because the tests used its norms.

The remaining analysis is along any sequence reaching this point with
$n\to\infty$. We have $m=(1+o(1))n$, since a smaller $m\le(1-1/\ell)n$
would have been fully repaired in step 1. In the restart case use minimum
distance and take $T=T_+=\varnothing$. In both cases $|T_+|=o(n)$ and
$$
 |W_{ij}|=o(n),\qquad g_i h_j=o(n^3)
                   \qquad ((i,j)\in S\setminus T).                 \tag{1}
$$
All estimates over a family of lines or cells are uniform. Equivalently,
one may choose a worst offending index at each order. We give executable
stopping conditions below so no asymptotic cutoff is needed as advice.

## Why missing nearly all the changes forces small Gram residuals

Call an affected row $a$ good along a sequence if $g_a=o(ne_a)$.
For this row set $X=D_{a,:}A^\top$ and $V=B_{a,:}D^\top$. Then
$G_{a,:}=X+V$, $\|X\|^2=ne_a$, $|X_i|\le e_a$ and $|V_i|\le e_i$.
Consequently
$$
 \sum_i(e_ae_i+X_iV_i)
   =(m-n)e_a+\langle X,G_{a,:}\rangle=o(ne_a).                      \tag{2}
$$
Each summand dominates both $e_i(e_a-|X_i|)$ and $e_a(e_i-|V_i|)$.
For a row drawn with weights $e_i/m$, therefore,
$|X_i|/e_a,|V_i|/e_i\to1$ in probability. Also
$G_{ai}^2/(e_ae_i)\to0$ in probability since its expectation is at most
$g_a/(me_a)$. The reverse triangle inequality gives $e_i/e_a\to1$
in probability. Indeed for $r=e_i/e_a>0$,
$$
 \left|\frac{|X_i|/e_a}{\sqrt r}-(|V_i|/e_i)\sqrt r\right|
 \le |G_{ai}|/\sqrt{e_ae_i}.
$$
A good column $j$, with $h_j=o(nf_j)$, has the transposed property.
In particular all good rows have asymptotically equal degrees whenever
the estimates defining goodness are uniform, by comparison with the
same weighted distribution.

**Claim.** Under (1), $m\sim n$ and $|T|=o(n)$, we have
$\|G\|_F=\|H\|_F=o(n)$.

For an ordered pair $x=(i,j),y=(a,b)$ of errors put
$\phi=B_{ij}B_{ib}B_{ab}B_{aj}$. Count the pair if
$$
                       \phi(-1)^{1_S(a,j)}=1 .                     \tag{3}
$$
Let $d_x,d'_x$ be the outgoing and incoming counts at $x$. Expanding
$GA=nD+BD^\top A$ and $AH=nD+AD^\top B$ gives
$$
 u_x=B_{ij}(GA)_{ij}=n-m+2d_x,\qquad
 v_x=B_{ij}(AH)_{ij}=n-m+2d'_x .
$$
By pairing $G$ with $DA^\top+BD^\top$ and using symmetry,
$$
             \|G\|_F^2=\sum_{x\in S}(u_x+B_x W_x).
$$
The $W$ contribution is $o(n^2)$ by (1) and $\sqrt{|T|}\|W\|_F$ on
$T$. If the claim fails, along a subsequence there are $\Omega(n^2)$
counted pairs. Drop pairs incident to $T$ and pairs with $d_x<cn$ or
$d'_y<cn$. This costs at most $2m|T|+2cmn$, so a sufficiently small
fixed $c>0$ leaves $\Omega(n^2)$ pairs.

On these pairs $u_x,v_y\gtrsim n$. From $GA=W-2GD$, $AH=W-2DH$ and
Cauchy–Schwarz we obtain
$$
 g_i f_j\gtrsim n^2,\qquad h_b e_a\gtrsim n^2 .
$$
Applying (1) at $x,y$ gives $h_j=o(nf_j)$ and $g_a=o(ne_a)$.
Thus there is a good row and a good column. By (2) there are scales
$e,f$ such that, outside $o(n)$ errors, both endpoint degrees are
$(1+o(1))e,(1+o(1))f$ respectively. Here and below convergence in
probability allows a tolerance tending to zero sufficiently slowly.
Since $\sum_{(i,j)\in S}e_if_j\le m^2$, we have $ef\le(1+o(1))n$.
Discard pairs with an exceptional endpoint at cost $o(n^2)$.

* If the two cross memberships $1_S(i,b),1_S(a,j)$ agree, the reverse
  pair also counts by (3). But $|v_x|\le |W_x|+2\sqrt{h_j e_i}=o(n)$,
  so each such $x$ has only $o(n)$ incoming pairs. This accounts for
  $o(n^2)$ pairs.
* If $(i,b)\in S$, then $g_i h_b\gtrsim n^4/(f_j e_a)\gtrsim n^3$.
  Thus $(i,b)\in T$. Each such cross accounts for at most
  $e_i f_b=O(n)$ retained pairs, giving $o(n^2)$ in total.
* It remains to count $(a,j)\in S,(i,b)\notin S$. Fix a good $j$ from
  the retained pairs and write $U=S^j$. For each possible good $a\in U$
  and $i\in U$, the choices of $b$ lie in $S_a\setminus S_i$. Use
  $G_{ai}=-\sum_{b\in S_a\triangle S_i} A_{ab}A_{ib}$. The symmetric
  difference size is at most $|G_{ai}|$ plus twice the number of terms
  disagreeing with $A_{aj}A_{ij}$. For the first part,
  $$
  \sum_{a\in U\ {\rm good}}\sum_{i\in U}|G_{ai}|
    \le\sum_{a\in U\ {\rm good}}\sqrt{f_jg_a}
    =o(n f_j),
  $$
  since $\sum_{a\in U}\sqrt{e_a}\le\sqrt{f_j m}$.
  Columns with $f_b<f_j/2$ account for at most
  $2f_j\sum_{b:f_b<f_j/2} f_b=o(n f_j)$ symmetric difference terms
  by (2) for $j$, since at most $f_b$ rows of $U$ change at $b$.
  For any other $b$ put $r_b=\sum_{i\in U}A_{ij}A_{ib}$.
  Even over all ordered $a,i\in U$ there are only
  $(f_j^2-r_b^2)/2\le f_j(f_j-|r_b|)$ disagreements.
  Transposing (2) gives $\sum_b f_b(f_j-|r_b|)=o(nf_j)$, so these
  also total $o(n f_j)$ since $f_b\ge f_j/2$. Summing over $j$ costs
  $o(n^2)$.

This contradicts the retained count and proves the claim.

## Estimating the two support sizes

Using the full lines $p,q$ found above, compute
$$
 P_i=\langle D_{i,:},A_{p,:}\rangle,\qquad
 Q_j=\langle D_{:,j},A_{:,q}\rangle .
$$
For instance $2P=BA_{p,:}^\top-n\mathbf e_p$ by true orthogonality,
where $\mathbf e_p$ is a unit vector. Thus both lists cost two circuit
products and $O(n)$ scalar reads.

We have $|P_i|\le e_i$ and $\sum_i|P_i|=n+o(n)$. Indeed if $e_p>2t_p$,
more than half its changes escaped step 1, so some such $j$ satisfies
$e_p h_j\le2\|H\|_F^2=o(n^2)$. Otherwise any residual neighbor $j$
satisfies $e_p h_j<2n^2/\ell$ by step 2. In both cases
$$
 n-\sum_i|P_i|\le |(AH)_{pj}|
      \le |W_{pj}|+2\sqrt{e_p h_j}=o(n)
$$
by the two expansions for $AH$. Transposition gives $|Q_j|\le f_j$
and $\sum_j|Q_j|=n+o(n)$.

Take $\hat e$ to be a weighted median of the numbers $|P_i|$ with
weights $|P_i|$, and $\hat f$ likewise from $Q$. The Gram claim gives
$g_i/(ne_i)\to0$ under weights $e_i/m$ by expectation, so a good row
exists and (2) applies. Since $\sum_i(e_i-|P_i|)=o(n)$, a proportion
$1-o(1)$ of the degree weight has $|P_i|/e_i=1+o(1)$, and changing
to the new weights loses only $o(n)$ total weight. Hence the typical
degrees are $(1+o(1))\hat e,(1+o(1))\hat f$.

Put $\rho=1/\ell+\|G\|_F/n$ and form
$$
 I=\{i:|P_i|\ge\hat e/2,\ g_i\le\rho n\hat e\},\qquad
 J=\{j:|Q_j|\ge\hat f/2,\ h_j\le\rho n\hat f\}.
$$
These filters retain all but $o(n)$ errors. For example the second
row test excludes at most $\|G\|_F^2/(\rho n\hat e)$ rows, with
typical degrees costing in total $O(\rho n)$. Every retained row
has $g_i/(ne_i)\le2\rho=o(1)$, so (2) forces its degree uniformly
to be $(1+o(1))\hat e$. Similarly on columns. Thus
$|I|\sim n/\hat e,\ |J|\sim n/\hat f$.

If $\hat e\hat f\ge n/\ell$, probe $I\times J$. Its size is at most
$4m^2/(\hat e\hat f)=O(n\ell)$ by the first tests. Otherwise
$\hat e\hat f=o(n)$, and we use the following short panel.

## Choosing rows without knowing the changes

Select a list $\Pi$ of $t=\lceil1600\ln(4n^2)\rceil$ rows from $I$,
allowing repetitions. For all $j,b\in J$ require
$$
 \left|t^{-1}\sum_{a\in\Pi}B_{aj}B_{ab}-\mu_{jb}\right|<1/10,\qquad
 \mu_{jb}=K_I(j,b)/|I|,\qquad K_X=B^\top\operatorname{diag}(1_X) B .
$$
Adapt the [syndrome panel](../hs-cube/syndrome.md#a-panel-with-small-pair-correlations)
by centering each pair. Use the potential summed over $j,b\in J$ and
$\sigma=\pm1$ of the products over chosen $a$ of
$1+\sigma(B_{aj}B_{ab}-\mu_{jb})/80$. The mean next factor over $I$
is one. Bisect $I$ down to one row keeping the lower average next
potential. The final potential is at most $2n^2$. A violation would
give one term at least $\exp(t/1600)\ge4n^2$, by
$\ln(1+x)\ge x-x^2$ for $|x|\le1/2$.

Here and in the next step use [charged Chinese remaindering](../kh-sprint-2026-12-19/h1/crt.md#charged-construction-and-decoding).
Assign each packed index its own prime power greater than twice the
absolute answer bound, using distinct primes. The idempotent for that
index reduces to one there and zero elsewhere. Pack by summing values
times idempotents. Decode only after summing the other axis.

For a candidate part $X\subset I$ clear each factor by $80|I|$.
The sum of the cleared next factor over $X$ is
$$
 80|I||X|+\sigma\big(|I|K_X(j,b)-|X|K_I(j,b)\big).
$$
Pack $j\in J$ in a vector of idempotents, zero elsewhere. Applying
$K_X,K_I$ to it gives the two packed values at every $b$ by symmetry.
Get each previously chosen row by $B^\top\mathbf e_a$, pack $B_{aj}$
once per row and multiply by ordinary $B_{ab}$ to form its factors.
Multiply the displayed sum by the previous cleared product, sum over
$b,\sigma$ and decode one integer. Each decoded value is bounded by
$2n^2(82n)^t$. Sum over $j$ and divide by $|X|$ to compare parts.
There are $O(t\log(2n))$ such comparisons.

## Measuring and extracting the candidate cells

Read the actual panel rows and compute
$z_{ia}=\operatorname{sgn}\langle D_{i,:},A_{a,:}\rangle$ by the same
products as for $P$, taking zero to $+1$. Keep cells in $I\times J$ with
$$
                       \left|\sum_{a\in\Pi} z_{ia} B_{aj}\right|
                                   \ge 9t/10 .                       \tag{4}
$$
For every selected row $a$, (2) gives
$\sum_i(e_i-|\langle D_{i,:},B_{a,:}\rangle|)=o(n)$. Replacing $B_a$
by $A_a$ in these inner products costs in total at most
$2\sum_{j\in S_a}f_j=o(n)$, since columns outside $J$ carry $o(n)$
changes and the others cost $O(\hat e\hat f)$. Thus
$z_{ia}=B_{ij}B_{aj}$ on all but $o(n)$ errors uniformly per sample.
Indeed the number of disagreements in row $i$ is half of
$e_i-z_{ia}\langle D_{i,:},B_{a,:}\rangle$, and the loss from using
the sign of the perturbed sum is at most twice the perturbation.
There are $o(nt)$ disagreements altogether. A cell of $I\times J$
failing (4) has more than $t/20$ disagreements if changed, so (4)
retains all but $o(n)$ errors.

Two passing columns in one row each agree with the sample sign vector
up to global sign on at least $0.95t$ samples. Their absolute panel
correlation is at least $0.8$, hence on $I$ their absolute normalized
$B$ correlation is at least $0.7$. Replacing both by the actual columns
costs at most $2(f_j+f_b)/|I|=o(1)$. For any passing $j$,
$$
        \sum_b\left(\sum_{a\in I} A_{aj}A_{ab}\right)^2=n|I|
$$
by orthogonality, summing over all columns. Thus at most $4n/|I|$
columns pass in that row for large $n$, at most $4n$ cells overall.

To enumerate this irregular set, interpolate the indicator of (4)
on integers $[-t,t]$, multiplied by $(2t)!$. Denote the resulting
integer polynomial by $F$. The Lagrange denominator at $k$ has magnitude
$(t+k)!(t-k)!$ dividing $(2t)!$, so degree $2t$ suffices and coefficients
have $O(t\log(2t))$ bits. Build them by ordinary polynomial arithmetic.
Bisect the ordered list $J$ separately for each $i\in I$, keeping only
intervals of positive count. Batch up to $n$ requests $(i_r,L_r)$ at
one depth, with idempotents $E_r$ **per request**. Form
$$
 c_a=\sum_r E_r z_{i_r a},\qquad
 h'_j=\sum_{r:j\in L_r} E_r,\qquad
                  \sum_{j\in J} h'_j F\left(\sum_{a\in\Pi}c_a B_{aj}\right).
$$
Use one difference array on the positions of $J$ for $h'$. Modulo the
prime power for request $r$, $c_a$ reduces to $z_{i_r a}$ and $h'_j$
to $1_{L_r}(j)$. Decode only the last scalar. Each answer is the
requested count times $(2t)!$,
bounded by $n(2t)!$. Positive intervals at one depth contain disjoint
passing cells. After checking the total at the roots, at most $8n$
children need testing per depth. This costs $\widetilde O(n)$ including
construction and all decodings. In both packed procedures there are at
most $n$ moduli of polylogarithmic bit length, and terms multiply only
$O(t)$ packed values with polylogarithmic-bit coefficients. Thus the
root integers have $\widetilde O(n)$ bits and each root division and
remainder tree costs $\widetilde O(n)$ operations. Arbitrary exact-real
circuit internals have no bit bound.

Read the passing cells and compare by packed singleton queries. Either
this or the direct rectangle read confirms $m-o(n)$ changes, enough
for the stopping rule. For a uniform implementation use a dense scan
if a median has zero total weight, if $I$ or $J$ is empty, if the root count
exceeds $4n$, or if the last probes fail to reach the stopping rule.
The sequence argument rules out every such fallback at unbounded orders.
All other tests use only known quantities. The number of adaptive batches
of actual table probes after constructing $B$ is bounded by a constant.
The panel bisections and interval searches themselves use circuit arithmetic.

## A hole in a rectangle

At $n=1024$ take $A$ to be raw Walsh, indexed from zero. Negate the
rectangle on rows divisible by 32 and columns $0,\ldots,31$, except
for $(0,0)$, to make $B$. The [full switch](correction.md#endpoint)
would give a Hadamard. Relative to it $B$ has one change, so $g_0=h_0=1023$
and the other squared norms are one. Also $|W_{00}|=1023$ and every
other magnitude is one, by multiplying the Gram residual supported on
row and column zero. With $\ell=9$ the first probes see only the clean
hole. Both nonzero Gram pairs can use index zero. Taking $p=q=0$ gives
$|P|,|Q|$ equal to 32 on their respective sides of the rectangle except
for 31 at zero, and zero outside. The direct rectangle read finds all
1023 changes. Filling the hole instead makes both Grams exact and leaves
the initial witness problem at distance $n$.
