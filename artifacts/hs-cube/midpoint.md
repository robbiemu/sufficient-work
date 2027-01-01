# Signing through intermediate Walsh spectra

A failed [triple](triples.md) can have its entire energy on a set of intermediate size. Even knowing several such sets leaves open what to do about their intersections. Here is a constructive case. **Learn supports of all the rows, then learn signs on a small part of each support.** The supports may point in different directions and overlap. In the [example below](#every-pair-of-frequencies-conflicts) every two dictionary frequencies occur together in some support. Taking at most one frequency per support would leave at most one frequency in total.

The guarantees concern the [bounded product model](../../docs/hs-structure.md#what-a-solution-owes). One call returns a product by the supplied raw order-$n=2^k$ sign Hadamard $A$ or $A^\top$ on polynomially bounded integers. For $1\le m\le n$ the algorithms use $\widetilde O(m)$ calls, no separate entry reads and $\widetilde O(mn)$ other [exact-real operations](../kh-sprint-2026-12-19/h1/scan.md#statement). The packed calculations below can use $\widetilde O(mn)$ bits per register. The result does not pay for general products from raw entries.

## Hypothesis and results

Use a known binary ordering of the $n$ input coordinates and a known sign change there. Absorb the change into the tests and undo it on the answer. For instance, $k$ row ratios to an anchor with distinct joint column labels give such an ordering from $k+1$ transpose unit products. Or simply use the physical order. Write $W$ for normalized Walsh in the chosen ordering.

Use either of the following systems with at most $2mn$ tests $f$.

* For [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) take $f=u_i\odot A[p,:]$ for each normalized nonzero bank row and each physical output.
* For one [scored request](../hs-transcripts/motion.md#paying-for-a-list) take $f=(U_i\pm V_i\odot A[p,:])1_J$, where $\||U_i|+|V_i|\|_2\le1$ and $J$ is any given nonempty live set of size $l$. Write $G=\sum_f w_f ff^\top$ with the supplied probability weights, $d_j=G_{jj}$ and $Q_G=G-\operatorname{diag}G$. Use any requested inverse-polylogarithmic $0<\nu\le1$.

For each nonzero test suppose its spectrum satisfies
$$
       g_f=Wf,\qquad
       \operatorname{supp}g_f=L_f,\qquad
       |g_f(\xi)|=\rho_f/\sqrt{r_f}\quad(\xi\in L_f),
       \qquad \rho_f=\|f\|_2,\quad r_f=|L_f|.                       \tag{1}
$$
Here $L_f$ is an unknown affine subspace over $\mathbb F_2$. Neither the support nor any of the signs in it are supplied. First assume there is a power of two $r$ with $r\le r_f\le Kr$ for a polylogarithmic $K\ge1$. Put $C=n/r$.

1. **Scored cube at all scales.** If $l\max_{j\in J}d_j$ is polylogarithmic, obtain a vector supported on $J$ with
   $$
       \|v\|_\infty,\ \max_f|f^\top v|\le1,\qquad
       \|v\|^2\ge l/\mathrm{polylog}(2n),\qquad
       v^\top Q_Gv\le(2\nu/l)\|v\|^2 .                              \tag{2}
   $$
   The diagonal condition holds on the walk's light set. For $f=A[p,:]1_J/\sqrt l$ it holds for **any** output weights. Uniform weights on an arbitrary output half $R$ give $lQ_G=H_{:,J}^\top(2P_R-I)H_{:,J}$ on $J$, where $H=A/\sqrt n$. Uniform weights on all outputs and $J=[n]$ give the zero-score cube.
2. **Actual signs at intermediate scales.** For $C\ge n^\gamma$ with any fixed $\gamma>0$, obtain a shared sign mask with the sharp HS peak $\sqrt{2\ln(4mn)}$ on the normalized tests. For the scored system obtain (2) with arbitrary weights and all live coordinates of the same absolute value $\Omega(1/\sqrt{\log(2n)})$. This construction goes directly to signs. For HS the spectral assumption is only on the original bank.

One can also omit smaller supports from the lower bound $r_f\ge r$ as described [below](#smaller-supports). In particular, the few physical generators used to give binary labels may themselves be singleton Walsh words. There is also an [extension to several magnitudes](#several-magnitudes-in-one-test). The spectral hypotheses concern the chosen coordinates. Affine support of the *physical triple responses* is not required, and one failed triple does not establish (1).

## Reading all the support equations

For an indicator $z$ on the frequency set, one can observe $\langle g_f,z\rangle$ for all tests with $\widetilde O(m)$ work in products. Compute $Wz$ first. The only unknown terms are products by $A$ on the pointwise products of the physical coefficients with $Wz$. In the scored version the squared norms are obtained from a product on $2U_i V_i1_J$, since every squared table entry equals one.

We give the exact decoding argument first. On a row of known $r_f$ the value
$$
                    (\sqrt{r_f}/\rho_f)\langle g_f,z\rangle
$$
is an integer. Its parity is the parity of the number of points in $L_f$ selected by $z$. Thus for any field-valued function on the frequencies, over a binary extension field of degree $O(k+1)$, we can obtain its sum on every $L_f$ by taking one indicator per bit. No signs remain in these sums.

Embed the frequency space linearly into such a field as a subspace $V$ with at least two spare dimensions. For $z\notin V$ use the function $x\mapsto1/(z+x)$. On one row put
$$
 P(X)=\prod_{x\in L_f}(X+x),\qquad
 R(z)=\sum_{x\in L_f}\frac1{z+x}=\frac{P'(z)}{P(z)} .
$$
The polynomial $P$ is a binary-linear function plus a constant, with nonzero constant derivative. Indeed for a linear subspace start at $X$ and adjoin each independent $u$ by replacing $P(X)$ by $P(X)^2+P(u)P(X)$. Here $P(u)\ne0$. Translate the argument at the end for an affine space. Consequently $F(z)=1/R(z)$ is the restriction of the affine function $P(z)/P'$ whose zero set in $V$ is exactly the wanted support.

Choose $e,e'$ independent modulo $V$. Use $e,e',e+e'$ and $e+b$ for every basis vector $b$ of $V$. Then
$$
          F(0)=F(e)+F(e')+F(e+e'),\qquad
          F(b)+F(0)=F(e+b)+F(e).
$$
The bits of these values give ordinary affine equations. This takes $O((k+1)^2)$ indicators. For a direct deterministic field construction double the degree from one to the first power of two at least $k+2$. At each step adjoin a root of $X^2+X+c$ with $c$ outside the image of $x\mapsto x^2+x$. This image has codimension one by its two-element kernel, so binary elimination suffices. Recursive pair arithmetic costs $\mathrm{poly}(k+1)$ per operation.

**Unknown scales and precision.** Try the powers of two for $r_f$ separately on the same measurements, taking the smallest giving integral results on all indicators. Some true result must be odd because $R(e)\ne0$. Multiplying that odd integer by $2^{-j/2}$ for any $1\le j\le k$ cannot give an integer. The squared-value gap from the square of a nearest integer is at least $1/n$, so the original gap is at least $1/(3n^2)$.

For example round product arguments to denominator $n^{80}$. Norm squares and measured inner products then have absolute error at most $n^{-79}$ per product. Ignore tests with estimated squared norm at most $n^{-8}$, whose squared projections are $O(n^{-7})$ even on a full sign vector. Else take $\rho_f$ from that estimate by square root. The error on any tested scaled sum is below $n^{-50}$ for large $n$, using $\|Wz\|\le\sqrt n$ and $\rho_f\ge n^{-4}/2$. Round by comparisons with tolerance $n^{-10}$. All oracle arguments after clearing denominators have polynomial magnitude. Below, use the same approximations to $\rho_f$ in the recovered coefficients. Their errors give $o(\nu)$ in squared projections, since the relative norm error is $O(n^{-71})$ and every vector used as a candidate below has norm at most $n^2$ for large $n$. In HS the nonzero norms are exactly one. Bounded widths may use all unit queries and a scan for HS. For motion at bounded widths one may minimize $s^\top Q_Gs$ on live sign words by enumeration. Its mean is zero by the missing diagonal, and scaling the minimizer by $1/\sqrt l$ meets both boxes and preserves equal magnitudes.

## Selecting and reading a small part of each support

We use two elementary signing operations. The [capped merge](../kh-sprint-2026-12-19/h1/scan.md#2-an-exactly-capped-polynomial-in-a-merge-tree) signs columns of a matrix of rows of norm at most one with all projections bounded by $D=O(\log^5(2mn))$. It can simultaneously keep one weighted sum of squared projections at most its initial sum of weighted row norms squared. **Signed weights are allowed here.** The cap calculation uses no objective weights. At each level the two global reversals give opposite changes in the objective, even for negative weights.

In these applications one can supply integer column codes for a common denominator as in the [formula construction](../kh-sprint-2026-12-19/h1/factor-codes.md#a-formula-version). The same calculation works for sums or differences of a polylogarithmic number of coded terms and row-dependent integer factors. In particular membership of a fixed point in each row's affine set uses the AND of $O(k)$ parity equations in the stored row bits. Pack these row bits once. Evaluating each column formula with the integer gates there gives the membership residues in $\mathrm{polylog}(2n)$ operations. Sparse matrices of total size $\widetilde O(mn)$ instead use a sum of the row idempotents times the entries at the listed positions. Walsh entries on any list of columns use parity formulas. Integer common denominators below are polynomially bounded. Keep the codes unreduced through the subset polynomials and reduce once at the root as in the cited construction. With $\widetilde O(mn)$ rows and columns, formula sizes and query degrees polylogarithmic, the bit lengths and total work per query stay $\widetilde O(mn)$.

Let $B$ be the least power of two at least $2+\lceil\log_2(8mn)\rceil+1/\nu$, using $\nu=1$ for HS. Write $P=B^{40}$, $\eta=B^{-2}$.

**Sampling lemma.** On a universe of size $N\le n$ take affine sets $E_f$ and target $s$ a power of two of size $\widetilde O(n)$. Suppose $\mu_f=s|E_f|/N\ge cP$ for a fixed $c>0$. Select $s$ slots, repetitions allowed, with at most $(1+\eta)\mu_f$ hits on every set. Up to $B^{-4}N$ labels may be forbidden.

Start with a power of two $M\ge B^4\max(N,s)$, the least such. Make $M$ slots by cycling through all allowed labels. Each gets at most $(1+O(B^{-4}))M/N$ copies. Pair consecutive slots and keep one per pair until $s$ remain. At each step sign the pairs for the matrix of membership differences between first and second slots. For a row with current count $d$, the row norm is at most $\sqrt d$. Divide by the next power of two above or equal to $\sqrt d$ for $d>0$ and keep zero rows zero. These dyadic scalings use a common denominator. The capped merge gives next count at most $d/2+D\sqrt d$. Counts can be obtained from degree-one packed sums. Relative to $M'|E_f|/N$ at current width $M'$, the ratio rises by at most $2\sqrt2 D/\sqrt{\mu_f}$ while it is at most two. Over $O(\log(2n))$ stages the rise is $O(B^6/\sqrt{cP})=o(\eta)$, proving the claim by induction for sufficiently large $n$.

**Reading signs only where needed.** Given a public frequency subset with at most $h=\mathrm{polylog}(2n)$ hits per row, recover all signed hits. For each of the first $1+\lceil h^2\log_2(2n)\rceil$ primes measure the subset split into residues, also restricting each bucket by each individual frequency bit. Use the same integer scaling as in the decoder. A pair of distinct positions collides for at most $\log_2(2n)$ primes. Some prime separates the support on this row, and every prime maximizing the number of nonzero buckets does so. Ratios of the bit sums to a nonzero bucket sum give all bits of the index. This [sparse recovery](actions.md#estimating-an-action-and-learning-from-a-wrong-row) uses only polylogarithmically many indicators in all. Repeated slot names are queried once and restored from their lists, at cost proportional to the number of hits including repetitions.

## The scored cube at all scales

Apply the sampling lemma with $N=n$, $E_f=L_f$ and $s=PC$. Thus $\mu_f=P r_f/r\in[P,KP]$. Recover the signs on the selected distinct frequencies. For signs $\sigma$ on slots define
$$
         x_j=\frac1{\sqrt s}\sum_a\sigma_a(-1)^{j\cdot \xi_a},
         \qquad v_0=1_J\odot x .
$$
The input rows on $\sigma$ have norm one. The effective output row has entries $\sqrt{n/s}\,g_f(\xi_a)$, with squared norm at most $(1+\eta)\rho_f^2$. It is now known and sparse. Consider the signed objective
$$
      \sum_f w_f(f^\top v_0)^2
       -\sum_{j\in J}(d_j+2\nu/l)x_j^2
       =v_0^\top Q_Gv_0-(2\nu/l)\|v_0\|^2.                           \tag{3}
$$
On independent fair signs its expectation is at most $\eta-2\nu$, since $\sum_{j\in J}d_j=\sum_f w_f\rho_f^2\le1$. Apply the capped merge to all input rows in $J$ and effective output rows divided by a common factor three, keeping (3) at most its initial expectation up to $o(\nu)$.

For precision, round the divided coefficients to grid $n^{-20}$, preserving the common sign formula on Walsh entries. Their row norms stay below one. Each projection on signs changes by $O(sn^{-20})$ besides the earlier norm error, and each is $O(\sqrt s)$ before rounding. For $d_j$ the only unknown terms are products by $A^\top$ on the signed output weights for each label, multiplied locally by $2U_{ij}V_{ij}$. Round the weights to denominator $n^{80}$. Even the sum of diagonal errors times $s$ is $o(\nu)$. This justifies the same bound on the objective error for every sign choice and on its expectation. Dropped rows are harmless by $\|v_0\|\le\sqrt{ns}$.

Consequently (3) is at most $-\nu$ and both peaks are at most $3D+1$. The nonnegative Gram term forces
$$
      (\max_{j\in J} d_j+2\nu/l)\|v_0\|^2\ge\nu .
$$
Divide by $3D+1$ for (2). Repetitions of frequencies need not preserve squared length. The negative objective is what proves enough length here.

## From selected frequencies to actual signs

Assume now $C\ge n^\gamma$. Take $t$ the least power of two at least $\sqrt{PC}$ and write $d=\log_2 t$. Eventually $t\le n$. We construct a common $d$-dimensional frequency subspace $D_0$ such that every coset meeting $L_f$ has
$$
           h_f=|D_0\cap(L_f-L_f)|\le H_0
$$
points there, for a constant $H_0$ depending on $\gamma$.

**Choosing the subspace.** For a random binary $k$-by-$d$ matrix $T$ use the potential
$$
 |\ker T|-1+\sum_f\prod_{j=0}^{b-1}
                   (|\ker(\pi_f T)|-2^j),
 \qquad b=\lceil9/\gamma\rceil+1 ,
$$
where $\pi_f$ is the quotient by the direction of $L_f$. The product counts ordered independent $b$-tuples in a kernel. Its expectation is at most $(t r_f/n)^b$ because images of independent vectors are independent uniform vectors. The total expectation is at most $t/n+2mn(tK/C)^b<1$ at large widths, since $tK/C\le n^{-\gamma/3}$ eventually.

Fix the bits of $T$ one column at a time by conditional expectations. For each projection, including the identity, keep the rank of the completed columns. The probability that the partially fixed next column lies in the current span after projection is computed by binary elimination on the remaining bits. Later full columns at projected rank $a$ and quotient dimension $c$ stay at that rank with probability $2^{a-c}$ and otherwise increase it by one. Thus a short recursion on rank and remaining column count evaluates each expectation. The work per bit per row and all dyadic bit lengths are polynomial in $k+1$. At the end the nonnegative integer potential is zero. Use $D_0=\operatorname{im} T$ and $H_0=2^{b-1}$.

**Selecting fibers.** In a basis extending $D_0$ write the frequencies as $(u,b')$ and physical coordinates in the dual basis as $(a,y)$, with $t$ values of $u,a$. The projection $E_f$ of $L_f$ onto $b'$ is affine of size $r_f/h_f$, found by elimination. Take $N=n/t$ and $s=t$ in the sampling lemma. Here
$$
      P_f=t^2 r_f/n\in[P,4KP],\qquad \mu_f=P_f/h_f .
$$
Each selected slot $j$ has a label $b'_j$. The union of the selected fibers meets $L_f$ in at most $(1+\eta)P_f$ frequencies, even counting repetitions. Recover the signed entries on all those fibers as above.

Assign the $t$ slots bijectively to positions $a$. At the position getting slot $j$ we will use
$$
       s(a,y)=\sigma_j(-1)^{b'_j\cdot y}.
$$
This is a physical sign word for every choice of slot signs. The coefficient of $\sigma_j$ on a test $f$ is
$$
        c_{fj}(a)=\frac{\sqrt n}{t}\sum_{u:(u,b'_j)\in L_f}
                              g_f(u,b'_j)(-1)^{u\cdot a}.           \tag{4}
$$
Indeed the sum over $y$ kills every other frequency label. If slot $j$ is uniformly placed, orthogonality gives mean square $\rho_f^2 h_f/P_f$ for a hit and zero otherwise. Summing over slots gives at most $(1+\eta)\rho_f^2$. A single placement can have $c_{fj}(a)^2$ as high as $\rho_f^2 h_f^2/P_f$. Merely bounding the number of hits does not suffice for a sharp peak.

**Assigning slots.** Begin in any order. On each of the $d$ bits in turn, pair positions differing just there. Independently swapping or keeping each pair with probability $1/2$ would make each slot's final position uniform. We choose a whole layer deterministically, tracking for each row the expected sum of squares in (4) if later choices were fair.

The change from the previous expectation is linear in this layer's swap signs. Each pair coefficient is half the difference between its two conditional totals. To compute either total, average each placed slot's square over the as yet untouched bits of its position. In the expansion of (4) squared keep precisely the terms whose two $u$ indices agree on those bits. Only slots hitting this row need work. Each pair coefficient has magnitude at most $2h_f^2/P_f$, and at most $(1+\eta)P_f/h_f$ pairs can contribute. Thus the coefficient vector has squared norm $O(H_0^3/P)$.

For a sparse array of real rows of norms at most $M$ one can sign columns with all absolute projections at most $M\sqrt{2\ln(16mn)}$ here. For clarity, use the sum of $\exp(\pm\theta z-\theta L)$ over rows and signs, where $z$ is the projection, $L=M\sqrt{2\ln(16mn)}$ and $\theta=L/M^2$ for $M>0$. Its mean starts below one by $\cosh x\le\exp(x^2/2)$. Choose each sign to keep the conditional expectation from increasing. Only incident rows change, replacing the remaining $\cosh$ factor by the chosen exponential. Skip zero matrices. The work is linear in the sparse description plus the dimensions. Across all layers the rise in each sum of squares is $O(k\sqrt{H_0^3\log(2mn)/P})=o(\eta)$. We have an explicit sparse row $c_f$ on the final slot signs with
$$
                \|c_f\|^2\le(1+\eta)\rho_f^2+o(\eta).              \tag{5}
$$

**Finishing the mask.** For HS use the same conditional expectations with $L=\theta=\sqrt{2\ln(4mn)}$. The initial sum is at most
$$
         2mn\,\exp\!\left[-L^2/2+O(\eta L^2)\right]
            =1/2+o(1).
$$
The resulting word has the sharp peak. For motion write $V=\sum_f w_f\rho_f^2$. Use instead the conditional expectation of
$$
        \sum_f w_f(c_f^\top\sigma)^2+
        3\sum_{f,\pm}\exp(\pm L c_f^\top\sigma-L^2),
        \qquad L=\sqrt{4\ln(64mn/\nu)} .
$$
It starts below $V+\nu$ at large widths by (5), hence below three. Update the square by the fixed partial sum squared plus the remaining squared coefficients. We get peaks at most $L+1$ and weighted squares at most $V+2\nu$, including restoration of the original coefficients and dropped tests. On $J$ the squared entries of the word are one, so the diagonal term is exactly $V$. Restrict to $J$ and divide by $L+1$ for (2). No hypothesis on the diagonal is needed in this case.

## Smaller supports

In either procedure one may have additional tests with $r_f<r$, still satisfying (1). For the first procedure require the union of their supports to have size at most $B^{-4}n$. For the second it suffices that this union have size at most $B^{-4}n/t$. Forbid the union in the first sampling lemma or its projection onto $b'$ in the second. Every omitted test then has zero projection for every sign choice. Its original diagonal contribution is still counted in (3) or $V$. Membership in the forbidden set costs $\widetilde O(mn)$ arithmetic even without listing every incidence. Pack the universe points instead of the rows, evaluate for each small row its affine membership formula on the point bits, sum over rows and decode the counts once. This includes any polylogarithmic number of singleton exceptions at sufficiently large widths.

After decoding, no estimate of $r$ is necessary. Take the largest dyadic $r\le n$ for which the stated union bound holds (or require the union empty if no exceptions are desired), also imposing $C\ge n^\gamma$ in the signs case with the specified $\gamma$. Try all $k+1$ possibilities. Increasing $r$ only improves the required upper ratio $K$ on the retained sizes. Skip ignored tiny tests in these choices. If every test is tiny or zero, a full sign word satisfies the peak requirement and its restriction to $J$ meets (2) because the ignored squared projections are $o(\nu)$.

## Several magnitudes in one test

There is an extension of both guarantees. Fix a constant $b_0\ge1$. In place of (1), suppose each test has a known positive multiplier $\Gamma_f$ such that
$$
                  Y_f(\xi)=\Gamma_f g_f(\xi)
$$
is integral. Take $\Gamma_f,1/\Gamma_f\le n^c$ for a known constant $c$. For example on a normalized nonzero integer bank row $x_i$ of polynomial magnitude use $\sqrt n\|x_i\|_2$. The raw Walsh sums then give the integers. On a nonzero test write $e_f$ for the minimum $2$-adic valuation of its nonzero $Y_f(\xi)$. Require every nonzero value to have valuation $e_f+j$ with $0\le j<b_0$. Within each nonempty layer $j$ suppose the support $L_{fj}$ is affine and the absolute value is constant. Different layers may have different orientations, sizes and magnitudes. Apply the size hypotheses to the nonempty layers, including the option of forbidding smaller supports. No valuation, odd factor or support is supplied.

The following decoder works even without constant magnitude within a layer. That hypothesis enters later for the signing bounds. Measure indicator sums in the integer units $Y_f$, using denominator $n^{80+\lceil c\rceil}$ on oracle inputs and rounding the scaled answers. Values are polynomially bounded because $\|g_f\|\le1$. The least valuation seen among nonzero sums in the original field probes is exactly $e_f$. After dividing by $2^{e_f}$ the parities give the first layer, and its reciprocal sum at $e$ is nonzero. Thus the first probe family sees an odd result after division on every nonzero test. All-zero replies identify a zero test.

**Removing lower layers.** Work on one row, dividing all answers by $2^{e_f}$. For each nonempty, already decoded layer below $j$, choose one of its defining equations and let $\ell(\xi)$ be the bit indicating violation of that equation. Multiply these bits to give a mask $m(\xi)$. Use every such tuple of choices, at most $O((k+1)^{b_0})$. If an earlier layer fills the universe the row is done. Each mask kills all lower layers. In a masked integer sum, divide by $2^j$ and take parity. This gives exactly the contribution of $L_{fj}\cap\{m=1\}$, itself affine or empty. An empty slice gives zero reciprocal sum at $e$. Otherwise decode the slice as before. Every point of $L_{fj}$ violates some equation of each lower layer, so the union of these slices is the layer. Use binary elimination to take their affine hull. An empty union means this layer is absent.

The masks are different on different rows. To implement them with common probes it suffices to know each masked sum modulo $2^{j+1}$ after the first division. For bits $x_1,\ldots,x_u$, with a constant one allowed, the XOR equals
$$
          \sum_{\emptyset\ne S\subseteq[u]}(-2)^{|S|-1}\prod_{i\in S}x_i .
$$
This follows by expanding $(1-\prod_i(1-2x_i))/2$. Discard terms of degree greater than $j+1$ modulo $2^{j+1}$. The product of up to $j$ such violation bits has degree at most $j(j+1)$ in this calculation. Query the original field indicators multiplied by every monomial in the frequency bits of degree at most $b_0^2$. These are still indicators and the number is polynomial in $k+1$ for fixed $b_0$. Their rowwise linear combinations give all the required parities.

**Spending the layers.** Sample on all the affine sets separately and recover the actual signed integer values on the selected union by the same residue and bit queries. There are only $O(b_0KP)$ hits per test. Squared norms in the first construction add over disjoint layers, as do expected squared norms in (4) by Walsh orthogonality in $a$. Thus the same upper bounds hold. In choosing $D_0$ the expectation bound only acquires a constant factor on the sum over supports.

For the assignment step put $\rho_{fj}^2=\sum_{\xi\in L_{fj}}g_f(\xi)^2$ and use $h_{fj},P_{fj}$ for the earlier fiber parameters of each retained layer. On a slot $u$ the whole squared coefficient is bounded at every placement by
$$
             B_u=b_0\sum_{j\ {\rm hitting}\ u}
                         \rho_{fj}^2 h_{fj}^2/P_{fj}.
$$
Indeed this is Cauchy–Schwarz on its layer contributions. We have $\max B_u\le b_0 H_0^2/P$ and $\sum_u B_u\le b_0(1+\eta)H_0$ by the separate hit counts. Each pair's swap coefficient is bounded by the sum of its two $B_u$ values. Its row of coefficients therefore has squared norm $O(b_0^2 H_0^3/P)$, sufficient for (5).

For example, let $q=2^{2h}$ and take columns $(a,b,y,z)$ with two bits $a,b$ and two binary strings $y,z$ of length $2h$. Multiply each Walsh row of last frequency $w$ by
$$
                  (-1)^{ab}\,g_{a,w}(y).
$$
Take $g_{0,w}$ bent and $g_{1,w}$ bent on all but two ignored bits. These choices may vary with $w$. Distinct last frequencies are orthogonal by summing over $z$, and equal last frequencies use the same multiplier. In the spectrum of this multiplier, summation over $b$ fixes $a$ to the frequency of $b$. The frequency of $a$ is free. This gives the normalized flat tests two translated affine layers of sizes $2q,q/2$ and magnitudes $1/(2\sqrt q),1/\sqrt q$ respectively. Each has half the energy. This is a sign Hadamard family to which the one-magnitude assumption does not apply in these coordinates.

## Every pair of frequencies conflicts

Let $q=2^{2h}$ with $h\ge2$, $X=\mathbb F_q^2$ as a binary space, and $T=\mathbb F_2^2\times\mathbb F_2^{2h}$. Put $n=4q^3$. Index physical rows by $(t,p)\in T\times X$ and columns by $(a,x)$ on the same sets, using binary dot products. For every $t$ pick a binary surjection $P_t:X\to\mathbb F_2^{2h}$ with row space $U_t$. Among these spaces include all $q+1$ field lines in $X$. For each coset $c$ of $U_t$ choose any bent sign $b_{tc}$ on $2h$ bits, meaning all raw Walsh magnitudes are $\sqrt q$. Use a quadratic bent sign $b_*$ on $T$ given by pairing the two equal halves. Set
$$
 A[(t,p),(a,x)]=
 b_*(a)(-1)^{t\cdot a+p\cdot x}\ b_{t,p+U_t}(P_t x).                 \tag{6}
$$
Distinct $t$ are orthogonal by summing over $a$. At fixed $t$, different cosets have disjoint inner frequency supports, and within one coset the common sign cancels. This proves orthogonality. The normalized flat tests have Walsh supports
$$
                     T\times(p+U_t),\qquad r=4q^2
$$
with constant coefficient magnitude by the bent transforms. Thus $C=q$. Every difference of two inner frequencies belongs to some $U_t$, proving the claimed obstruction to any set with at most one hit per support. Selecting any one Walsh frequency gives normalized peak $\sqrt q$.

For a live half cut by any nonconstant character on $a$, every normalized restricted row still satisfies (1), now with size $r/2$. Indeed on the outer frequency variable the two terms after restriction are the bent transform and one shift, combined with relative sign and divided by $\sqrt2$. Their sign ratio is a nonconstant affine character by the paired quadratic. This works against every output half. For nonuniform real banks, take normalized products $u_i(a,x)=b_*(a)g_i(a)/q$, with $W_T g_i$ arbitrary signs scaled by the inverse square root of the size on any affine support in $T$, zero elsewhere. Taking a common support size $2q$ gives (1) with $r/2$ as well. The $g_i$ need not have equal magnitudes.

**Triples.** Every physical row triple has response only at $t_*=t_1+t_2+t_3$. Thus the peak is at least $n/q$ by Parseval, above $\sqrt n$ times any fixed polylogarithm eventually. Write $t=(v,i)$. On the slice $v=0$ use a single $P_0$ and, for every coset, take
$$
 b_{(0,i),c}(z)=(-1)^{z_1\cdot M_{\beta(i)}z_2},
 \qquad \beta(i)=i_1\cdot i_2 .
$$
The two matrices $M_0,M_1$ and their sum are invertible, for instance multiplication by two distinct nonzero elements in the binary field of order $2^h$. These signs and their product are bent by summing over $z_2$. There are enough other slices for all missing lines.

Anchor at $t=p=0$. Fix a second row on the slice with $i\ne0$. For half the third labels $j$ there,
$\beta(i)+\beta(j)+\beta(i+j)=1$ in binary arithmetic. The four bent factors leave their bent product, so the response has exactly $q$ entries of absolute value $n/\sqrt q$ in the forced group. Indeed the inner frequency must be in the translated row space of $P_0$. Removing all heavy entries at any polylogarithmic cutoff in normalized units leaves zero. Varying $j$ gives disjoint supports. These rows therefore also exhibit the [large-support alternative](actions.md#a-signing-algorithm-with-an-alternative-outcome) for the transposed table, for every fixed polylogarithmic choice of its parameters at large orders.

There are such witnesses in the other orientation too. Anchor at the zero column and fix a column $(a_1,x_1)$ with $P_0 x_1\ne0$. Vary $x_2$ in a third column. Multiply each output of the triple response by $b_*(a)$ to cancel that column sign, then sum over the two-bit part of its output label $a$. This kills all $v\ne0$. Summing over $p$ forces $x=x_1+x_2$. Put
$$
                 F(z)=z_1\cdot(M_0+M_1)z_2.
$$
For half the choices of $x_2$ the polar value $F(P_0 x_1)+F(P_0 x_2)+F(P_0(x_1+x_2))$ is one. The remaining transform on $i$ is then the transform of $(-1)^{\beta(i)}$ up to a sign and a character. All $q$ frequencies survive. Different $x_2$ give disjoint supports after summing. Summing over that label cannot increase support, even for a linear combination, which proves the claimed resilience to coordinate deletions.

**Rank.** At one fixed $t$ off that slice, use $(-1)^{z_1\cdot z_2+\phi_c(z_1)}$ in the cosets. These are bent by the same summation. Take $\phi_c=0$ in one reference coset and take all $\sqrt q$ point indicators in separate others. The row bit differences to a reference row give those indicators modulo affine functions. They span at least $\sqrt q-h-1$ dimensions there, since the affine functions on the $h$ bits have dimension $h+1$ and $P_t$ is onto. Every nonzero combination of an independent subcollection remains nonconstant of degree at most $h$. Its distance from either constant is at least $n/2^h$ by the binary polynomial weight bound. To see that bound, split on a variable in a monomial of highest positive degree. The two restrictions differ by a nonzero polynomial of degree one less, and their weights sum to at least the weight of the difference. Induct starting with the nonzero constant. Consequently even $O(\sqrt n\,\mathrm{polylog}(2n))$ sign errors per row cannot reduce this rank to $k+O(\log k)$ modulo constants. Already a putative dependence among $O(k)$ independent differences would change too few positions. This separates the example from the one-part rank promise in [growth](growth.md). It does not exclude every other algorithm on (6).

**Obtaining labels.** The example can even hide its column order and signs. For this variant make $P_0$, $M_0$ and $b_*$ public, and at the two unit $v$ with $i=0$ take the same $P_0$ and the same $M_0$ sign as at $t=0$. Use a different $t$ for the rank example. Given the physical positions of the zero row and the $k$ unit-label rows in (6), their ratios to the zero row give exactly the bits of $(a,x)$, since $\beta$ vanishes on the units. The zero row's known functional form then removes any column signs up to a common sign. Here the pilot row orientations are known. This costs $k+1$ transpose products, and assumes no other layout or bent factors.

**Partitioned approximate rank.** The same example also excludes the multiblock [rank promise](growth.md#a-bank-dependent-alternative) for a flat full bank. Indeed for $P$ parts, ideal row differences have concatenated binary dimension at most $P(r_0+1)$ if the component dimensions modulo constants are at most $r_0$. The choice of offset sign may differ in every part. Each actual row can be corrected to this model at cost at most $K\sum_I\sqrt{|I|}\le K\sqrt{Pn}$ bit changes by (2) of that note. Compare each to the same reference, at most doubling this cost. With $P,K,r_0$ polylogarithmic, a dependence among $P(r_0+1)+1$ of the independent differences would change at most $2(P(r_0+1)+1)K\sqrt{Pn}=o(n/\sqrt q)$ bits. This contradicts the weight lower bound. If one allows a further polylogarithmic number of arbitrarily exceptional rows, choose the reference and a row in each needed coset outside that list. Every coset supplies $q$ such choices and varying the representative changes the difference only by an affine function.

**Paying for the example with pilots.** In precisely the piloted variant one can recover a circuit from scalar entries in $\widetilde O(n)$ work, even with arbitrary remaining row permutations and signs. Read the pilot rows and put columns and their signs in the recovered order as above. On each row take ratios to the entry at the origin to remove its row sign. Reading the units in $a$ with $x=0$ gives $t$ after dividing out the known $b_*$ ratios. For one row per $t$, read the $q^2$ entries at $a=0$. Its inner Walsh support determines $U_t$ by taking differences, since the sign on the quotient is bent. The reads and Walsh calculations over all $t$ cost $\widetilde O(n)$.

Extend a basis of $U_t$ to the whole frequency space and use dual coordinates $(z,w)$ on $X$. At $a=0$ each normalized row is
$$
       (-1)^{u\cdot z+c\cdot w} B_{tc}(z),\qquad B_{tc}(0)=1.
$$
Read the $w$ units with $z=0$ to recover $c$ on every row. For one representative per $(t,c)$, read all $z$ with $w=0$, absorbing its $u$ character into $B_{tc}$. Ratios at the $z$ units give the relative $u$ of every other row. The full slices cost $|T|q\cdot q=n$ reads. To apply the table, restore the input signs and $b_*$, transform along $a$, reindex separately for each $t$, transform along $w$, multiply by the stored signs and transform along $z$. Restore row scales and order. These three Walsh stages give [charged sharp signing](../kh-sprint-2026-12-19/h1/circuit.md) for **arbitrary** banks on this family. This recovery uses the special factorization (6) and the known pilots. The support-only algorithm above has neither requirement when an ordering satisfying (1) is available.

## A small assignment and a replay

Take $n=16$, $t=4$ and frequencies $u+4b'$ with $u,b'\in\{0,1\}$. On these four points take the signs $(-1)^{ub'}$ with magnitude $1/2$. The inverse normalized Walsh transform has all magnitudes $1/4$. Use each of the four slot labels exactly once. A hitting label $b'$ has coefficient $1$ if the low bit of its assigned position $a$ equals $b'$, zero otherwise, by (4). With positions $0,1,2,3$ in slot order the squared norm is **two**, although the count is exactly its target. With positions $0,2,3,1$ it is **one**. This is why the assignment step matters.

Run the following with Python 3.10 or newer. It checks the field decoder on all affine two-planes in four bits, a two-layer example with a nontrivial XOR correction, both assignments on every slot signing, and the two bent factors and polar counts at $q=16$. These small checks do not run the asymptotic sampling or packed arithmetic.

~~~sh
python3 -B - <<'PY'
from itertools import product
from functools import reduce
from operator import xor

def W(a,b):
    return (-1)**((a & b).bit_count() % 2)

def mul(a,b):
    v = 0
    while b:
        if b & 1:
            v ^= a
        b >>= 1
        a <<= 1
        if a & 64:
            a ^= 67
    return v

inv = {a: next(b for b in range(64) if mul(a,b) == 1) for a in range(1,64)}
planes = {tuple(sorted((x,x^a,x^b,x^a^b)))
          for x,a,b in product(range(16),repeat=3) if a and b and a!=b}
assert len(planes) == 140
def decode(values):
    def F(z):
        bits = [sum(v for i,v in values.items() if inv[z^i] >> b & 1) % 2
                for b in range(6)]
        return inv[sum(v << b for b,v in enumerate(bits))]
    c = F(16)^F(32)^F(48)
    L = [F(16)^F(16^i) for i in (1,2,4,8)]
    return tuple(x for x in range(16) if
                 reduce(xor,(v for j,v in enumerate(L) if x>>j & 1),c)==0)
for S in planes:
    assert decode({i:W(i,3) for i in S})==S

# Two layers at q=4, omitting the independent z coordinate.
def multiplier(x):
    a,b = x&1,(x>>1)&1
    return (-1)**(a*b+(1-a)*(x//4==3))
# Shear the two frequency bits so the separating equation is an XOR.
vals = {i:sum(W(i^((i&1)<<1),x)*multiplier(x) for x in range(16))//4
        for i in range(16)}
assert decode(vals)==tuple(i for i in range(16) if i%4 in (0,3))
def xor_mask(i):
    x,y=i&1,(i>>1)&1
    return x+y-2*x*y
assert all(v*xor_mask(i)%2==0 for i,v in vals.items())
assert decode({i:v*xor_mask(i)//2 for i,v in vals.items()})==(1,2)
assert any(v*((i&1)+((i>>1)&1))%4 for i,v in vals.items() if i%4==3)

f = [sum(W(u,b)*W(u+4*b,x) for u,b in product(range(2),repeat=2))//2
     for x in range(16)]
assert set(map(abs,f))=={1}
for pos,energy in [([0,1,2,3],2),([0,2,3,1],1)]:
    coeff = [int(b<2 and a%2==b) for b,a in enumerate(pos)]
    assert sum(x*x for x in coeff)==energy
    for signs in product((-1,1),repeat=4):
        z = sum(f[a+4*y]*signs[b]*W(b,y) for b,a in enumerate(pos) for y in range(4))
        assert z==4*sum(x*y for x,y in zip(signs,coeff))

g = [[W(z%4,M[z//4]) for z in range(16)] for M in [(0,1,2,3),(0,2,3,1)]]
for b in g+[[x*y for x,y in zip(*g)]]:
    assert all(abs(sum(W(i,j)*v for j,v in enumerate(b)))==4 for i in range(16))
    assert all(sum(b[i]*b[j]*b[i^j]<0 for j in range(16))==8 for i in range(1,16))
print("140 supports, 2 layers, 32 signings, 3 bent checks")
PY
~~~

The construction was developed by OpenAI Codex after the [brief](../../records/7725d63d-4908-428d-8d3e-359e672a6b75.md) from ChatGPT 6.3 Pro on using complete intermediate responses. It combines the [word dictionary](growth.md), the [coded scan](../kh-sprint-2026-12-19/h1/factor-codes.md) and the [action investigation](actions.md). A next question is whether one can handle several affine pieces with the same valuation, when parity sees their union and its reciprocal sum need no longer invert to an affine function. The present proof does not solve that case, propagate (1) through arbitrary live sets or settle unrestricted HS.
