# Limits of bounded products for a quadratic score

The [necessary product condition](amplification.md) for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) suggests trying to implement the [sufficient scalar test](../kh-sprint-2026-12-19/h1/contrast.md) by a few products. Here are two restrictions under which this fails. The matrix is a raw sign Hadamard $A$ of order $d$. All algorithms are deterministic, with arbitrary computation. A product uses integer coefficients of absolute value at most $d^C$ for a fixed $C\ge1$. There is no other access to the table, including during setup.

* **One batch.** Before receiving any replies, specify all vectors for $Av$ and $A^\top w$. The choices can use the entire public test. Arbitrary joint processing of the full replies is allowed. Even distinguishing $S\le1$ from $2<S\le3$ requires $\Omega_C(\sqrt d/\log d)$ products in the worst case. If only one orientation is available, the bound is $\Omega_C(d/\log d)$ in either orientation.
* **Separate row computations.** Return a public constant plus a sum of reports, one per physical row. Each report can use the public test, its row index and adaptive integer dot products with its own row, with the same coefficient bound. It receives no information from any other row. Reports can be signed and need no individual accuracy guarantee. Additive error $1/10$ in the sum requires $\Omega_C(d/\log d)$ dot products at a row in the worst case. Thus polylogarithmically many common forward products fixed from the public test followed by separate row decoders and summation would also fail.

The bounds hold along powers of four. The first counts whole products, the second counts the maximum depth of the separate row computations. Neither gives a lower bound for unrestricted adaptive products or for adaptive scalar sign probes. The test below lies in the specified oracle domain. We do not claim that the signing walk calls it.

## A test with two distinguished rows

Take $d$ a power of two at least $16$, and $n$ a power of two with $4\le n\le d/4$. Publicly fix a set $T$ of $d/2$ columns and two disjoint lists $(U_j),(V_j)$ of $n$ other columns each. Put
$$
 L=2\ln d,\qquad z_p=\frac L{|T|}\sum_{i\in T} A_{pi}
       +\frac1n\sum_{j=1}^n A_{p,U_j}A_{p,V_j},
 \qquad c=\frac3{4d},\qquad S=\frac cd\sum_p\cosh z_p .
$$
Use the block $T$ with forms $1$ and the displayed linear term, and one block per pair with the two signs divided by $\sqrt n$. Unused columns get zero forms. There is one product per block. All coefficients have magnitude at most $1+L$, the sum of squared form values on every row is at most $1+L^2+2$, and $|z_p|\le L+1\le32\ln(2d)$. Also $(2d)^{-32}\le c\le1$.

Use the Walsh characters $\chi_p(y)=(-1)^{p\cdot y}$ on the binary vector space of order $d$. Assign the columns of $T$ bijectively to a hyperplane $E=h^\perp$ with $h\ne0$, all with positive column signs. Assign the other labels bijectively to the remaining columns, with column signs $a_j$ at $U_j$ and $b_j$ at $V_j$. Row permutations and row signs are allowed. The first term in $z_p$ has absolute value $L$ on the rows labelled $0,h$ and vanishes elsewhere, by character cancellation. This remains true for every modification below. Hence all our examples satisfy
$$
 S\le \tfrac34\big(e(1+d^{-4})+2/d\big)<3
$$
by bounding the two distinguished terms by $\cosh(L+1)$ and the others by $\cosh 1<2$. On each distinguished row the quadratic term is initially $\rho=a\cdot b/n$, because its character is constant on the complement of $E$.

## A signed vector invisible to a list of tests

Let $m\le d$ be a power of two at least four. Given $q$ integer tests on $m$ positions, each with coefficients bounded as above, one can find a vector in $\{0,\pm1\}^m$ of support $m/2$, equally many signs of each kind, annihilating all tests, provided
$$
 q\le \eta_C m/\log_2 d \tag{1}
$$
for a sufficiently small positive constant $\eta_C$. We give the counting argument, which will also handle adaptive row computations.

Consider all $m/2$-subsets containing position one. Any subfamily in which no two distinct members have intersection $m/4$ has size at most
$$
 B_m=\sum_{i=0}^{m/4-1}\binom mi .
$$
Indeed, for each member $X$ use the polynomial over $\mathbb F_2$
$$
 P_X(y)=\prod_{i=0}^{r-1}\big(1+e_{2^i}(y|_X)\big),
 \qquad 2^r=m/4 ,
$$
with $e_k$ the elementary symmetric polynomial of degree $k$. On the indicator of $Y$ the $e_{2^i}$ value is bit $i$ of $|X\cap Y|$, by expanding $(1+t)^{|X\cap Y|}$ in characteristic two as a product of factors $1+t^{2^j}$ for its set bits. Thus $P_X$ tests divisibility by $m/4$. The intersection is positive, and in this subfamily divisibility holds exactly at $Y=X$. The evaluation matrix is the identity. Reducing powers on Boolean inputs, all these polynomials lie in the multilinear space of dimension $B_m$.

There are $\binom m{m/2}/2\ge2^{m-1}/(m+1)$ members in the full family, while $B_m\le 3^{m/4}(4/3)^m$ by the binomial expansion at $1/3$. The ratio is exponential in $m$ for large $m$. Group by the $q$ sums of test coefficients on a member, giving at most $(2md^C+1)^q$ classes. Under (1) some class exceeds $B_m$. Subtract the two indicators with intersection $m/4$ in it. For the finitely many smaller $m$, decrease $\eta_C$ until (1) allows only zero tests, when the vector exists directly.

## A switch preserving both lists of products

Write $q_f,q_t$ for the numbers of forward and transposed products. Suppose (1) holds for $q_f$ at $m=n$ and for $q_t$ at $m=4d/n$. Use the first list restricted to the $U_j$ to find a signed vector $\beta$ supported on a set $K$ of $n/2$ such columns. Use the second list on any $4d/n$ physical rows to obtain a signed vector $\alpha$ supported on a set $R$ of $2d/n$ rows. Extend both by zeros to their full axes. Then
$$
 \beta^\top v=0,\qquad \alpha^\top w=0
$$
for all respective queries.

Choose a subspace $D\subset E$ of size $n/2$ and $y_0\notin E$. Assign $K$ to $y_0+D$, and $R$ to $D^\perp$. These assignments fit since $|R|=d/|D|$. The latter subspace contains $0,h$. Give those labels to rows with $\alpha$ values $+1,-1$, respectively. On $R$ give the physical row $i$ labelled $p$ the sign $\alpha_i\chi_p(y_0)$. This gives positive row signs to both distinguished rows. Choose column signs on $K$ equal to $\beta$ there, complete the $a_j$ arbitrarily, and take $b=a$. Complete all unused labels and signs subject to the assignments above.

The resulting signed, permuted Walsh table $A$ equals $\alpha_i\beta_j$ on $R\times K$. Flip that rectangle, giving
$$
 B=A-2\alpha\beta^\top .
$$
This is a [Walsh switch](../kh-sprint-2026-12-19/h1/rounds.md). For one row inside $R$ and one outside, their character labels sum to a vector outside $D^\perp$, so their inner product restricted to $K$ vanishes. Other pairs have unchanged pointwise products. Thus $B$ is Hadamard, with exactly the same forward and transpose replies as $A$.

On $A$ both distinguished exponents equal $L+1$, giving $S(A)\ge3e/4>2$. On $B$ the linear terms are unchanged, and exactly half the pair products on each distinguished row have changed sign. Both exponents equal $L$, giving
$$
 S(B)\le \tfrac34(1+d^{-4}+2/d)<1.
$$
No joint decoder of the common replies can distinguish these cases. Take $n=2\sqrt d$ for powers of four $d\ge64$ to get the two-orientation bound. Take $n=d/4$ for forward products alone and $n=4$ for transposed products alone. The single-orientation order is sharp for the worst case. One product with successive powers of two on $\lfloor\log_2 d\rfloor$ positions and zeros elsewhere reads that many full columns or rows. Adding the sum of those powers and dividing by two gives the positive-sign bits. The coefficients are at most $d$.

## Adaptive measurements confined to a row

Set $n=d/4$ and fix the Walsh labelling publicly. Use positive row signs except for the row labelled zero, whose sign is $\sigma=\pm1$. Write $S_\sigma$ for the score. Flipping this row preserves its quadratic term and negates its linear term. Consequently
$$
 S_+-S_-=\frac{3}{4}(1-d^{-4})\sinh\rho .
$$
Only the report at row zero can change. Subtracting its two reports would approximate the displayed difference to error at most $1/5$. This distinguishes $\rho=1$ from $\rho=0$ since the two true values differ by more than $3/4$.

Take the sign vectors $a_X=2\,1_X-\mathbf1$ for all $n/2$-subsets containing position one. Run the row-zero procedure at both signs on $a=b=a_X$. For each dot product record separately its contributions from $U$ and $V$. The other contributions are public for a given $\sigma$, so these records determine every next choice and the report. Pad stopped paths to their worst-case depth $q$. Each contribution has at most $2nd^C+1$ values. There are at most $(2nd^C+1)^{4q}$ records for the two runs together.

If $q$ is smaller than a sufficiently small constant times $n/\log d$, the preceding counting argument puts two sets $X,Y$ with intersection $n/4$ in one record class. On the mixed input $a=a_X,b=a_Y$ the left and right contributions agree with that same record at every step, by induction on each path. Thus the two reports and their difference are unchanged, but $\rho$ has dropped from one to zero. This proves the separate-row bound.

In this last family a single forward product with joint decoding suffices. Use $v=\mathbf1+1_T$. Before multiplying row zero by $\sigma$, its response is at least $2|T|-(d-|T|)=d/2$. Its observed sign therefore gives $\sigma$. Undo this sign, apply the known inverse Walsh transform to all replies together and divide coordinatewise by $v$ to recover the column signs.

## Small check and scope

At $d=64,n=16$ use zero-based binary labels in natural order with $T=0,\ldots,31$, $U=32,\ldots,47$, $V=48,\ldots,63$, $K=32,\ldots,39$ and $R=0,8,\ldots,56$. For $t=(1,-1,-1,1)$ take $\beta|_K=(t,t)$ and $\alpha|_R=(t,-t)$. Use $y_0=32$, all unspecified signs positive and $b=a$. Each signed vector has zero sum and zero first moment on its physical indices. The original and switched tables therefore agree on the all-ones and index vectors in both orientations. Direct evaluation gives scores $2.05622927$ and $0.76692128$.

On the switch examples, a first product on $1_T$ locates the two distinguished rows. Two subsequent transposed products on their coordinate vectors read both rows. Omitting all other terms costs less than $3/(2d)$ in the scalar score on this family. Such feedback is outside the one-batch model. Whether adaptive bounded products suffice for general signing remains open.
