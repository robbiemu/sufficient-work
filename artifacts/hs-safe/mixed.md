# Compute an action that is sparse in two bases together

There is a way to handle some **dense** products as well. Let $A$ be any supplied order-$d$ raw sign Hadamard. Suppose the given real input $v$ admits
$$
                  v=A^\top x+e,\qquad
           |\operatorname{supp}x|,\ |\operatorname{supp}e|\le K.       \tag{1}
$$
Neither support nor any coefficient is supplied. For polylogarithmic $K$ there is a deterministic **charged near-linear** algorithm to find a representation and compute $Av=d x+A e$. The algorithm can check its own certificate. No promise is needed for correctness if we follow a failed trial with a scan. The cost guarantee uses (1).

For row sums this allows the all-ones vector to agree with a real combination of a few unknown rows off a few unknown columns. The product can have **no zero coordinates**. For example take a table with a row of ones apart from one minus. At $d>2$ all its sums are nonzero, yet $K=1$ suffices. This removes the need to name the special row or column in the [short certificate](../hs-structure/certificates.md#counting-tree-components). We do not assume that a general table has a short representation.

The [two-sided repair](repair.md) starts with two estimates allowing an exact row check. Here a full row need not reveal its coefficient in (1). Instead refit the known rows so every stage need only find **one more** significant row. This avoids dependence on the dynamic range of the coefficients. Take $K\ge1$ known and at most a fixed power of $\log(2d)$, and $d$ sufficiently large. The bounds are uniform for those $K$.

## Remove the known part without knowing the scale

Suppose $I$ is a set of at most $K$ already identified nonzero rows, read in full. Let $T$ be the remaining support of $x$ and $U=\|x_T\|_2$, both unknown. Set $h=2K+1$. Deterministically partition columns into $h$ groups so that for each group $B$ and $G_B=A_{I,B}A_{I,B}^\top$,
$$
                \|G_B-(d/h)I_{|I|}\|_F\le K\sqrt d .
$$
Indeed under independent uniform assignments the expected sum of the squares of these norms is at most $dK^2$ by adding variances of rank-one summands. Fix assignments one at a time, minimizing the conditional expectation. Store the sum of outer products of the unassigned columns and the current assigned matrices. For each group add the squared norm of its conditional mean difference and the remaining variances. The latter are independent of the current choice since every outer product has squared norm $|I|^2$. This costs $d\,\mathrm{poly}(K)$ work. For $I=\varnothing$ just start with zero prediction.

The eigenvalues are between $d/(2h)$ and $3d/(2h)$, and a diagonal entry gives $|B|\le 3d/(2h)$ for nonempty $I$. At least $K+1$ groups avoid the support of $e$. In each clean group least squares for $x_I$ from $v_B$ has Euclidean error at most $\sqrt{3K}\,U$, since the omitted signal is bounded by $\sqrt K U$ per column. Coordinatewise medians over all $h$ solutions give $z$ on $I$ with error in absolute sum at most $2K^{3/2}U$. This can use ordinary elimination. It is exact if $U=0$.

For a vector $w$ write $D(w)$ for the vector with its largest $K$ magnitudes set to zero, breaking ties by index. If $w=w_*+e$ with $e$ as in (1), then
$$
               \|D(w)-w_*\|_1\le 3K\|w_*\|_\infty.                  \tag{2}
$$
Indeed every retained magnitude is at most the clean maximum. The discarded $K$ slots each cost at most that maximum and the retained corruptions at most twice as much.

With $f=v-A_I^\top z$, refine to
$$
                    z'=z+A_I D(f)/d .
$$
Here $A_I$ contains the whole rows in $I$. Without contamination or trimming the correction would be exact by orthogonality. By (2) and $\|f-e\|_\infty\le3K^{3/2}U$,
$$
                 \|z'-x_I\|_1\le9 K^{7/2}U/d=o(U)                    \tag{3}
$$
when $U>0$. Form $g=v-A_I^\top z'$ and $R=\|D(g)\|_2/\sqrt d$. If $U=0$ then $R=0$ and the representation is complete. If $U>0$ then $R=(1+o(1))U$. Indeed $g-e$ has squared norm $d(U^2+\|x_I-z'\|_2^2)$ and maximum at most $2\sqrt K U$, so even losing $2K$ terms is negligible. For any additional row $i$ a full read gives
$$
             \widehat x_i=A_{i,:}D(g)/d,\qquad
              |\widehat x_i-x_i|\le 6 K^{3/2} U/d                    \tag{4}
$$
by (2) and orthogonality.

## Find one new nonzero row

Suppose $R>0$. The list $J$ of columns with $R/2\le |g_j|\le 3\sqrt K R$ has size at least $d/(32K)$ for large $d$. The clean columns carry at least $dR^2$, none exceeds the upper cutoff and the lower cutoff can lose at most $dR^2/4$. Put $\beta=1/(8\sqrt K)$, $L=\lceil\log_2(16d)\rceil$. Use the signed row experts and dummy of [basic repair](repair.md#one-stage), with uniform starting distribution. Keep $g,J$ fixed until finding a new row.

* Begin with the rows of $I$ disabled. At each update read every other still enabled row with current total probability above $\tau=1/(2^{24}K^2 L^3)$. If (4) has $|\widehat x_i|\ge R/(32K)$, then $x_i\ne0$. Add that row to $I$ and restart with the refit. Otherwise disable this row for this search. By (4) all disabled rows from $T$ together have absolute mass at most $R/16$ for large $d$.
* Take one previously unused column $j$ of $J$ on which the signed bias of enabled rows is at most $\beta/2$ in magnitude. Read it in full. Pay each enabled signed expert $\sigma A_{ij}\operatorname{sign}(g_j)$ and all others zero. Multiply weights by the exponential of this payoff times $\beta/4$, then normalize.

Place comparison mass $|x_i|/(2\sqrt K R)$ on the appropriate sign of each row of $T$, with the rest on the dummy. It fits since $R=(1+o(1))U$. On a clean column its payoff is at least $\beta$ by (3), the lower cutoff and the mass lost to disabling. At most $K$ used columns are corrupt. The [log-weight bound](repair.md#why-there-are-few-iterations) gives for every prefix of $m$ updates
$$
                  m\beta^2/16\le\ln(2d+1)+K\beta/2 .
$$
In particular fewer than $2^{14}K(L+K)$ updates can occur before finding a new row. This costs only polylogarithmically many positions of $J$.

To find a column use [the decreasing-weight groups](repair.md#find-informative-columns-without-reading-the-matrix) for the enabled row probabilities with the new $\tau,\beta$. Group upper bounds are $u=\tau,\tau/2,\ldots$ down to the ignored cutoff $\beta/(8d)$, using at most $2L$ groups. For each, allow $\lceil64 L^2 d u/\beta^2\rceil$ failures of the contribution limit $\beta/(8L)$. The total allowance is at most $2L+128L^2 d\tau/\beta^2<d/(128K)$ for large $d$. Start with one more column than this sum, so one survives the successive rectangular tests. The same calculation charges $\widetilde O(dK)$ per search for a column, plus $O(d/\tau)$ for the full rows.

## Finish and verify

For each of at most $K$ additions the fit and search cost $d\,\mathrm{poly}(K,L)$, including all arithmetic and setup. When $R=0$ check $e'=v-A_I^\top z'$ has support at most $K$ and compute $d z'+A e'$ by reading the indicated columns, extending $z'$ by zero off $I$. This is an exact certificate even if the promise was absent. Abort to a scan on failure of a fit, list bound, update bound or certificate, or if a further row is needed when $|I|=K$. A successful fit also supplies the certificate directly whenever its residual is supported on at most $K$ sites. Doubling $K$ from one after a failed budget, using the same certificate test each time and scanning by $K=d$ if necessary, removes the need for an advance bound. Small orders may always be scanned.

There are limits to this representation. Even with $A$ known, if $2K<d$ the vectors in (1) lie in a finite union of proper linear subspaces. For the particular all-ones target, dividing through by a random signing of the columns reduces the question to membership of a uniform sign vector in that union. Each span has dimension at most $2K$ and contains at most $2^{2K}$ sign vectors by projection to pivot coordinates. There are at most $(d+1)^{2K}$ choices of the two supports. Thus for polylogarithmic $K$ at most a vanishing fraction of those signed tables admit this explanation. The example with one minus is a genuine charged saving on dense outputs, not a general cost bound for exact sums.
