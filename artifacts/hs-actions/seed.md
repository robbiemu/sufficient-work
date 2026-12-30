# One affected row determines a repair below twice the minimum distance

Let $A,B$ be raw sign Hadamards of order $n$. We have scalar access to $A$ and a charged $\widetilde O(n)$ linear circuit for $B$, including its construction. Use the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement) and transposition as in [one-batch repair](repair.md). Write $m$ for the number of unequal cells. Suppose
$$
                0<m\le (2-1/q)n
$$
for a known integer $q\ge1$ at most polylogarithmic. Given **just the index of one affected row** or, by transposition, one affected column, recover the entire table as a circuit in deterministic $\widetilde O(n)$ work with three batches of scalar observations after getting $B$ and the index. In particular we get [exact products and the sharp shared mask](../kh-sprint-2026-12-19/h1/circuit.md) with the usual additional bank cost.

This strengthens the seeded branch of [adaptive repair](stability.md). It does not require per-line bounds, a known rectangle, or the positions of the remaining affected lines. It still needs a cheap prediction and a way to start. [Counting nearby tables](../kh-sprint-2026-12-19/h1/local.md) already gives cheap probes with free arithmetic even without the index.

## Why one row sees enough of the change

Use
$$
 D=(B-A)/2,\qquad X=DB^\top=-AD^\top,\qquad e_i=\|D_i\|_2^2.
$$
Then $D_{ij}=B_{ij}$ at changed positions and vanishes elsewhere,
$$
 |X_{ia}|\le\min(e_i,e_a),\qquad
 \sum_a X_{ia}^2=ne_i,\qquad XB=nD.
$$
In particular $m=\sum_a e_a\ge n$. Denote the smallest and largest **positive** degrees by $l,E$. Apply the squared identity to extremal rows, dividing by the respective degrees, and add. For $l\le u\le E$, $l/u+u/E\le1+l/E$ by $(u-l)(u-E)\le0$. Hence
$$
 2n\le\sum_{a:e_a>0} e_a(l/e_a+e_a/E)\le m(1+l/E),
 \qquad E/l\le m/(2n-m)\le2q.                                      \tag{1}
$$
Negating a row and a column for $n\ge2$ attains equality in the ratio bound, with $m=2n-2$.

Read the given row $p$. Compute $X_{p,:}$ using $B$ and put
$$
 I=\operatorname{supp}X_{p,:},\qquad s=n/|I|,\qquad
 H=DA^\top=-BD^\top,\qquad Y_{ij}=\sum_{a\in I}H_{ia}A_{aj}.
$$
An error in row $p$ gives $n\le\sum_{a\in I}e_a$, by $XB=nD$. All indices in $I$ are affected and $|I|l\le m$, hence $E\le4qs$. Now $HA=nD$ and $|H_{ia}|\le\min(e_i,e_a)$. For **every** affected cell, even if $i\notin I$,
$$
 |Y_{ij}|\ge n-\sum_{a\notin I} e_a\ge 2n-m\ge n/q.
 \qquad \sum_j Y_{ij}^2\le n^2e_i.                                  \tag{2}
$$
The second bound holds for every row by orthogonality. Even a partial sum therefore suffices if we can estimate it on the scale $n/q$ and find the large entries.

## Correlations transfer to the unknown table

Put $\epsilon=1/(2048q^2)$ and $t=\lceil16\epsilon^{-2}\ln(4n^2)\rceil$. Choose a multiset $\Pi$ of $t$ indices in $I$ to match the means of all $B_{aj}B_{ab}$ on $a\in I$ within $\epsilon$. This choice uses only the predictor and $I$.

Every actual column is a combination of the predicted columns with small sum of absolute coefficients. In fact $A=BU$ for $U=B^\top A/n=I_n-2B^\top D/n$. Since $B^\top D=-D^\top A$, the absolute column sums of $U$ are at most $1+2m/n\le5$. Consequently **the same sample** matches the means of all $A_{aj}A_{ab}$ within $25\epsilon$, by expansion in both factors. This works despite choosing $I$ from an observation of $A$.

For the charged construction apply the [centered panel argument](stability.md#choosing-rows-without-knowing-the-changes). For a sign product $r$ with mean $\mu$ use factors $1+\sigma\epsilon(r-\mu)/8$ for both signs $\sigma$. The potential sums the products of factors over pairs and signs. Bisect to keep its conditional average from increasing. A deviation of $\epsilon$ would give one term at least $\exp(t\epsilon^2/16)$ by $\ln(1+x)\ge x-x^2$ on $|x|\le1/2$, exceeding the initial $2n^2$ upper bound. Clear denominators by $8|I|/\epsilon$. The same packing computes conditional sums with $O(t\log(2nq))$ bits per residue, in $\widetilde O(n)$ work.

Read the rows $\Pi$ of $A$. For each measured row $a$ and every $i$ we know $H_{ia}$ and use it to define $V$ by
$$
 H_{ia}=(\langle B_i,A_a\rangle-n[i=a])/2,
 \qquad V_{ij}=\sum_{a\in\Pi}H_{ia} A_{aj}.                          \tag{3}
$$
Compute $H_{:,\Pi}$ by the predictor circuit and leave $V$ implicit. Expanding $H_{ia}=\sum_b D_{ib}A_{ab}$ gives
$$
 \left|V_{ij}/t-Y_{ij}/|I|\right|\le25\epsilon e_i\le s/(16q).        \tag{4}
$$

The choice of table on the right of (3) matters. Replace rows $B_0,B_1$ by $-B_1,B_0$. Then $m=n$, $I=\{0,1\}$ for either seed. The nonzero blocks of $2X/n$ and $2H/n$ are respectively
$\left(\begin{smallmatrix}1&1\\-1&1\end{smallmatrix}\right)$ and
$\left(\begin{smallmatrix}-1&1\\-1&-1\end{smallmatrix}\right)$.
Pairing $H$ directly with $B$ would give zero on every change.

## Reading only the candidates

Set $k=\lceil\log_2(2n)\rceil$. Bisect the columns for each row. Start with the full interval, descend only from a passing interval and pass an interval $J$ when
$$
               \sum_{j\in J} V_{ij}^{2k}\ge (3ts/(4q))^{2k}.
$$
Use cross multiplication. Equations (2) and (4) make every changed singleton pass, hence all its ancestors. Each passing interval has some $|V_{ij}|\ge 3ts/(4q\sqrt2)$, implying $|Y_{ij}|\ge n/(4q)$. The energy bound in (2) gives at most $16q^2 e_i$ passing intervals per row per depth, whether or not either child will pass.

For batches of up to $n$ requests $(i_r,J_r)$ at one depth, use one [Chinese remainder idempotent](../kh-sprint-2026-12-19/h1/crt.md#charged-construction-and-decoding) $P_r$ per request, with separate prime powers exceeding $2n(tn)^{2k}$. Compute
$$
 c_a=\sum_r P_r H_{i_r a},\quad h_j=\sum_{r:j\in J_r}P_r,\quad
              \sum_j h_j\left(\sum_{a\in\Pi}c_a A_{aj}\right)^{2k}.
$$
Use prefix sums of interval differences for $h$. The final integer reduces to the desired moment in each residue and is the only integer requiring decoding. The inputs to its powers have $\widetilde O(n)$ bits and so does the result since $k$ is logarithmic. Thus this takes $\widetilde O(n)$ charged operations per batch including setup and decoding. The number of batches is polylogarithmic by (2). The interval tests use only already measured rows. Read the passing singletons, get the predicted entries by [packed singleton queries](repair.md#extracting-the-two-lists), and patch the confirmed changes.

If $q$ is unknown, double from one. Abandon a trial if more than $32q^2 n$ intervals pass at any depth. Patch only confirmed changes including the first row. Test the patched circuit $C$ for orthogonality by packed squared Gram norms. If it passes, $C\ne B$ implies at least $n$ patches. Thus $\operatorname{dist}(C,A)<n$, forcing equality. The first $q$ meeting the promise succeeds if necessary. This version uses $O(1+\log q)$ batches of reads.

## Shape below three halves and two boundaries

For $m<3n/2$, the changes form disjoint rank-one rectangles of **equal area**, disjoint in both coordinates. Their number is one or even. This assertion is independent of the computational hypothesis.

Indeed, at a changed $(i,j)$ we have
$$
 \sum_a |D_{ij}X_{ia}-e_a B_{aj}|=m-n
$$
by the entry bounds and $XB=nD$. Two rows $i,i'$ changed at $j$ thus have $\|D_{ij}X_i-D_{i'j}X_{i'}\|_1\le2(m-n)<n$. Multiplication by $B/n$ gives an integral difference of peak less than one, so $D_{ij}D_i=D_{i'j}D_{i'}$. The supports are pairwise disjoint or identical, and identical supports have rows equal up to sign.

Also $XX^\top=X^\top X=nDD^\top$ by the two formulas for $X$. Thus $X$ commutes with $DD^\top$. Each rectangle gives one nonzero eigenvalue of $DD^\top$ equal to its area. For a given positive eigenvalue let $P$ be the orthogonal projector onto its eigenspace. Then $PX=XP$ and $D'=PD$ retains precisely the corresponding rectangles. The identity $X+X^\top=2DD^\top$ gives
$$
 D'B^\top+BD'^\top=2D'D'^\top .
$$
Thus $B-2D'$ is Hadamard and each area class requires at least $n$ changes. Since $m<2n$ there is only one class. For $r>1$ rectangles with common area $a$, restrict $X$ to that eigenspace. It is $aI+K$ with $K$ skew and $KK^\top=a(n-a)I$. As $0<a<n$, invertibility forces $r$ even.

* Cycling three rows gives $m=3n/2$ and three distinct changed supports of size $n/2$ meeting pairwise in $n/4$ cells each, since the symmetric difference of two is the third. This breaks the shape statement. The repair still works.
* At $m=2n$, negate two whole rows. The first seed gives $I=\{p\}$, so $Y$ vanishes on the other changed row. This breaks the margin proof. A single column would locate both rows in this example.

For a less symmetric test take the order-twelve predictor with hexadecimal rows, high bit first, zero denoting $+1$.

~~~text
010 02f c45 c8a d33 e3c 706 b09 95e a62 9a4 a97
~~~

Flip the four diagonal squares indexed by pairs $(0,1),(2,3),(4,5),(6,7)$. Both Grams are $12I$, and $m=16$. Seed zero gives $I=\{0,\ldots,5\}$. Row six lies outside, yet its restricted scores are $(0,0,-4,-4,4,4,8,8,0,0,0,0)$. The two changes attain the margin $2n-m$. Some clean scores are also nonzero.

[Exact checks](seed_check.py) exercise the inequalities and interval decisions on finite tables. The running time argument uses the charged constructions above.
