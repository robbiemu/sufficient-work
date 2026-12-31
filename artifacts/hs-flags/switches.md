# Searching for a switch through correlations on subsets of columns

Let $B$ be a supplied raw sign Hadamard of order $n\ge4$ a power of four. Accept if its row sums are all $\sqrt n$. The [alternative](rounds.md#actually-locating-the-switch) is a switch of a rank-one rectangle of area $n$ in some regular table, changing the sums. Its $a$ affected rows and $b$ affected columns satisfy $ab=n$. Neither the center nor a layout is given. Write $L=\lceil\log_2(2n)\rceil$.

## Results

Define a parameter of **any** sign Hadamard by
$$
 K(B)=\max_{\varnothing\ne D\subseteq[n]}
       \frac1{n|D|}\sum_i\max_{r\ne i}
             \left|\sum_{j\in D}B_{ij}B_{rj}\right|^2.                \tag{1}
$$
Each row can choose its own partner. The subset $D$ must be common. No estimate of (1) is needed by the algorithm.

* **Without a seed.** For a given $1\le h\le n$, accept every regular input and recover both supports on every alternative with $a\le h$, in deterministic
$$
                  O\big(\min\{n^2,\,n K(B)h^3L^4\}\big)
$$
scalar probes including setup. Computation between probes can be unlimited. Transposing gives the other orientation. Trying both with doubling $h$ gives an unrestricted test, with cost on a switched input at most
$$
 O\big(\min\{n^2,\, n L^4\min(K(B)a^3, K(B^\top)b^3)\}\big)
$$
by interleaving the two searches probe by probe. On a regular input one can stop after the **given** bound on the smaller side, paying for both orientations at that bound. Without any such bound the regular path can still cost $n^2$.
* **From one abnormal row.** Given just its index, recover both supports in deterministic $O(\min\{n^2,n a^4 L^5\})$ probes **and** [charged work](../kh-sprint-2026-12-19/h1/scan.md#statement), regardless of (1). The value $a$ need not be given. Transpose for an abnormal column. The [earlier repair](../hs-actions/seed.md) used a fast known center. Here obtaining the first abnormal line is a separate problem.

In either case the supports give both complete sum vectors and specify how to restore the center at any address. These bounds do not settle unrestricted [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). The first saves a polynomial factor over scanning when $K(B)h^3\le n^{1-\delta}$ for fixed $\delta>0$. In particular a hard instance with a small switched side needs simultaneous correlation on many pairs.

## What the parameter measures

One has $1\le K\le n/2$ by taking a singleton and using the balance of each pair product, whose sum on $D$ is bounded by $\min(|D|,n-|D|)$. If the absolute average of the product of **any four distinct rows** is at most $\rho$, then
$$
                            K\le 2+n\rho .
$$
For a fixed $D$ choose a maximizing partner per row. The resulting $n$ product rows, scaled by $1/\sqrt n$, have a Gram matrix with absolute row sums at most $2+n\rho$. At most one other row repeats the unordered pair. Pairs sharing just one index give zero and disjoint pairs cost at most $\rho$. Apply the squared operator norm bound to $1_D$.

More specifically, if $K\ge M$, some $D$ has $|D|\ge M$ and at least $M/2$ rows have a partner giving absolute sum at least $\sqrt{M|D|/2}$ on $D$. Indeed the smaller contributions cost at most $nM|D|/2$ in (1)'s numerator and each larger one costs at most $|D|^2$. Each fixed partner can serve at most $2n/M$ such rows by Parseval. Greedily taking disjoint pairs thus retains $\Omega(M^2/n)$ of them.

A switch in a regular center $A$ obeys
$$
                        |\sqrt{K(A)}-\sqrt{K(B)}|\le2.              \tag{2}
$$
Write $I,J$ for its supports and $uv^\top$ for the original signs there, extended by zero. A pair product changes only if exactly one row is switched. For fixed $i$ the change of its sum on $D$ against any partner is at most $2|\sum_{j\in D\cap J} A_{ij}v_j|$. For $i\in I$ this bound is $2|D\cap J|$. The squares of the bounds sum to $4n|D\cap J|$. Use the Euclidean triangle inequality in (1). The same proof works after transposition.

For instance, at every sufficiently large power of four, the [partial spread estimate](../kh-sprint-2026-12-19/h1/spread.md#a-sign-table-with-small-four-column-sums) ([review](../../records/52758942-6207-4d41-9d5c-293326e1eb0b.md)) supplies symmetric regular centers with $\rho=O(n^{-1/2}L^2)$. Their direction signs sum to one, giving row sums $\sqrt n$. On these and their switched neighbors (2) gives $K=O(\sqrt n\,L^2)$ on both axes. Thus even without any information about that construction the fixed two-row test costs $O(n^{3/2} L^6)$ probes there. This is an illustration of the parameter, without an optimality claim on that family.

## A column panel

Use all unordered row pairs $e=\{i,r\}$, or just the pairs touching one specified row. Put $G_{ej}=B_{ij}B_{rj}$. For an integer $s\ge1$ we will select a multiset of
$$
 t=128s^2L,\qquad
 j_1,\ldots,j_t,\qquad
 \left|\frac1t\sum_{\ell=1}^t G_{e,j_\ell}\right|\le\frac{3}{4s}
                       \quad\text{for every included pair}.        \tag{3}
$$
In the specified-row version an extra test may forbid $f\le n/(8s)$ columns and cost $O(c)$ per test with $1\le c\le n$ and $cf=O(n)$.

Take $\eta=1/(2s)$ and $\gamma=1/(8s)$. Start weights $W_{e,\sigma}=1$ for both signs $\sigma$ at every included pair. Let $P$ be their total, $w_e=(W_{e,+}-W_{e,-})/P$. At each choice find a permitted column with
$$
                    z_j=\sum_e w_e G_{ej}\le\eta .
$$
Read that column fully and multiply each weight by $1+\sigma\gamma G_{ej}$. Then $P$ increases by a factor at most $1+\gamma\eta$. Since $P$ starts at most $n^2$ and $\ln(1+x)\ge x-x^2$ for $|x|\le1/2$, each signed average in (3) is at most
$$
                  \eta+\gamma+\frac{\ln(n^2)}{\gamma t}
                       \le\frac{3}{4s}.
$$
The issue is finding these columns without scanning the table.

### Keeping an order for several choices

For all pairs, use blocks of $s$ consecutive choices. For one specified row use blocks of one choice and store that row first. Let $\kappa=K(B)$ in the first version and $\kappa=1$ in the second. At the start of a block put $m_e=(W_{e,+}+W_{e,-})/P$ and keep these masses fixed until its end. Throughout the block
$$
                     |w_e|\le2m_e,\qquad |\Delta w_e|\le6\gamma m_e
$$
where $\Delta$ is a single step. Indeed each normalized weight changes by a factor between $1-3\gamma$ and $1+3\gamma$, and $(1+3\gamma)^s<2$.

Order rows by decreasing incident mass $\sum_{e\ni r}m_e$. For the specified-row version put the specified row first. The mass incident to any row outside a prefix of length $k\ge1$ is at most $2/k$. A prefix score uses just edges with both endpoints in the prefix.

For any subset $F$ of edges missing from this prefix score, any $|q_e|\le\zeta m_e$ and any column set $D$,
$$
 \left|\sum_{j\in D}\sum_{e\in F} q_e G_{ej}\right|
                \le \zeta \sqrt{2\kappa n |D|/k}.                  \tag{4}
$$
Assign each edge in $F$ to one endpoint outside the prefix. Assigned masses sum to at most one and each is at most $2/k$. Apply Cauchy–Schwarz to these masses and the row maxima in (1). With a single specified row the partners of the outside rows are fixed, and those product rows are orthogonal. Their squared sums on $D$ total at most $n|D|$, giving (4) with $\kappa=1$.

### Finding a permitted column

Use prefix lengths $k_\ell=2^\ell$ through $n$. In one trial choose a starting prefix. Scan columns in index order, reading successive prefixes from this starting length and rejecting at the first prefix where the partial score exceeds
$$
                        \eta/2+\ell\eta/(4L).
$$
Before the first inspected prefix of length at least $c$, if applicable, perform the extra test and reject a forbidden column. Return the first column that passes everything. Its full score is at most $\eta$.

A trial must succeed by starting length
$$
                   k_*=\min(n,\operatorname{pow2ceil}(1024\kappa/\eta^2)).
$$
Indeed suppose every column fails in a trial starting there. Let $D_\ell$ be the columns first rejected by prefix $\ell$. At least $(1-\eta/4)n$ columns fail a prefix. The sum of their full scores is at least $\eta/2$ times their number minus the sum of the absolute aggregate tails. By (4) with $\zeta=2$ and Cauchy–Schwarz, the latter sum is at most
$$
     2\sqrt{2\kappa n}\sum_{k_\ell<n}\sqrt{|D_\ell|/k_\ell}
                  \le4 n\sqrt{\kappa/k_*}\le\eta n/8
$$
when $k_*<n$, and zero otherwise. Even allowing $-1$ per extra-test rejection the total score would be positive, contradicting balance of all $G_e$. With one specified row start at $k_*$ directly. For all pairs try starting lengths $1,2,4,\ldots$ until successful, without knowing $\kappa$.

### Charging repeated searches

Cache the signs read within a block of choices. All probes through length $k_*$ cost at most $nk_*$. For $k_\ell>k_*$ let $D$ be the columns ever rejected at this length in the block, including failed trials. At one such rejection per column the preceding prefix passed. Thus the chunk of newly included edges contributes more than $\eta/(4L)$ on that column. Its coefficients may come from **different steps of the block**.

To sum the chunk contributions over $D$, take the starting coefficients on all of $D$. For each subsequent update add its coefficient differences on just the subset of $D$ whose chosen rejection came after that update. Apply (4) with $k=k_\ell/2$ and respectively $\zeta=1$ and $\zeta=6\gamma$. Therefore
$$
 \frac{\eta}{4L}|D|
      \le (1+6s\gamma)\sqrt{4\kappa n|D|/k_\ell},
 \qquad
                   k_\ell |D|\le256 \kappa n L^2/\eta^2 .
$$
Summing over lengths charges every prefix read ending in a rejection, since the order is fixed. The at most $s$ successes add $ns$. The total per block is $O(n\kappa s^2 L^3)$. There are $t/s$ blocks for all pairs, giving **$O(n K(B)s^3 L^4)$ probes**. Computing all the pair weights is uncharged here.

For one specified row there is one trial per choice. Each prefix rejection costs $O(k_\ell)$ work including any earlier extra test, since that test waited until the prefix budget reached $c$. Each extra-test rejection costs $O(c)$ total, adding $O(cf)$ per choice. Prefix scores use a linear sum over the partners of the specified row. Sorting and updating the weights also fit the bound for one choice. With $t$ choices this costs **$O(ns^4L^4)$ charged work and probes** in exact arithmetic.

## Using the panels

For any $i\in I$, write $g_{rj}=B_{ij}B_{rj}$, including $g_{ij}=1$. By the [switch identities](rounds.md#actually-locating-the-switch), $B^\top u=-a v$, and the abnormal lines are exactly $I,J$. Hence
$$
                    \sum_{r\in I}u_i u_r g_{rj}=a\,1_{j\in J}.       \tag{5}
$$

**No seed.** Use all pairs with $s=2h$. If $a\le h$, averaging (5) shows that the fraction $p$ of selected columns in $J$ satisfies
$$
              ap\ge 1-(a-1)3/(8h),\qquad p>1/(2h).
$$
Identify these columns by their abnormal sums. Take their signs $\operatorname{sgn}(\sqrt n-(B^\top\mathbf1)_j)$, equal to $v_j$ up to one common sign. On each row compute the signed sum of its entries on the selected abnormal columns, with multiplicity, divided by $t$. Its magnitude on $I$ is $p$. Outside $I$ it is at most $3/(8h)$, since $v_j=-\sum_{r\in I}u_rB_{rj}/a$ for every $j$, and (3) applies to each product with that outside row.

Thus if there is an abnormal column, retain all rows attaining magnitude $p$. This always includes $I$ and for $a\le h$ it equals $I$. If more than $h$ rows remain, increase $h$ in the unrestricted search. Otherwise read the retained rows and find $I$ by their sums. Equation (5) now gives $J$ using the relative row signs read on any abnormal column. This last step costs $O(nh)$. If no abnormal column is found, accept under the bounded promise or continue doubling in the unrestricted search. Rejection always uses a genuinely abnormal line. The two orientations can stop as soon as one has recovered the switch. Cap every search at a full scan, which also handles $n=1$.

**One abnormal row $i$ given.** Use the specified-row panel with $s=1,2,4,\ldots$ until finding an abnormal column $j_*$. At $s=a$ the average left side of (5) is at least $1-(a-1)3/(4a)>0$. A hit gives
$$
 a=\sqrt n\,
      \frac{|(B^\top\mathbf1)_{j_*}-\sqrt n|}
           {|(B\mathbf1)_i-\sqrt n|}
$$
by the switch identities. Put $p_r=g_{r,j_*}$ and start with all rows in $C$. While $|C|>32a$ use a fresh specified-row panel at $s=a$, forbidding columns satisfying
$$
                          \sum_{r\in C}p_r g_{rj}>|C|/2 .
$$
The squares of these sums total $n|C|$. There are at most $4n/|C|<n/(8a)$ forbidden columns and a test costs $O(|C|)$. An abnormal permitted column exists in the panel by (5). Retain only the rows of $C$ with $g_{rj}=p_r$. All of $I$ remain and the size falls by a factor at most $3/4$. Read the final $O(a)$ rows and finish as above. Doubling and shrinking cost $O(L)$ panels.

## Example and limits

In $R_{256}=R_4^{\otimes4}$, $R_4=\mathbf1\mathbf1^\top-2I$, exchange and negate rows 0 and 1. The switched columns are exactly those whose low base-four digit is 2 or 3. Take $i=0$, $j_*=2$. With all rows in $C$ only column 2 is forbidden. Using column 3 keeps the 128 rows whose low digit is 0 or 1. Now precisely columns 2 and 3 are forbidden. Using column 6 keeps the 64 rows whose next digit is also 0 or 1. Both affected rows remain. This illustrates admissible choices, without prescribing which columns the selection rule returns.

Here $K(R_{256})=128$. Pair each row with the one differing by a low-bit toggle. All pair products are constant up to sign on the same 128 columns. This attains the upper bound in (1). Even large $K$ can therefore occur on [easily learned layouts](hidden.md). Exchanging two rows without negating them illustrates a different boundary, since neither line test can see a sum-preserving switch.

For small switched sides, a next question is whether the many correlated pairs forced by large $K$ can themselves be used to learn a panel. The estimate from (1) permits each row a different partner and gives no algorithm for locating the common subset.

To check the example, run the following with Python 3. It checks the supports and permitted splits, without running the asymptotic panel construction.

~~~sh
python3 -B - <<'PY'
R = range(256)
A = [[(-1)**sum(((i>>k)&3)==((j>>k)&3) for k in (0,2,4,6))
      for j in R] for i in R]
B = [[-x for x in row] for row in (A[1],A[0])] + A[2:]
I = {i for i in R if sum(B[i]) != 16}
J = {j for j,c in enumerate(zip(*B)) if sum(c) != 16}
assert I == {0,1} and J == {j for j in R if j%4 in (2,3)}
C = set(R)
def g(i,j):
    return B[0][j]*B[i][j]
for k,expected in [(3,{2}),(6,{2,3})]:
    F = {j for j in R if 2*sum(g(i,2)*g(i,j) for i in C)>len(C)}
    assert F == expected and k in J-F
    C = {i for i in C if g(i,2)==g(i,k)}
    assert I <= C
    print(len(C))
PY
~~~
