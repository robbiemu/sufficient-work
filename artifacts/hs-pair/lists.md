# The price of asking for a list of acceptable rows

This experiment grants **all scalar entries** of an arbitrary raw $t$ by $t$ sign Hadamard $A$ on demand. It concerns two natural implementations of the candidate search in [the squared profile test](balanced.md). Take a prescribed balanced $D$, $C=ADA^\top/t$, $T_{iy}=C_{iy}^2$. Use the *same* positive weights $p$ for both inputs. Define
$$
                   f(Y)=p_Y+p^\top T e_Y,\qquad
                   \mu=\operatorname{avg}_Y f(Y)=2\sum_y p_y/t.
$$
All weights below take just two public values. Write $I(n)$ for worst-case deterministic scalar depth of identifying an arbitrary labelled raw order-$n$ Hadamard. Allow unrestricted computation between reads. Each of the following tasks, **on its own**, is equivalent in near-linear feasibility across dyadic orders to identification.

1. In a prescribed partition into equal consecutive pieces, choose one piece on which the **mean** of $f$ is at most twice $\mu$. Only the piece is returned, with no estimates or certificates. It suffices to require this at $t=512n^3$, piece size $n$. A rule that repeatedly chooses the half of smaller mean would in particular meet this requirement. Even a factor 8 suffices for the reduction.
2. Choose one row minimizing $f$, even with a relative tolerance of $1/t$ above the minimum. Here $t=8n$ suffices.

In each case, identification directly gives an algorithm. The converse is a probe reduction. Neither task is required of an HS selector. In particular the second task is more demanding than finding **one** row at $(1+\eta)\mu$ for inverse-logarithmic $\eta$. These reductions do not assert a separation between identification and exact row sums.

## One piece of acceptable mean

Let $m=256n^2$, $t=2mn$. Use the [two-slice construction](action.md) with row addresses $(a,i,y)$ and column addresses $(j,b,x)$ of sizes $m,2,n$. Write $W_m$ for raw Walsh. At each $j$ use **independent arbitrary** raw order-$n$ sign Hadamards $P_{j,0}=P_j,P_{j,1}=Q_j$. Then
$
 A[(a,i,y),(j,b,x)]=W_m[a,j](-1)^{ib}P_{j,i}[y,x],\qquad
 D(j,b,x)=(-1)^b .
$
Orthogonality follows by summing over $b,x,j$ in that order. A single fixed column permutation puts the signs on any prescribed balanced pattern.

In each piece fix $(a,i)$ and vary $y$. Take $R=\{(0,i,y)\}$ and $p=1_R+t^{-1}\mathbf1$. Thus $\mu=2/m+2/t=(2+1/n)/m$. The piece at $a=0$ already pays one in its first summand, so any acceptable piece has $a\ne0$.

Answer reads on $P_j=Q_j$ by one private table for each $j$. On this diagonal $C$ just exchanges the two $i$-slices. Every piece with $a\ne0$ has constant cost $2/t$. Suppose the algorithm stops with $a\ne0$ while at least $m/2$ private tables each have two distinct survivors. Among these choose at least $m/4$ with a common sign of $W_m[a,j]$. Replace each such diagonal pair by its two distinct survivors. Leave every other pair equal. The replies persist even when reads were adaptive and there is no need to know which piece will be returned before issuing the replies.

For the selected $i$ put $U_j=Q_jP_j^\top/n$ or its transpose, with the orientation chosen to act from $i$ to the opposite slice. The submatrix of $C$ from this piece to $R$, dropping the zero half, is
$$
                       Z=\frac1m\sum_j W_m[a,j]U_j .
$$
For $h_{jy}$ the Hamming distance of the two rows $y$ of $P_j,Q_j$, each diagonal entry of $U_j$ is $1-2h_{jy}/n$. The constant part sums to zero by $a\ne0$. All nonzero changes have the same sign.

Two different order-$n$ sign Hadamards differ in at least $n$ entries. Indeed let $s$ be the smallest positive row distance and $r$ the number of rows changed. The half-difference $v$ on such a row has squared norm $s$. Its transform by the first Hadamard is supported on changed rows by orthogonality to unchanged rows, and every entry has magnitude at most $s$. Thus $ns\le rs^2$ and the total distance is at least $rs\ge n$.

Consequently
$$
  \sum_y |Z_{yy}|=\frac2{mn}\sum_{j,y}h_{jy}\ge\frac12,\qquad
  \operatorname{avg}_{Y\text{ in piece}} f(Y)
       \ge\|Z\|_F^2/n\ge 1/(4n^2)>8\mu .
$$
Thus more than half the private tables must be identified at termination. In each private decision tree choose a consistent answer that lowers optimal remaining identification depth by at most one, possible by the decision-tree recurrence. Every probe costs at most one private read. If $Q(t)$ is the worst-case depth this gives
$$
                              (m/2)I(n)\le Q(2mn).
$$
This is a lower bound on the decision of **which piece to keep**. The selector never has to estimate a single mean.

### Fixing a prefix while leaving the remaining row bits random

At large $n$ instead take $m=\operatorname{pow2ceil}(n^2\log_2^2(2n))$, $t=2mn$ and $B,d$ as in [the original pair](profile.md), so $B$ is the least power of two at least $t\log_2^6(2t)$, $d=Bt$ and $\lambda_2=\sqrt{2\ln(8d)}$. In each block select one of the prescribed pieces deterministically, then choose a row **uniformly and independently** inside each selected piece. Require, for every input, probability at least $1/2$ that the resulting rows permit the sharp peak with suitable outer phases. It is enough for the lower bound to copy the chosen row on just one of the two classes, allowing unrestricted signs elsewhere. The phases and free signs can depend on the random choices and even the entire table.

Near-linear deterministic **setup** for this task is again equivalent to identification. In particular this leaves only the last $\log_2 n$ bits of each row label random, after a deterministic choice of all higher bits. We do not impose costs on finding the final signs here.

Run the diagonal adversary on all $Bm$ private tables. In every block with at least $m/2$ unsettled, if $a\ne0$ make the preceding replacement. The average of $F_b(Y)=1_R(Y)+\|1_R C e_Y\|^2$ on the chosen piece is then at least $1/(4n^2)$. If $a=0$ the same holds from $1_R(Y)$. Copying on just one class forces the sum of the two squared energies on $R$ to be at least $F_b(Y)/2$ in units of $t$, by zero diagonal and the parallelogram identity. Indeed the half-sum or half-difference isolates $(e_Y\pm C e_Y)/2$, whose two terms remain orthogonal on $R$. Parseval in the outer Walsh transform bounds the total of the two energies over blocks by $2|R|B\lambda_2^2/t=2B\lambda_2^2/m$.

If at least $B/2$ blocks remain so unsettled, the sum on them of $F_b(Y)$ has mean at least $B/(8n^2)$, exceeding $4B\lambda_2^2/m$ by a diverging factor. Each summand is in $[0,2]$, so independence bounds the variance by twice the mean. By Chebyshev the probability of a feasible choice tends to zero. Therefore at least $Bm/4$ private tables must have been identified, giving a charge of $\Omega(Bm I(n))$ probes. An unrestricted selector can commit to actual rows without retaining a whole piece.

To see feasibility after identification, take arbitrary inners, put $K=B/t$ and $\eta=1/(16\lceil\log_2(8d)\rceil)$. Copy whole rows. A choice $Y$ in a block contributes $e_Y$ and $T e_Y$ to the two load vectors of squared coefficients in units of $t$. Keep cumulative **expected** loads $s$ under the independent uniform choices inside the pieces so far. In the next block choose a piece minimizing the expected increment weighted by $e^{\eta s}$ coordinatewise. This minimum is at most the current weight sum divided by $t$ by double stochasticity. The expected increments are in $[0,1]$, so $e^{\eta u}\le1+\eta(1+\eta)u$ shows that each final expected load is at most
$$
                 (1+\eta)K+\ln(2t)/\eta\le(1+2\eta)K
$$
eventually. For the actual random load $L$ of a coordinate and $\gamma=\eta/2$, independence and the same exponential inequality give $\ln\mathbb E e^{\gamma L}\le \gamma(1+\gamma)(1+2\eta)K\le\gamma(1+3\eta)K$. The probability that any load exceeds $(1+4\eta)K$ is at most $2t\exp(-\eta^2 K/2)=o(1)$. On the complementary event the ordinary Walsh selector meets the sharp peak as in [the squared profile test](balanced.md). Alternatively fair independent outer phases have probability of any violation at most $4d\exp(-\ln(8d)/(1+4\eta))<1$. This proves existence of suitable phases.

Requiring success on **every** remaining row choice would be too strong. With identical inners $T$ may just exchange the $i$-slices, and within each piece an adversary can force the same last coordinate $y$ in every block. For copies on a single class, the same two-channel energy bound on the set of rows with that $y$ is already incompatible with the peak.

## Minimizing over single rows

For completeness, the following obstruction uses only one private table per group and does not ask for a full piece. Use two groups $g=0,1$ with the preceding layout at $m=2$ in each. Set $P_0=Q_0=W_n$ and $P_1=L_g$, $Q_1=M_g$ in group $g$, for an independent private pair $L_g,M_g$. Combine the two raw order-$4n$ matrices $A_g$ into
$$
                      A[(g,r),(l,j)]=(-1)^{gl} A_g[r,j].
$$
This has order $t=8n$ and is Hadamard by summing over $l$. Repeat $D$ across the extra bit so that $C$ is block diagonal in $g$. Let $p_{g,a,i,y}=1+1_{a=i}$.

If the two private tables in a group agree, then $f=3$ everywhere in that group, since $C$ exchanges the $i$ bits. Otherwise at the candidate $a=0,i=1,y$ the squared norm transferred to $a=1$ in the opposite slice is
$$
                \|(I-U_1)e_y/2\|^2=h_{1y}/n .
$$
This uses orthogonality of $U_1$ and its diagonal $1-2h_{1y}/n$. The opposite slice at $a=1$ has weight one instead of two, so $f=3-h_{1y}/n$. In particular some candidate costs at most $3-1/n$.

On the all-equal transcript, take any returned row. If the **other** group still has two private survivors, split just its pair. The chosen cost remains three while $(1+1/t)(3-1/n)<3$. The depth adversary therefore forces at least $I(n)$ reads. This proof cannot substitute the threshold $(1+\eta)\mu$ for a near-minimum. Here $\mu=3$ throughout and the row left untouched by the change still attains the mean.

## A small calculation

Use the order-four Walsh matrix for every private table, and as its alternative flip one column. This changes four entries, one per row. For the first argument take $m=8$ as a proxy, $a=1$ and change $Q_j$ at two modes with $W_m[1,j]=1$. Each diagonal of $Z$ is $-1/8$, so the diagonal absolute sum is $1/2$ as in the bound. The proxy does not meet the asymptotic ratio of $m$ to $n^2$. In the second argument the altered group has $f=11/4$ on $a=0,i=1$, and the unchanged group has value three.

~~~sh
python3 -B - <<'PY'
def W(x,y):
    return (-1)**((x & y).bit_count() % 2)
def check(m, changed):
    n=4
    t=2*m*n
    labels=[(a,i,y) for a in range(m) for i in range(2) for y in range(n)]
    A=[[W(a,j)*W(i,b)*W(y,x)*(-1 if i==1 and j in changed and x==0 else 1)
        for j,b,x in labels] for a,i,y in labels]
    C=[[sum(a*b*((-1)**i) for a,b,(_,i,_) in zip(r,s,labels))
        for s in A] for r in A]  # numerator t C
    assert all(sum(v*v for v in r)==t*t for r in C)
    if m==8:
        Z=[C[labels.index((0,1,y))][labels.index((1,0,y))] for y in range(n)]
        assert Z==[-t//8]*n
    else:
        p=[1+(a==i) for a,i,y in labels]
        for k,(a,i,y) in enumerate(labels):
            if (a,i)==(0,1):
                score=p[k]*t*t+sum(w*v*v for w,v in zip(p,C[k]))
                assert 4*score==(11 if changed else 12)*t*t
check(8,{0,2})
check(2,{1})
check(2,set())
print("Piece diagonal and both minima witnesses checked")
PY
~~~

## Even a freely chosen polynomial list forces identification

This strengthens the piece obstruction above. **There is no prescribed grouping of candidate rows.** The selector can choose its entire list after seeing the answers. The ingredient is a row permutation inside each private table that depends on the outer row address while preserving orthogonality. A repeated alignment then uses the rows covered by *whatever list was returned*.

Fix $0<\epsilon<1/2$. On dyadic $t$ take any prescribed integer length
$$
                       t^\epsilon\le K(t)\le t^{1-\epsilon}.
$$
The following are equivalent in deterministic **scalar probes** with unrestricted computation between reads, across dyadic orders.

* Identify an arbitrary labelled raw sign Hadamard at near-linear depth.
* For an arbitrary raw sign Hadamard $A$, one prescribed balanced $D$, $C=ADA^\top/t$, $T_{iy}=C_{iy}^2$ and positive weights $p$, choose **any** $K(t)$ distinct rows with average $f(Y)=p_Y+p^\top T e_Y$ at most twice the uniform mean, at near-linear depth. Two public weight values suffice in the lower bound.

The factor two can be any fixed constant greater than or equal to one. In particular a procedure producing polynomially many distinct candidates **each** passing the near-mean test would already have this consequence, by taking a sublist.

Here is a second equivalent task at the **final HS peak**, with no weights. Use arbitrary aligned inners, $B$ the next power of two at least $t\log_2^6(2t)$, $d=Bt$ and the prescribed flat pair with half disagreement per block. In deterministic $\widetilde O(d)$ probes choose a list of $K(t)$ distinct rows separately for each block. On choosing one row uniformly and independently from each list, require probability at least $1/2$ that copying the rows permits the sharp peak with some outer block signs. It suffices for this implication even to require a copy on just one of the classes per block with arbitrary signs elsewhere. The remaining signs need not be found. Only the setup is charged and the lists can depend jointly on all the observations. Independence can be weakened to pairwise independence in the lower bound.

**Limits.** A single row per block might suffice for a selector. The argument requires many distinct candidates. Lists of length $t$ are also outside the obstruction. Indeed the whole list has exactly the right local mean and the independent uniform draws work with high probability. Randomized search that probes the table *after* drawing a proposed row to decide whether to keep it is a different task. This result does not force identification from HS itself or separate identification from arbitrary exact row sums. The list theorem applies at all sufficiently large orders.

### Direct upper bounds after identification

Take the $K$ cheapest rows for the local test. For the final test use the same exponential argument as in the piece calculation above, now taking the $K$ lowest weighted increments in a block as its list. The average is at most the uniform mean, and every conditional increment is again in $[0,1]$. Thus uniform independent row draws permit the sharp peak with probability $1-o(1)$.

### A layout mixing the row labels

Let $n$ run over sufficiently large powers of two. Fix an integer $L\ge4/\epsilon$, and put
$$
                  m=n^L,\qquad t=2mn,\qquad K=K(t).
$$
Then $K\ge n$ and
$$
                       \frac{m}{n^3 K}\ge 2^{\epsilon-1}n^{\epsilon(L+1)-4}
                                   \gg\log t.                     \tag{3}
$$
Use the binary field of size $m$ for $a,j$. Choose a nonzero binary linear form $\tau$ and a linear surjection $\phi$ onto the binary space of size $n$, with $\tau$ independent of the component forms of $\phi$. Write $\chi(a,j)=(-1)^{\tau(aj)}$. At a position $j$ use any permutation $\rho_j$ of the $n$ row labels. Take independent raw order-$n$ sign Hadamards $P_{j,0},P_{j,1}$ and form
$$
     A[(a,i,y),(j,b,x)]=\chi(a,j)(-1)^{ib}
            P_{j,i}[\rho_j(y+\phi(aj)),x],\quad D(j,b,x)=(-1)^b.   \tag{4}
$$
A fixed public column permutation gives any desired balanced pattern. Different $i$ give orthogonality by summing over $b$. At fixed $i$ sum over $x$ first. The only terms left require
$$
                      y+y'=\phi((a+a')j).
$$
When $a\ne a'$, multiplication by $a+a'$ permutes the field and $\tau$ is balanced on every fiber of $\phi$, so the signed sum vanishes. For $a=a'$ the ordinary row Gram suffices. This proves exact Hadamardness.

For a set $S$ of $n$ distinct candidate rows let
$$
               S_j=\{y+\phi(aj):(a,i,y)\in S\}.
$$
Two rows at different $a$ collide in a fraction $1/n$ of all positions $j$. Equal $(a,y)$ can occur at most twice. If $N_{ju}$ counts multiplicities, then $\sum_{j,u}N_{ju}^2\le 3mn$ by counting ordered pairs. As $\sum_{j,u}N_{ju}=mn$, Cauchy gives
$$
                            \sum_j|S_j|\ge mn/3 .                    \tag{5}
$$
The bound is simultaneous for **all** candidate sets, even ones varying both $a$ and $y$.

### A change on many private tables forces a high list average

Fix $R=\{(0,i,y)\}$, let $p=1_R+t^{-1}\mathbf1$ and $F(Y)=1_R(Y)+\|1_R C e_Y\|^2$. The local cost is $F(Y)+2/t$ with uniform mean $2/m+2/t$. Run the selector on the diagonal $P_{j,0}=P_{j,1}$. Then $C$ simply exchanges the $i$ bits.

At a leaf, take any $n$ members $S$ of the returned list. Call a position $j$ active if two surviving private matrices differ on a row of $\rho_j(S_j)$. We claim that if at least $m/100$ positions are active, there is a consistent completion with
$$
                 \mathbb E_{Y\ \mathrm{in\ list}} F(Y)
                           \ge \frac1{30000 n^3 K}.                      \tag{6}
$$
If any member of $S$ belongs to $R$ we are done. Otherwise all its $a$ addresses are nonzero.

For each active $j$ choose two survivors differing on at least one target row and use these as its prospective pair. Compare with keeping the pair equal. For $Y=(a,i,y)\in S$, write $z=y+\phi(aj)$ and let $V_{j,i}$ be the orthogonal matrix with entries
$$
      V_{j,i}[u,z]=\frac1n
      \langle P_{j,1-i}[\rho_j(u),:],\ P_{j,i}[\rho_j(z),:]\rangle
$$
for this prospective pair. The change of $1_R C e_Y$, dropping the zero $i$-slice at the output, is exactly
$$
                         m^{-1}\chi(a,j)(V_{j,i}-I)e_z.
$$
This follows by summing over $b,x$ in (4). At a targeted differing row, the squared norm before the factor $1/m$ is $4h/n\ge4/n$ for row distance $h$, by the diagonal and orthogonality. Concatenate the $n$ vectors before the $1/m$ factor, including their signs, into $v_j\in\mathbb R^{n^2}$. Thus every active $j$ gives $\|v_j\|\ge2/\sqrt n$.

Choose a subset $J$ of active positions with
$$
                       \left\|\sum_{j\in J}v_j\right\|
                         \ge \frac1{2\sqrt3 n}\sum_{j\ \mathrm{active}}\|v_j\|.
$$
Take a vector of independent fair signs divided by $n$. Its inner product with $v$ has second moment $\|v\|^2/n^2$ and fourth moment at most three times the square of the second. Hölder in the form $\mathbb E|X|\ge(\mathbb E X^2)^{3/2}/(\mathbb E X^4)^{1/2}$ gives the claimed lower bound on the mean absolute projection at each nonzero $v$. Symmetry gives half this for its positive part. Choose a direction maximizing the sum of positive parts and keep just the positive terms.

Split only those pairs in $J$. The diagonal response on $R$ was zero. Hence the total of $F$ on $S$ is at least
$$
           m^{-2}\left(\frac{(m/100)\,2/\sqrt n}{2\sqrt3 n}\right)^2
                         =\frac1{30000 n^3}.
$$
This proves (6). All changes are independent choices of private completions, so every issued scalar reply is preserved. The argument only used that the $n$ distinct candidates in $S$ have probability at least $1/K$ each. Thus the lower bound also permits arbitrary distributions with at least $t^\epsilon$ distinct atoms of mass at least $t^{-1+\epsilon}$, using $K=t^{1-\epsilon}$ as a numerical bound. The remaining mass can be placed arbitrarily.

For the local task (3) contradicts the required average on such a leaf. For the final task apply the same argument simultaneously in every block with at least $m/100$ active private positions. If at least $B/100$ blocks qualify, there is one fixed completion on which the mean of the sum of $F$ over their independent draws is at least $B/(3\cdot10^6 n^3K)$. Its variance is at most twice the mean since every summand is in $[0,2]$. But the argument on the two classes and Parseval above forces this sum to be at most $4B\lambda_2^2/m$ for feasibility. By (3) this is a vanishing fraction of the mean and the mean tends to infinity. Chebyshev gives probability $o(1)$ of feasibility. Hence fewer than $B/100$ blocks can qualify at any diagonal leaf of a successful selector.

### Make use of the fixed rows of an unknown list

Use $B_0=1$ in the local test and $B_0=B$ in the final test. Take $B_0m$ independent unknown order-$n$ tables, one per diagonal pair on the simulated runs. In each block keep these $m$ tables throughout. At the start of one run the remaining candidates in private table $k$ disagree on a set $U_k$ of row positions. Write $u_k=|U_k|$ and let $r$ count those with $u_k>0$ in the block. By changing the assignment $j\mapsto k(j)$ of tables to positions and the permutations $\rho_j$ in (4), we can ensure that **for every $n$-set $S$ of candidate rows**,
$$
                   \sum_{j:u_{k(j)}>0}
                    \frac{|U_{k(j)}\cap\rho_j(S_j)|}{u_{k(j)}}
                              \ge r/3-m/100.                        \tag{7}
$$
Choose a uniform permutation of the $m$ private tables and independent uniform row permutations. For fixed $S$, the mean on the left is at least $r/3$ by (5). Expose the table permutation one slot at a time, then each row permutation as one random object. Swapping two table assignments changes the sum by at most two, so the two conditional means for different next choices differ by at most two by the transposition coupling. Changing one row permutation costs at most one. The bounded-difference martingale tail for a drop $m/100$ is then at most $\exp(-m/100000)$. There are at most $t^n$ sets. Equation (7) follows by a union bound since $m=n^L$ and $L>1$. Enumeration is allowed. The relabeling can be chosen anew in every block before every run.

Run the algorithm from scratch on each such relabeling, retaining **all** earlier private observations. The survivor product still factors on the diagonal. The off-diagonal replacements used to challenge the new algorithm's output need only preserve its own transcript, and they even respect the accumulated restrictions on the private tables. Take any $n$ rows in its returned list in each block. Every unresolved row counted in (7) must now be resolved except in private positions still active. At most $B_0m/50$ positions in total can be active, by allowing $m/100$ per block and $B/100$ exceptional blocks in the final test.

Use the potential $\sum_k\ln(1+u_k)$ over all private tables. Resolving $s$ rows in a table with $u>0$ decreases its potential by at least $s/(1+u)\ge s/(2u)$. If at least $B_0m/2$ tables were unresolved at the beginning of a run, sum (7) across blocks and subtract one per active position. The potential drops by at least
$$
                   \tfrac12 B_0m(1/6-1/100-1/50)>B_0m/20.
$$
Initially the potential is at most $B_0m\ln(1+n)$, so after $O(\log n)$ runs at least half the private tables are fully determined. Give each table its own remaining-identification-depth adversary. Each scalar probe charges at most one such table. If $Q$ is the worst per-run depth then
$$
                     (B_0m/2) I(n) \le O(\log n)Q .
$$
Because $t=2mn$ and $\log d=O_\epsilon(\log n)$, the near-linear implications follow. The relabeling and survivor enumeration need not have near-linear arithmetic. These arguments compare the existence of deterministic probe trees.

### Why varying the lower labels matters

Without $\phi(aj)$, a list could keep the same $y$ in every member, making $|S_j|=1$ in every position. For the smallest mixing example use the field of four elements with $u^2=u+1$, encoded as $1,u$ in the low and high bits respectively. Take $n=2$, $\tau$ the high bit, $\phi$ the low bit. The two candidates $a=0,1$ at $i=y=0$ give $|S_j|=1,2,1,2$ at $j=0,1,u,1+u$. Flip the first column of the private table with $i=1$ at any subset of the four positions. The resulting $V-I$ is the negative all-ones matrix of order two. The check below verifies the response formula and the bound on a subset of changes for all two-row lists avoiding $R$. These are proxy parameters outside the asymptotic bounds.

~~~sh
python3 -B - <<'PY'
from itertools import combinations
def mul(a,j):
    w=(j if a&1 else 0)^((j<<1) if a&2 else 0)
    return w^(7 if w&4 else 0)
def phase(a,j):
    return 1-2*(mul(a,j)>>1)
def ymap(a,j,y):
    return y^(mul(a,j)&1)
rows=[(a,i,y) for a in range(4) for i in range(2) for y in range(2)]
def entry(r,c):
    a,i,y=r
    j,b,x=c
    return phase(a,j)*(-1)**(i*b+ymap(a,j,y)*x)
A=[[entry(r,c) for c in rows] for r in rows]
D=[(-1)**b for j,b,x in rows]
for r,v in zip(rows,A):
    for s,w in zip(rows,A):
        assert sum(x*y for x,y in zip(v,w))==16*int(r==s)
        assert sum(d*x*y for d,x,y in zip(D,v,w))==16*int(s==(r[0],r[1]^1,r[2]))
def sizes(S):
    return [len({ymap(a,j,y) for a,i,y in S}) for j in range(4)]
assert sizes([(0,0,0),(1,0,0)])==[1,2,1,2]
assert min(sum(sizes(S)) for S in combinations(rows,2))==4
low = [r for r in rows if r[0]]
energies = []
for mask in range(16):
    T = [[entry(r,c)*(-1 if r[1] and not c[2] and mask>>c[0]&1 else 1)
          for c in rows] for r in rows]
    F = {}
    for r,v in zip(rows,T):
        for s,w in zip(rows,T):
            assert sum(x*y for x,y in zip(v,w))==16*int(r==s)
        if not r[0]:
            continue
        total = 0
        for s,w in zip(rows,T):
            if s[0] or s[1]==r[1]:
                continue
            raw = sum(d*x*y for d,x,y in zip(D,v,w))
            assert raw == -4*sum(phase(r[0],j) for j in range(4) if mask>>j&1)
            total += raw*raw
        F[r] = total
    energies.append(F)
for S in combinations(low,2):
    assert 3*2**3*max(sum(F[r] for r in S) for F in energies) >= 16**2
print("Mixed Gram, action, 120 pairs and all 16 independent changes checked")
PY
~~~
