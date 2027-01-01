# Keeping two known rows while hiding a smaller table

The [one-batch construction](both.md) gives all coordinates of every product and still leaves a smaller table in play. To retain useful freedom across batches, [the indicator construction](nested.md) preserves an entire action and its transpose. Here we instead specify **two rows of the child in advance** and replace the basis of the subspace carrying those rows at the next stage. The new embedding can be much thinner on one axis. We obtain a base-two bound on the number of adaptive rounds, strengthening the base-three result.

## Consequence for the actual selection problem

Let $n=16^d$, $r=\sqrt n$, and $F$ any supplied order-$n$ raw sign Hadamard. In each of $s\ge1$ adaptive batches, permit $b$ scalar reads and $q$ full products **in each orientation** on integer vectors bounded by $n^c$, $c\ge0$ fixed. A batch is chosen before any of its answers, using all earlier observations. Computation between observations is free.

If $b=n\,\operatorname{polylog}n$ and $q=\operatorname{polylog}n$, a deterministic solver needs at least
$$
                   \log_2(\ln n/\ln\ln n)-O(1)
$$
batches for each of the following tasks, with no reports required.

* [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) with either the two flat unit inputs of relative balanced sign $D$, or one normalized indicator of its positive half. For the pair take the first input positive. Any known signs of the first input can be absorbed into the answer.
* More generally HS on one prescribed nonzero integer vector $x$ with exactly half its entries odd, normalized to unit length, if $\|x\|\le n^{1-\epsilon}$ for fixed $\epsilon>0$. The placements and signs are arbitrary. This includes two equally frequent consecutive positive levels bounded by $n^{1/2-\epsilon}$.
* The [local question](../../docs/hs-pair.md#next-investigation) with any balanced $D$ and any disjoint $r$-sets $R,T$. Return $z\in\{\pm1\}^n$ satisfying
$$
                \|1_R Fz\|^2+\|1_T FDz\|^2\le2(1+10^{-5})nr .
$$

For fixed $s$ the per-batch budgets $b\le n^{1+\delta}$ and $q\le n^\delta$ are insufficient for large $n$ at the following exponents. Put $a=2(2^s-1)-s$.
$$
 \begin{array}{c|c}
  \text{Task}&\text{Range}\\\hline
  \text{Flat pair or half indicator}&0\le\delta<1/(4(2^s-1)+s-1)\\
  \text{Integer input as above}&0\le\delta<2\epsilon/(4(2^s-1)+s-1)\\
  \text{Local test}&0\le\delta<1/(2\max(2a,2s+a)).
 \end{array}
$$
In particular two batches already give thresholds $1/13$ and $1/16$ for the first and last lines. The bounds leave the near-linear target with a growing number of batches open. They concern actual deterministic signing, even allowing an oracle for the products. They do not turn a round obstruction into a total-probe obstruction.

## Parameters and small tables

Let $M$ be the least power of two at least $\max(64,4q(c+4)\log_2 n)$, and $B$ the least power of two at least $8192M(\log_2 M)^2$. Put $N_0=n$. For $i=1,\ldots,s$ take
$$
 P_i=\text{least dyadic integer at least }\max(B,1024b/N_{i-1}),
 \qquad N_i=\frac{N_{i-1}}{B P_i},\quad
 P_*=\prod_{i=1}^s P_i,\quad K=N_s .
$$
Require $K\ge8$, so all intermediate orders are dyadic integers. For the local question also require $3P_*^2\le r$. We give quantitative failures below.

At level zero let $G_0=F$. Color its columns by the positive half of $D$ or, in the integer problem, the odd coordinates of $x$. At level $i\ge1$ color half the $N_i$ columns plus and half minus according to a prescribed sign $\chi_i$. Preserve **every** sign Hadamard $G_i$ with rows $0,1$ fixed to $\mathbf1,\chi_i$ respectively. Such tables exist by permuting columns of Walsh. The task of the adversary is to keep all their choices consistent with every past query.

The local problem needs a supply of rows whose physical responses are measured. Put $v_s=3$ and work backwards with
$$
    v_{i-1}=2BP_i+\lceil 32P_i(1+b/N_{i-1})\rceil v_i .
$$
Since the ceiling is at most $P_i^2/8$, $P_i\ge B$ and $v_i\ge3$, we have $v_{i-1}\le P_i^2 v_i$. Hence $v_0\le3P_*^2\le r$. For each $i\ge1$ take a set $V_i$ of $v_i$ rows of $G_i$ including $0,1,2$. There is room. Write $P_{[i]}=\prod_{j\le i}P_j$ so that
$$
          v_i\le 3 P_*^2/P_{[i]}^2\le r/P_{[i]}^2
              \le n/(B^iP_{[i]})=N_i .
$$
The HS peak argument needs no reserve.

## The embedding at a batch

For one step write $N=N_{i-1},P=P_i,k=N_i$. Index the old rows by $(g,l,y)$, columns by $(e,f,j)$, with dimensions $B,P,k$. We will choose their assignments after receiving the batch. Start with the sign table
$$
           H[(g,l,y),(e,f,j)]
           =\alpha_{g,l,y}\beta_{e,f,j} W_B[g,e]W_P[l,f] H_{g,f}[y,j] .    \tag{1}
$$
Use raw Walsh outer factors. The children all have rows $0,1$ as just prescribed. Use $H_{0,0}=G_i$ with others fixed. Row orthogonality follows by summing over $e$ for distinct $g$, over $j$ for distinct $y$ at fixed $g$, then over $f$ for distinct $l$ at fixed $g,y$. We choose column signs $\beta$ and old column colors depending only on $(e,f,\chi_i(j))$.

**Basis change for $i\ge2$.** The $2BP$ rows with $y=0,1$ span all functions of $(e,f,\chi_i(j))$. Indeed these independent rows are such functions, and there are exactly $2BP$ points in that smaller domain. Replace this entire set by the rows of a raw sign Hadamard of order $2BP$, evaluated on these points. Each point occurs $k/2$ times, so these are again orthogonal rows of the same length, spanning the same space. Take the constant and the old color to be two of the new rows and assign those to old row positions $0,1$. This is possible by a column permutation of Walsh since the old color is balanced even on the smaller domain. Thus the result is an admissible $G_{i-1}$ and every entry of these special rows is already determined. At $i=1$ use (1) unchanged.

At every stage each potentially varying physical entry is a known sign times a **single** varying entry of the current table. Each possible row of variation is repeated with known signs on a disjoint group of physical rows, and likewise on the column side, on their common rectangle. This follows inductively since in (1) variation occurs only at $g=f=0$, $y\ge2$, and neither of the two prescribed old rows is placed there. At level zero there is one copy per row and column. After step $i$ the row multiplicity is $P_{[i]}$ and the column multiplicity is $B^i$.

Consequently the batch marks at most $b$ old cells. Each physical forward input induces a label on each old column, its signed total over the represented sites. Each transpose input similarly induces row labels, taken as zero on old rows without variable entries. Label coordinates are integers of magnitude at most $n^{c+1}$. We can ignore all fixed terms in each answer when proving invariance.

## Meeting all the constraints

First reserve row positions if needed. The raw arguments use the [zero relations](both.md#relations-and-one-common-anchor) and [two-pool groups](nested.md#signed-groups-from-two-pools) with the sizes and input bound used there. Namely every $3P$ rows contain a signed zero relation of length $P$, and likewise $3P/2$ suffice for length $P/2$, by using prime powers $P/2$ and $P/4$. The signs annihilate all the transpose labels together.

* At step one for the local test use a nonzero Walsh label $f_*$ on the $P$ positions $l$. At $g=0$ and for each $y\in V_1$ take $P/2$ rows from $R$ for $W_P[l,f_*]=1$ and $P/2$ from $T$ for $W_P[l,f_*]=-1$. In each half take a signed zero relation separately, using its signs for $\alpha$. One can choose all these disjointly among rows with at most $2b/v_0$ marks. At least half of each panel qualifies and $v_0\ge32P v_1$.
* At step $i\ge2$ for the local test take all $2BP$ special rows inside $V_{i-1}$, including the two prescribed rows. For $y\in V_i$ other than $0,1$, place all $P$ rows at $g=0$ also inside $V_{i-1}$, using disjoint signed zero relations for $\alpha$. Choose the latter groups **first** from rows of at most $2b/v_{i-1}$ marks, excluding the two prescribed indices. There are initially at least $v_{i-1}/2-2$ available, enough even for the last relation. The special rows then fit by the reserve count.
* For the HS peak lower bounds reserve no ordinary rows. At $i\ge2$ put the special rows anywhere including the two prescribed indices.

Avoid columns marked on any of the reserved relation rows, at most $2bP v_i/v_{i-1}\le N/16$ columns for the local test. Also avoid columns with more than $16b/N$ marks, at most $N/16$ columns. At least $N/4$ sites of either old color remain. Apply the two-pool lemma to the column labels with $h=k$, $d'=k/2$, first pool the plus sites. Its size requirement holds since
$$
              64M^2 k+8Bk\le N/4
$$
by $P\ge B\ge8192M$. The resulting $k$ groups of $B$ sites form the columns at $f=0$. For $\chi_i(j)=+1$ the group at $j$ has $M-1$ old plus sites and a signed label total common to all these groups. For $\chi_i(j)=-1$ it has no old plus sites and label total zero. In either case use the relation signs as $\beta$.

Each plus group has the same counts of the four possibilities (old color, sign) because the first $M-1$ signs sum to one, the others to minus one. Every minus group is balanced in signs, with only old minus sites. Thus we can order the groups so that both sign and old color depend only on $e,f,\chi_i(j)$, as needed. On the remaining values of $f$ fill the unused sites with this same dependence, taking all unused signs positive. The number of remaining plus sites is a multiple of $k/2$, the size of each unit to fill. At the first step of the local test put only old plus sites at $f=f_*$, possible since each band takes just $N/P$ sites.

The columns at $f=0$ see marks on at most $16b/P\le N/64$ rows. Using only rows avoiding these marks, fill every unassigned group at $g=0,y\ge2$ by disjoint signed zero relations for $\alpha$. This is possible since at most $2BP\le N/4$ rows are special and the groups use at most $N/B$ rows in total. Fill all other slots arbitrarily subject to the prescribed rows. In particular $N=B P k$ leaves more than $3P$ candidates for every relation.

The batch is now answerable without fixing any further entry of $G_i$. No marked cell sees a varying entry. Every transposed input vanishes after the signed grouping of ordinary rows, so its answer is fixed. Each forward input reaches $G_i$ as a scalar multiple of $1_{\chi_i=+}$, and the image of this vector is fixed by the two known rows and orthogonality. The sector replacement depends only on those rows and the chosen layout, and contributes fixed terms. This proves the induction on all earlier and current answers.

## How the final word fails

Fix any word $z$ returned after the final batch. For the integer bank start with $t_0=x\odot z$. For the half indicator, flat pair and local test start with $t_0=1_{D=+}z$. At each step put
$$
                  t_i(j)=\sum_e\beta_{e,0,j}\,t_{i-1}(e,0,j).
$$
By induction these numbers are odd on the plus cells and even on the minus cells, because $M-1$ is odd. They are input subtotals for analyzing the answer, not product requests.

For any $y$, in the coordinates of (1) multiply the $P$ responses on $(0,l,y)$ by their row signs and average over $l$. On $t_{i-1}$ this gives exactly $(G_i t_i)_y$ by Walsh orthogonality in $f$. Thus the corresponding energy on the $P$ rows is at least $P|(G_i t_i)_y|^2$.

* For $i\ge2$, on $y=0,1$ the two separate lower bounds sum to a lower bound on the energy of the whole $2BP$-row sector. That energy is invariant under the change of orthogonal basis. Hence even after replacement any one required child response is at most $\sqrt{2B}$ times the old maximum response in absolute value.
* At $i=1$ in the local test use the actual $Fz$ responses for $W_P[l,f_*]=+1$ and $FDz$ for $W_P[l,f_*]=-1$, at each $y\in V_1$. On the negative sites of $D$, demodulated averaging over $l$ now selects $f=f_*$, and this band has no negative sites. On the positive sites averaging selects $f=0$ as before. This recovers exactly $(G_1 t_1)_y$ even though only the two specified panels are scored.
* For the two flat inputs, $Ft_0=(Fz+FDz)/2$, so a peak in $Ft_0$ requires at least that peak in one of the two unnormalized responses.

Consequently the local raw energy is at least $P_*\|(G_s t_s)_{V_s}\|^2$ by the placement of the reserves. In the HS cases the raw peak on $t_0$ is at least $\|G_s t_s\|_\infty/(2B)^{(s-1)/2}$.

We may still choose $G_s$ as Walsh with the two prescribed rows and with any third row balanced on each color separately. Permuting columns within the two color classes realizes this freedom. Put the plus entries of the third row on the largest half of the subtotals within each color. Its contribution from the minus class is nonnegative. On the plus class, let $C$ be the difference between the sums of the top and bottom halves, $S$ their sum. Either the top half consists of positive odd numbers or the bottom half consists of negative odd numbers. Hence $\max(|S|,C)\ge K/4$. The sum $S$ is the average of the first two responses. One of the three rows therefore attains at least $K/4$ in magnitude.

Thus with $\lambda=\sqrt{2\ln(8n)}$ the following are sufficient for failure, under the stated size conditions.
$$
 \begin{array}{ll}
   \text{Local} & B^{2s}P_* \le r/64 ,\\
   \text{HS} & K > 4(2B)^{(s-1)/2}\lambda W ,
 \end{array}
$$
where $W=r$ for the pair or half, and $W=\|x\|$ for the integer bank. Indeed in the first line the energy is at least $P_* K^2/16\ge4nr$. For an integer approximation to a nonzero real input $u$, one can also take $t_0=x\odot z$ for an integer $x$ of the required parity and use the second line with $\lambda W=\lambda\|u\|+\|u-x\|_1$. The change in every raw response is at most the last term, for all masks.

## Rates and limitation

Let $U_i=B^iP_{[i]}$. Then
$$
  U_0=1,\qquad
  U_i\le C U_{i-1}^2,\qquad C=2B\max(B,1024b/n),\qquad
  U_s\le C^{2^s-1}.
$$
The formulas can first be evaluated formally with dyadic quotients. The large final size guarantees all intermediate divisions were integral. With polylogarithmic products and near-linear reads, $\ln C=O(\ln\ln n)$. Thus if $s\le\log_2(\ln n/\ln\ln n)-C_0$ for a sufficiently large constant $C_0$, then $U_s$ is at most an arbitrarily small fixed power of $n$, and $B^s=n^{o(1)}$. All failure conditions hold.

For fixed $s$ evaluate at the maximal budgets (round up). Then $B=n^{\delta+o(1)}$, $U_s\le n^{2(2^s-1)\delta+o(1)}$, $P_*\le n^{a\delta+o(1)}$. Substitution gives the displayed thresholds.

This construction exploits input parity. On a single flat unit input all the underlying unit magnitudes have the same parity, and every new group has even cardinality. Its signed subtotal may vanish. Also, once the final layout is known, one more batch can identify the residual permutation in the last family. Send the column labels through one physical representative per group, compensating its signs. Subtract all public contributions and recover the two prescribed outputs directly. Invert Walsh as in the [one-batch example](both.md). This takes one forward product for $c\ge1$ or $\log_2 K$ simultaneous ternary products for arbitrary $c$. The latter can require increasing a fixed per-batch count. The proof forces adaptivity without deciding whether super-near-linear total cost is necessary.

## A small two-stage example

Here the inner embedding uses $B=P=2,k=8$ and the outer one uses $B=2,P=4,k=32$. The signs in each group are $+,-$. The innermost eight columns are colored by their low bit. Four plus groups contain one old plus site each, while the four minus groups have none. The remaining 12 plus sites of the middle table are placed in its other band. The old color on the varying band cannot be a single signed character of the group coordinate for every class. It does become a legal row after the basis change.

This checks full products through both stages, the prescribed rows and the projection inequalities, with the relation labels supplied directly. The placements use only the algebra of the construction, below the asymptotic size requirements. No lower bound of the stated magnitude is expected at this order.

~~~sh
python3 -B - <<'PY'
from random import Random
rng = Random(718)
def w(i,j):
    return 1-2*((i&j).bit_count()%2)
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def mv(A,t):
    return [dot(a,t) for a in A]
def embed(C,public,p):
    k = len(C)
    return [[w(1,e)*w(g,e)*w(l,f)*(C if g==f==0 else public)[y][j]
             for e in range(2) for f in range(p) for j in range(k)]
            for g in range(2) for l in range(p) for y in range(k)]
def arranged(colors):
    counts = [0,0]
    image = []
    for c in colors:
        i = int(c<0)
        image.append(2*counts[i]+i)
        counts[i] += 1
    assert counts[0] == counts[1]
    return [[w(i,j) for j in image] for i in range(len(image))]
def square(t):
    return sum(x*x for x in t)
base = [[w(i,j) for j in range(8)] for i in range(8)]
colors = [1,-1,-1,-1, 1,1,1,-1] # f,e,low bit
def slot(e,f,j):
    return 4*f+2*e+(j%2)
slots = [slot(e,f,j) for e in range(2) for f in range(2) for j in range(8)]
mid = [colors[i] for i in slots]
public = arranged(mid)
change = arranged(colors)
sector = [y for y in range(32) if y%8<=1]
# plus only on old plus groups of the first band, everywhere in
# band one, and on half the other sites needed for balance
outer = [1 if ((f==0 and e==0 and mid[j]>0) or f==1 or
               (f==2 and (e==0 or j<16))) else -1
         for e in range(2) for f in range(4) for j in range(32)]
assert sum(outer)==0
def lift_input(t,p):
    k = len(t)
    return t+[0]*((2*p-1)*k)
def signed_groups(t):
    return [x-y for x,y in zip(t,t[len(t)//2:])]
def answers(A):
    # First and second batch forward and transpose representatives.
    return [mv(A,lift_input([int(c>0) for c in mid],4)),
            mv(A,lift_input(lift_input([int(j%2==0) for j in range(8)],2),4)),
            mv(zip(*A),[w(1,i//32) for i in range(256)]),
            mv(zip(*A),[w(1,i//8) for i in range(256)])]
counts=0
for trial in range(12):
    P = list(range(0,8,2))
    Q = list(range(1,8,2))
    rng.shuffle(P)
    rng.shuffle(Q)
    perm = [j for pair in zip(P,Q) for j in pair]
    G = [[row[j] for j in perm] for row in base]
    H = embed(G,base,2)
    for i,idx in enumerate(sector):
        H[idx] = [change[i][s] for s in slots]
    assert H[:2]==[[1]*32,mid]
    A = embed(H,public,4)
    if not trial:
        out=answers(A)
        assert all(dot(a,b)==256*(i==j) for i,a in enumerate(A)
                   for j,b in enumerate(A))
    assert out==answers(A)
    for _ in range(16):
        z=[rng.choice([-1,1]) for _ in outer]
        t=[v if c>0 else 0 for v,c in zip(z,outer)]
        u=signed_groups(t)[:32]
        v=signed_groups(u)[:8]
        assert all((x%2)==(i%2==0) for i,x in enumerate(v))
        a=mv(A,z)
        b=mv(A,[x*y for x,y in zip(z,outer)])
        d=mv(H,u)
        h=mv(G,v)
        assert all(sum((a if l%2==0 else b)[32*l+j]
                       for l in range(4))==4*d[j] for j in range(32))
        assert sum(d[i]**2 for i in sector)>=2*square(h[:2])
        assert all(d[i]+d[i+8]==2*h[i] for i in range(2,8))
        assert square(d)>=2*square(h)
        counts+=1
print(len(out),counts)
PY
~~~

The replay prints `4 192`. The first number counts product replies held fixed, the second counts comparisons on complete placements and words.
