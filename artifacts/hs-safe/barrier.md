# Two hidden bits per cell and a boundary at three

Suppose a proposed scalar lower bound generates a raw order-$d$ sign Hadamard from unrestricted hidden bits. At each physical cell a public decision tree computes the sign by reading at most **two** bits. The second address may depend on the first value. Addresses may be shared across the table in any pattern.

**Every such construction admits deterministic identification with at most $14d$ physical entry probes.** This holds even if the hard instances occupy only a thin subset of the generated family. The solver never probes a hidden bit. It only uses the public description and answers from the physical table, with free computation. Thus overlapping switches with this evaluation rule cannot force superlinear [row-sum certificates](../hs-structure/certificates.md) by themselves. A bit may be used on arbitrarily many addresses. The extension argument below also covers some constrained bits.

The proof uses just minimum Hamming distance. At three hidden reads that argument has a sharp boundary. At **every** sufficiently large dyadic order and **every** center $A$ that is a genuine Hadamard, there are families of sign tables containing $A$ with all of the following properties.

* Every latent assignment is allowed. The total number of bits is $O(d/\log d)$. Each cell uses either a product of two binary bits, the parity of at most three bits, or a constant, with a public change of sign.
* The minimum distance is $d$. The families obey the [cofactor count](../kh-sprint-2026-12-19/h1/cofactors.md) even for arbitrary patterns of available cells. All normalized Gram matrices are within $o(1)$ of the identity in operator norm.
* Fix any $0<\rho\le1$. For a deterministic reporter required to work on the entire family, on the path at $A$ predicting **any $\rho$ fraction** of the exact row sums costs $\Omega_\rho(d^{4/3}/\log^6 d)$ deterministic adaptive scalar probes. The bound holds when allowed to choose the signs on any half of the columns and predict that product instead. The solver may guess everywhere and need not know its hits. For tolerance $d^{1/2-\gamma}$, $0<\gamma<1/2$, the exponent becomes $1+\min(\gamma,1/3)$ up to logarithms. A power saving in the Gram error is also possible at a small cost in the exponent.

**These alternatives need not be Hadamards.** In fact one active pair with the other bits zero gives a column-signed Hadamard with a single entry flipped. The example separates the numerical hypotheses from exact orthogonality for the [reporting problem](report.md). It gives no lower bound on genuine Hadamards. The [previous abstract code](../kh-sprint-2026-12-19/h1/count_barrier.md) concerned identification. Here we keep near-orthogonality, few hidden reads per cell and a lower bound for reporting at an arbitrary true center.

For **99% reporting of row sums or signed products on a prescribed half**, a further construction at four times the order keeps half the rows and half the columns entirely public. Every Gram equation involving one of these lines holds exactly. Both full Gram equations and every row and column sum agree with the center modulo four. This still allows the same power lower bounds.

**An exact obstruction to repairing this example.** In the construction a probe can be neutralized by forbidding one pair of active indices. A large active set satisfying a small number of parity checks then gives a different product. [The last theorem](#what-exact-orthogonality-rules-out) allows multiple pairs per probe and arbitrary low-degree changes on activation. For genuine Hadamards it forces a large family of active sets giving *exactly the center*. This remains true if we only require validity on small supports satisfying the checks.

## A distance lemma with adaptive bit addresses

Consider any map from a Boolean cube to binary words of length $n$ with minimum distance at least $D>0$ between distinct images. Encode a negative sign by one. Assume depth at most two per coordinate. We prove the bound $14n/D$ for recovering any image by probing its coordinates.

Delete unused variables. Each remaining bit occurs in at least $D$ coordinate functions. Indeed a witness to dependence gives two different images by changing just that bit. There are initially at most $m_0=3n/D$ bits since each function uses at most three distinct inputs.

We maintain a cube of free bits. A revealed constant or an equation saying one variable is a signed copy of another removes a bit by substitution. We can forget all other consequences of our probes. This keeps the true word in the image of a **full cube**, with the same depth and minimum distance guarantees. Whenever a physical coordinate is a nonconstant affine function of one or two bits, probe it and remove a bit. The remaining nonconstant functions have one of two forms.

1. On two variables, a single corner differs from the other three.
2. With distinct $i,j,k$, a selector returns $x_j\oplus a$ at $x_i=0$ and $x_k\oplus b$ at $x_i=1$.

This follows by inspecting the two branches of the first question. Complements of bits are allowed.

### Turning an inconsistent path into observations

For each variable $i$ separately, form the simultaneous equations for **every coordinate to stay unchanged** on toggling $i$. These are equations on the other bits.

* If $i$ controls a selector, put an edge $jk$ with equation $x_j\oplus x_k=a\oplus b$. Its $j$ endpoint is on side zero and $k$ on side one. Reading this coordinate prescribes a literal value at either endpoint conditional on $x_i$ being its side.
* For a corner involving $i$, or a selector reading $i$ on one branch of another bit $j$, put a unary equation $x_j=c$ for the branch where $i$ is inactive. On $x_j\ne c$, the answer specifies $x_i$.

If a vertex occurs on both sides of different edges, query those two coordinates. Either value of $x_i$ now specifies the vertex, so its bit is a unary function of $x_i$ and can be removed. If two unary equations on the same vertex conflict, reading their coordinates similarly makes $x_i$ a function of that vertex. Thus we can assume sides are consistent, the edge graph is bipartite and unary requirements are unique wherever present.

If the equations for this $i$ are inconsistent, there is a simple cycle of inconsistent edge parities, possibly two parallel edges, or a simple path between two unary requirements inconsistent with its edge parities. This follows by propagating the value at one vertex per connected component.

On a cycle read every edge. If both values of $x_i$ were still possible, every vertex would have a consistent prescribed value on its own side. These values together would satisfy every edge, since the two endpoint literals give the same observed answer. Thus $x_i$ is known. The queries also give all vertices on its side, half the cycle.

On a path of length $l\ge1$, first read the two end edges and the two unary witnesses. Stop if $x_i$ is forced. At an endpoint $j$ of side $s$, the edge prescribes $x_j=v$ when $x_i=s$. The unary witness specifies $x_i=p$ if $x_j\ne c$. If $p=s$, the other value of $x_i$ implies $x_j=c$. Remove $j$ by the resulting unary function. Otherwise $x_i=s$ implies $v=c$. Thus if neither endpoint allowed stopping, its prescribed value agrees with its unary requirement. Read the rest of the path. As on the cycle, both values of $x_i$ being possible would give a solution to the inconsistent path. We learn $x_i$ and at least $\lfloor(l+1)/2\rfloor$ vertices.

Each elimination costs at most four queries per bit removed, also for a long path. For example, use control $i$ and three edges returning $(x,z,z)$ on side zero and $(y,y,w)$ on side one. Add unary witnesses returning $i$ if $x=1$ and one otherwise, and $i$ if $w=0$ and zero otherwise. Toggling $i$ invisibly would require $x=y=z=w$ and $(x,w)=(0,1)$. When the end edges give $(0,1)$ and the witnesses $(1,0)$, both branches remain possible. The middle edge gives $1-i$.

### When every system is consistent

Each coordinate is a binary polynomial of degree at most two with at most two quadratic terms. Write $h_{ij}$ for the number of coordinates containing the monomial $x_i x_j$. Fix an assignment making the toggle of $i$ invisible. Flip $j$ first. The difference vector for toggling $i$ is now exactly the indicator of those $h_{ij}$ coordinates, by taking two binary differences. Thus $h_{ij}$ is zero or at least $D$. The assignments for different $i$ need not agree.

There are at most $2n/D$ distinct quadratic monomials. With $m$ bits left, probe a row basis of the coefficient array on the $m$ linear and at most $2n/D$ quadratic monomials, subtracting public constants. These answers determine every coordinate by linear combination. The total is at most
$$
 4(m_0-m)+m+2n/D\le14n/D.
$$

For distinct raw sign Hadamards $A,B$ one has $U=(A-B)/2=-A U^\top B/d$. A nonzero entry costs at least $d$ nonzero summands, proving the required distance with $n=d^2$. This differs from [universal pair cancellation](../kh-sprint-2026-12-19/h1/pair-cancellation.md). That bound permits arbitrary parities, while here a selector or a corner may be nonlinear.

**Constrained bits.** It suffices that any real multilinear polynomial of degree at most four vanishing on the allowed assignments vanishes on the full cube. Indeed each cell has real degree at most two by its decision tree. Each row Gram equation therefore extends to every assignment. For example this works on a binary affine space whose dual has no nonzero vector of weight at most eight. The characters of weight at most four are then pairwise orthogonal on the space by translation, and they span all such real polynomials. The requirement here concerns the support of the family. No distribution on the unknown input is assumed.

## Three reads with approximate orthogonality

We give parameters for simultaneous control of probes and Gram error. Use $a=\lceil\log_2 d\rceil$, $T\ge0$ for the raw error tolerance, and set
$$
 L=\lceil d^{2/3}a\rceil,\qquad
 R=\left\lceil128aL+C_\rho(T+1)\sqrt d\right\rceil,\qquad
 R=o(m),\qquad m\le d/(16a^2).
$$
Here $m$ counts primary hidden bits. Take $C_\rho$ sufficiently large. We will obtain a lower bound $\Omega_\rho(m^2/R)$ with both normalized Gram errors $O(\sqrt{m/d})$. Taking $m=\lfloor d/(16a^2)\rfloor$ gives the stated bounds. For $T=0$ put $\theta=1/3$, and for $T=d^{1/2-\gamma}$ put $\theta=\min(\gamma,1/3)$. Taking $m=\lfloor d^{1-\theta/4}\rfloor$ gives errors $O(d^{-\theta/8})$ while retaining at least $\Omega_\rho(d^{1+\theta/2}/\log^2 d)$ probes.

### A sparse matrix of checks

Choose an $R$ by $m$ binary matrix $P$ with at most $a$ ones per column and with no nonzero kernel word of weight below $L$. To see existence, place $a$ independent uniform marks per column, adding modulo two. A fixed nonempty set of $h<L$ columns summing to zero puts all $ah$ marks in at most $ah/2$ rows. For $ah$ even the probability is at most
$$
 \binom R{ah/2}\left(\frac{ah}{2R}\right)^{ah}
 \le \left(\frac{eah}{2R}\right)^{ah/2}\le 2^{-3ah}.
$$
Odd $ah$ is impossible. Sum over at most $d^h$ sets of each size.

For every nonempty check with positions $i_1,\ldots,i_b$, use fresh auxiliary bits $z_1,\ldots,z_{b-1}$, setting $z_0=z_b=0$. The $b$ output bits
$$
             z_{l-1}\oplus x_{i_l}\oplus z_l,\qquad 1\le l\le b,
$$
toggle whole separate columns of $A$. Reserve one further column for a single free toggle bit. This uses $q\le ma+1\le d/16$ columns for large $d$. Call their list of toggle bits the check list. Its parity on each chain gives the corresponding entry of $Px$. Knowing $x$ and the list determines all auxiliaries. Every $x$ with $Px=0$ admits the all-zero list.

In the other $d-q$ columns, assign a distinct physical cell to each unordered pair $\{i,j\}$ of primary bits. Toggle its sign if $x_i x_j=1$. Call these the pair positions. All other entries stay fixed. The all-zero assignment gives $A$. Every latent assignment encodes a sign table.

Two different check lists cost at least $d$ in Hamming distance. With equal lists, different primary sets $S=\{i:x_i=1\}$ and $S'$ have $h=|S\triangle S'|\ge L$. If $b$ indices were lost, at least
$$
         \binom b2+\binom{h-b}2\ge h(h-2)/4
$$
pair positions change. Hence the minimum distance is at least $d$. The single free toggle gives equality.

### The count in any missing pattern

Allow $Kd$ cells to vary, with an arbitrary sign center and at most $rd$ discrepancies per table, $0<r\le K$. The log count with count floored at one is $O(r^2\ln^2(2K/r))$. For two or more tables $r\ge1/2$. Relative to one member, only whole available check columns can have different bits, at most $K$ choices of location and at most $2r$ disagreements. The list therefore costs $O(r\ln(2K/r))$ bits by the binomial sum bound.

Within one list choose a fresh member as reference. If there is another, the preceding inequality gives $h=O(\sqrt{rd})$ and $r\ge c L^2/d$ for an absolute $c>0$. Describing the changed primary bits costs $O(\sqrt{rd}\ln d)=O(r^2)$, since $r^{3/2}\ge c^{3/2}L^3/d^{3/2}$. The auxiliaries are determined. This proves the count, independently of the placement of the pairs.

### Choosing one placement for all reports

Choose the injection of pairs into the $n_*=d(d-q)$ available cells uniformly. Write $M_S$ for the indicator of all pair positions within $S$. For any fixed set of $b$ pairs, their positions have the independent Bernoulli law of parameter $p=b/n_*$ conditioned on exactly $b$ successes. This conditioning multiplies failure probabilities by at most $n_*+1$, since $b$ is a binomial mode.

Put $k=\lceil 2/\rho\rceil$ and $\eta=1/(2k^2)$. Simultaneously for every $S\subset S'$ with $|S'\setminus S|\ge R$, and every $u\in\{0,\pm1\}^d$ supported on at least half the columns, we require
$$
 \#\{y:\ |[(A\odot(M_{S'}-M_S))u]_y|\le T\}<\eta d.             \tag{1}
$$
Here $\odot$ denotes entrywise multiplication. Take the difference set of pairs, of size at least $\binom R2$. Before conditioning, each row is a sum of at least $7d/16$ independent Bernoulli variables with fixed signs. Its largest atom is $O(1/\sqrt{d p(1-p)})$. Indeed the squared modulus of each characteristic function is $1-4p(1-p)\sin^2(t/2)$. Integrate the modulus of the product on $[-\pi,\pi]$ using $\sin(|t|/2)\ge|t|/\pi$ and Fourier inversion.

Since $p\le1/2$, the probability of the interval is at most $C(T+1)\sqrt d/R$. Rows are independent before conditioning. Thus failure for any fixed sets and word costs at most
$$
 (n_*+1)2^d\left(C(T+1)\sqrt d/R\right)^{\eta d}.
$$
Sum over at most $3^{m+d}$ choices. With sufficiently large $C_\rho$, (1) holds with probability tending to one. In particular the signs and support may be chosen **after** all probes.

### The same placement keeps every Gram matrix close

We prove that simultaneously $\|A\odot M_S\|_{\rm op}=O(\sqrt m)$ for all $S$. Fix $S$ and first use the unconditioned Bernoulli law, with $p=\binom{|S|}2/n_*$. Its mean matrix has operator norm at most $p\sqrt d$ by column restriction. For the centered random matrix $Z$ the expectation of its norm is at most
$$
 O\big(\ln d\,\sqrt{1+dp}\big)=O(\sqrt m).
$$
Indeed expand $\mathbb E\operatorname{tr}((ZZ^\top)^a)$ as closed alternating row and column walks of length $2a$. Every contributing edge occurs at least twice, so the number $e$ of distinct edges is at most $a$. Each walk uses at most $e+1$ vertices and has absolute expected product at most $p^e$. There are at most $(2a)^{2a}$ patterns of first appearances, each with at most $d^{e+1}$ labellings. Take the $2a$-th root of $d(2a)^{2a}(1+dp)^a$. We used $m\le d/(16a^2)$ and $m\gg a^2$.

For completeness, $F=\|Z\|_{\rm op}$ has upper tail $\Pr(F>\mathbb E F+t)\le e^{-t^2/4}$. Replacing any one Bernoulli variable $l$ by an independent copy gives $F^{(l)}$. At the original matrix take unit left and right maximizing vectors. Their bilinear form lower bounds the new norm, so the sum of $(F-F^{(l)})_+^2$ is at most one, by summing squares of the products of their coordinates. With $Y=\exp(\lambda F)$ for $\lambda>0$, entropy tensorization as in [the report](report.md#giving-each-private-input-a-spread-of-values) and the one-variable covariance bound give
$$
 \operatorname{Ent}(Y)
 \le\sum_l\mathbb E\operatorname{Cov}_l(Y,\ln Y)
 \le\lambda^2\sum_l\mathbb E\big[Y(F-F^{(l)})_+^2\big]\le\lambda^2\mathbb E Y .
$$
For the second inequality express each covariance as half the expected product of differences on two independent draws, keep the orientation with larger $F$ by symmetry and use the exponential mean value bound. Integrating $(\lambda^{-1}\ln\mathbb E Y)'\le1$ from zero and optimizing Markov's bound proves the tail.

Use $t=4\sqrt m$, pay $n_*+1$ for conditioning and sum over $2^m$ sets. Thus one fixed placement satisfies both assertions. The resulting tables differ from column-signed Hadamards by $-2A\odot M_S$. Expanding both Gram products after division by $d$ gives the claimed errors.

### Why a certificate needs many probes

Run a deterministic reporter on $A$. Make a graph on the $m$ primary indices with one edge per probed pair position. With $Q$ probes it contains an independent set of size at least $m^2/(m+2Q)$. Indeed include vertices earlier than all their neighbors in a random ordering. The expected number included is $\sum_i 1/(1+\deg i)$, so Cauchy–Schwarz gives the claim.

If $Q\le c_\rho m^2/R$ with $c_\rho$ sufficiently small, this set contains $k$ disjoint groups of $2R$ indices. In each group find a vector in $\ker P$ supported there with at least $R$ ones. The restricted kernel has dimension at least $R$, so set $R$ independent coordinate projections to one. Let $S_j$ be the union of the first $j$ supports, $1\le j\le k$. Each gives a table with zero check list, and all $k$ tables follow the center's transcript. They are legal sign tables of the constructed family. No probed pair lies inside their common independent set.

For the word chosen by the reporter, (1) says that any two of the $k$ actual products differ by more than $2T$ except on fewer than $\eta d$ rows. A single prediction can therefore score hits on two of the tables at fewer than $\eta d$ rows per pair. The total number of hits is at most
$$
             d+\binom{k}{2}\eta d < 2d\le k\rho d.
$$
This proves the lower bound. Giving every address weight $1/d$ hits every nonempty change fractionally at cost $d$. The all-ones word gives raw sums. Here the signed lower bound even allows full support, illustrating the lost identity. On true Hadamards a reporter on full support could copy one row as its input word and know the product immediately.

### Keep half the lines on each axis exactly orthogonal

For any table $B$ in the construction put
$$
 D_B=\begin{pmatrix}B&W_d\\B&-W_d\end{pmatrix},\qquad
 F_B=\begin{pmatrix}D_B&D_B\\ W_{2d}&-W_{2d}\end{pmatrix}
$$
with raw Walsh factors. Each entry is public or one copy of a $B$ entry. Every private entry occurs four times, twice per affected row and column. So row and column sums agree with those of $F_A$ modulo four, and distances scale exactly by four. The count also transfers. Among $K(4d)$ available cells, at most $Kd$ private addresses have all copies available. Relative to any one member, projected distances are at most $2rd$, so use the preceding count at $\min(K,2r)$.

The lower half of rows and the last $d$ columns of each column half are public. Write $E=BB^\top-dI$ and $G=B^\top B-dI$. The row Gram error of $F_B$ is supported on the upper half of rows, where its four $d$ by $d$ blocks all equal $2E$. The column Gram error is supported on the private columns, where the four blocks all equal $2G$. This follows by block multiplication. Every entry of both errors is divisible by four and the relative operator errors are unchanged. In particular $F_A$ is a genuine Hadamard.

For sums, the first $2d$ outputs are $2B\mathbf1+2W_d\mathbf1$ and $2B\mathbf1-2W_d\mathbf1$. On the prescribed first half of columns, with signs $(u,v)$ of length $d$ each, these outputs are $Bu+W_dv$ and $Bu-W_dv$. Compare the center to just one nonempty primary set of size at least $R$ from the independent set argument, with zero check list. By (1) with $S=\varnothing$, the products differ by more than $2T$ at more than $2(1-\eta)d$ positions. Two successful 99% reports with the same predictions allow at most $0.08d$ such positions. The lower bound follows even with the public lines given for free. Column reindexing handles other prescribed halves.

## What exact orthogonality rules out

Take a binary linear space $C$ of codimension at most $R\ge1$ on $m$ bits. Put $h\ge2$, $u\ge1$ and $b=\max(2h,h+2u)$, all integers. Suppose we have **genuine** order-$d$ sign Hadamards $B(x)$ for every $x\in C$ of weight at most $4bR$, with $B(0)=A$. Assume the following only on those inputs.

* At each physical cell $e$, the indicator $f_e(x)$ of a change from $A$ agrees with a real multilinear polynomial of degree at most $h$.
* Each cell has a fixed list of at most $u$ pairs of distinct indices. If it changes, both indices of at least one listed pair must be active. Lists may overlap freely and the polynomial can use variables outside the list.

If
$$
            \frac{m^2}{m+2ud\binom h2}\ \ge\ 4bR,                    \tag{2}
$$
there is a coordinate set $W$ of size at least $2bR$ on which **all** words in $C$ supported there give the unchanged table. In particular one such word has weight between $R$ and $2R$, by the independent projection argument above. In the example $m\le d$ and $m^2/R$ beats $d$ by a power. Then (2) holds even for polylogarithmic $h,u$. Thus (1) with $S=\varnothing$ cannot survive any repair of the indicated kind.

**Proof.** Give a pair weight equal to its number of cell lists. There are at most $ud\binom h2$ pairs of weight at least $d/\binom h2$ since the total weight is at most $ud^2$. By (2) choose $4bR$ indices $V$ independent in the graph of these heavy pairs. Restrict $C$ to words supported on $V$, setting all other bits to zero. Its codimension within these coordinates is at most $R$.

While the dual contains a nonzero vector of weight at most $2b$, set every bit on its support to zero and remove those coordinates. The new dual is the projection of the old dual onto the remaining coordinates, by projecting a matrix of checks. Its dimension drops by at least one. Thus at most $2bR$ coordinates are removed. On the remaining $W$ the restricted space has no dual vector of weight from one through $2b$. All these restricted words were among the inputs we assumed legal.

By character orthogonality, every identity of real degree at most $b$ valid on that restricted space extends to the whole Boolean cube on $W$. Apply this to the following polynomials after fixing all outside bits to zero and reducing squares on Boolean inputs.

* $f_e^2-f_e=0$ forces actual binary change indicators.
* The Gram identities of the matrix with entries $A_e(1-2f_e)$ force actual Hadamards.
* $f_e\prod_{\{i,j\}\text{ listed at }e}(1-x_i x_j)=0$ enforces the activation requirement.

The respective degree bounds are $2h,2h,h+2u$. Now any assignment of weight at most $h$ on $W$ can activate only $\binom h2$ pairs or fewer, all of weight strictly less than $d/\binom h2$. Fewer than $d$ cells can change, so the extended table equals $A$ by minimum distance. Each $f_e$ therefore vanishes on every input of weight at most its degree bound $h$. Evaluating on supports in increasing size shows inductively that all coefficients vanish. This proves the assertion.

The degree condition is on the **primary bits within the space of checks**. A single auxiliary read of a long parity can have high real degree after substitution. The obstruction also leaves open families that need only one productive active set for each transcript and can tolerate other large sets giving the center.

### Small replay and the missing condition

The order-sixteen check illustrates the parity chains, distance and a failure of orthogonality. It uses a four-term check split in two, eight equality checks and no spare free toggle. The common kernel consists of zero and the ten-bit all-ones vector. The replay also tests the three-edge path and both orientations of the lift on single changes through order 64. The asymptotic spreading and norm estimates above are probabilistic proofs.

~~~sh
python3 -B - <<'PY'
from itertools import combinations, product
pairs = list(combinations(range(10), 2))
words = []
for bits in product(range(2), repeat=11):
    x, z = bits[:10], bits[-1]
    checks = [x[0]^x[1]^z, z^x[2]^x[3]]
    checks += [x[0]^x[j] for j in (1,2,4,5,6,7,8,9)]
    word = sum((65535*b) << (16*(6+j)) for j,b in enumerate(checks))
    word += sum((x[i]*x[j]) << (16+p) for p,(i,j) in enumerate(pairs))
    words.append(word)
    if all(x) and not any(checks):
        last = (word >> 48) & 65535
        gram = sum((-1)**((i & 3).bit_count() + ((last >> i)&1))
                   for i in range(16))
print(len(set(words)), min((x^y).bit_count() for x,y in combinations(words,2)), gram)

possible = []
for i,x,y,z,w in product(range(2), repeat=5):
    e1,e2,e3 = (x,z,z) if not i else (y,y,w)
    s,t = (i if x else 1), (i if not w else 0)
    if (e1,e3,s,t) == (0,1,1,0):
        possible.append((i,e2))
assert set(possible) == {(0,1),(1,0)}

def W(d):
    return [[(-1)**((i&j).bit_count()) for j in range(d)] for i in range(d)]
def errors(A):
    return [[sum(x*y for x,y in zip(r,s)) - len(A)*(i==j)
             for j,s in enumerate(A)] for i,r in enumerate(A)]
def times(M,x):
    return [sum(a*b for a,b in zip(row,x)) for row in M]
cases = 0
for d in (2,4,8,16):
    A = W(d)
    for l in range(d):
        B = [row.copy() for row in A]
        B[(l+1)%d][l] *= -1
        D = [x+[s*v for v in y] for s in (1,-1) for x,y in zip(B,A)]
        F = [row+row for row in D]+[row+[-v for v in row] for row in W(2*d)]
        E,G = errors(B),errors(list(zip(*B)))
        f,g = errors(F),errors(list(zip(*F)))
        for i,j in product(range(4*d), repeat=2):
            assert f[i][j] == 2*E[i%d][j%d]*(i<2*d and j<2*d)
            assert g[i][j] == 2*G[i%d][j%d]*(i%(2*d)<d and j%(2*d)<d)
            assert f[i][j]%4 == g[i][j]%4 == 0
        assert times(F,[1]*(4*d)) == [
            2*(sum(x)+s*sum(y)) for s in (1,-1) for x,y in zip(B,A)] + [0]*(2*d)
        u,v = A[0],A[1]
        left,right = times(B,u),times(A,v)
        assert times(F,u+v+[0]*(2*d))[:2*d] == [
            a+s*b for s in (1,-1) for a,b in zip(left,right)]
        cases += 1
print(len(possible),cases)
PY
~~~

The output is `2048 16 -2` and `8 30`. The $-2$ is the dot product of columns zero and three after flipping the specified cells of Walsh. Whole-column toggles cannot repair the example. They leave the absolute inner products of distinct columns unchanged. Can an exact construction exploit high-degree auxiliary functions while keeping a small list of pairs whose exclusion still neutralizes each probe?
