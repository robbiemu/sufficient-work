# Many genuine row sums survive sparse observations

At a single completed table, [the certificate problem](../hs-structure/certificates.md)
asks how many entries force its row sums among sign Hadamards.
We construct a family where every sufficiently short list leaves many
**inequivalent** completions with many different products. It has an
$O(d\log d)$ distinguishing list. We then give an upper bound for
[hidden grids whose factors change between copies](#when-large-factors-change-between-copies).
There the factors can be arbitrary Hadamards. Neither argument charges
the work of finding a list for an arbitrary raw input in
[HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

## An obstruction at every intermediate radius

Let $s=2^h$ with $h$ even and sufficiently large, $d=s^2$, and
$L=\log_2 d$. There is a signed Walsh table $A$ of order $d$ with
column sums of magnitude $\sqrt d$, no zero row sums and row-sum peak
$O(\sqrt{d\log d})$. Fix **any** $L^2\le r\le d$ and any observations
of $A$ at at most $c d\log_2 r$ addresses, for a small absolute $c>0$.
Then there are $\exp(\Omega(r))$ different row-sum vectors, each
realized by $\exp(\Omega(r\log r))$ sign Hadamards agreeing on all
the observations. We can require all of the following.

* The vectors, including the original, have pairwise Euclidean distance
  $\Omega(\sqrt{rd})$. Each has peak $O(\sqrt{d\log d})$, no zero
  coordinates and the original residues modulo $4\sqrt s$.
* Every realizing table in the construction has the **same column
  sums** as $A$ and differs from $A$ in $\Theta(rd)$ entries.
* The tables can all be taken inequivalent under signed permutations
  of both axes, even allowing transpose and excluding the class of $A$.

At $r=d$ these are exponentially many separated products on actual
sign tables. The [packed witnesses](packed.md) concern a larger
power of $d$ in the observation budget, at other centers, with two
separate relaxations. We get an endpoint of order $d\log d$ using
a family with a matching upper bound. At $r=\sqrt d$ we get
$\exp(\Omega(\sqrt d\log d))$ inequivalent competitors **per product**
at distance of order $d^{3/2}$. The same $A$ works at every scale.
A deterministic adaptive path at $A$ specifies just such a set of
observations.

## The table and its alternatives

Write $W_{xc}=(-1)^{x\cdot c}$ on $h$ bits, and
$u(x)=(-1)^{x_1\cdot x_2}$ for the split into two equal halves.
Summing over the second half gives $Wu=\sqrt s\,u$.
Let $\sigma$ be a sign word to be chosen below. Use
$$
 B_{(a,x),(c,z)}
 =u(x)\sigma_c W_{x,\pi_a(c)}\,G_{az},\qquad
 G_{az}=u(a)W_{az}u(z),\qquad u(\pi_a(c))=u(c).                 \tag{1}
$$
Each $\pi_a$ is a permutation. At $A$ they are all the identity.
Different $a$ give orthogonal rows by summing over $z$. For equal
$a$ use Walsh orthogonality on the permuted columns. With
$\tau_a(j)=\sigma_{\pi_a^{-1}(j)}$, the row and column sums are
$$
 y_{a,x}=\sqrt s\,u(x)(W\tau_a)_x,\qquad
 b_{c,z}=s\,\sigma_c u(c).
$$
The second formula uses preservation of $u$ by every permutation.
It also gives a zero-probe optimum on the full flat input in this
known family. The public vector $b/\sqrt d$ is a sign mask and
$B(b/\sqrt d)=\sqrt d\,\mathbf1$ by orthogonality. This attains
the root mean square on every row, even though computing
$B\mathbf1$ exactly will require many observations.
An odd number of negatives in $\sigma$ gives $(W\tau_a)_x\equiv2\bmod4$,
since every Walsh row has an even number of negatives. For two outputs,
$$
 \|y-y'\|^2=4d\sum_a\operatorname{Ham}(\tau_a,\tau'_a).
$$
The distance in entries from $A$ equals $d/2$ times the total number
of moved labels across the permutations, by orthogonality of the
columns of $W$.

Reading the $h$ unit rows $x$ at $z=0$ for every $(a,c)$ determines
each $\pi_a(c)$ using the known signs. This costs $dh$ probes.
Thus even the family with every permitted permutation has an inexpensive
certificate. The problem below is to give many witnesses **after**
an arbitrary shorter list, losing neither the peak nor the number of
inequivalent realizations.

## A sign word that forces disjoint swaps

For each power of two $m=2^k$ between $L^2/2$ and $s$, split the $s$
labels into slices of size $m$ by fixing their first $h-k$ bits.
Use Walsh characters on the remaining bits inside a slice. The word
$\sigma$ will have the following property for all slices at once.

In a slice suppose there are at most $mk/8192$ tests. A test at label
$i$ asks that its image $j$ have the same value of a given Walsh
character as $i$. We also require $u(j)=u(i)$. A label is cheap if
it has at most $q=\lfloor k/128\rfloor$ tests. There are at most
$m/64$ other labels. For **every** real linear combination $p$ of slice
characters with absolute coefficient sum at most one, there is a matching
of at least $m/32$ disjoint pairs $(i,j)$ of cheap labels with
$$
 \sigma_i=+1,\quad \sigma_j=-1,\quad
 i\leftrightarrow j\text{ passes all tests and preserves }u,\quad
 |p(i)-p(j)|\le3\epsilon,\qquad \epsilon=256\sqrt{k/m}.           \tag{2}
$$

**Binary features.** For a slice label $j$ take all squarefree
monomials through degree $q$ on its $k$ bits, including one, and
place them in the half of a binary column $v_j$ indexed by $u(j)$,
leaving the other half zero. Its length satisfies
$$
 R=2\sum_{\ell=0}^q\binom{k}{\ell}\le m^{0.08}
$$
for large $k$, using $H_2(1/128)<0.08$ for binary entropy $H_2$.
Each cheap $i$ has a binary row $f_i$ with $f_i v_j=1$ exactly
for permitted destinations. Multiply the at most $q$ affine
match bits and reduce squares. In particular $f_i v_i=1$.

**Predicting a color from a subspace.** Suppose in a subset of cheap
labels no positive and negative pair can be swapped. Let $U$ be
the binary span of $v_i f_i$ for the positives in this subset.
Predict positive at $j$ if $v_j f\in U$ for some binary row $f$
with $fv_j=1$. This is correct on the subset. Indeed each negative
$j$ there has
$$
  \operatorname{tr}(v_i f_i v_j f_j)=(f_i v_j)(f_j v_i)=0
$$
for every positive generator. But
$\operatorname{tr}(v_j f v_j f_j)=1$ for the proposed certificate
of a positive. This contradiction proves the assertion. A padded
basis for $U$ takes at most $R^4$ bits. The predictor needs no
description of the tests or of the subset.

**Finding close pairs.** Approximate $p$ by the mean $P$ of
$N=\lfloor m/(128(k+2))\rfloor$ signed characters or zeros.
Choosing each character with probability its absolute coefficient
and using the remaining probability on zero gives expected mean
squared error at most $1/N$. Some such word has $|p-P|\le\epsilon$
off at most $m/64$ labels, since $1/(N\epsilon^2)\le1/64$ for
large $k$. Divide $[-1,1]$ into fixed bins of width at most
$\epsilon$ using $\lceil2/\epsilon\rceil$ equal intervals with a
fixed convention for endpoints.

Discard the exceptional and expensive labels. Within bins of $P$
take a maximal matching of allowed opposite-color swaps. Each
pair satisfies (2). If fewer than $m/32$ pairs were obtained, the
unmatched retained labels would admit the preceding predictor in
each bin, giving agreement with $\sigma$ outside fewer than $m/8$
labels. Send $P$ and one subspace per bin. This costs at most
$$
       N(k+2)+\lceil2/\epsilon\rceil R^4\le m/128+o(m)
$$
bits. For independent fair $\sigma$ the probability of any such
prediction on the slice is at most
$2^{m/128+o(m)+m H_2(1/8)-m}$. Summing over all slices and orders
costs $o(1)$ since $m\ge L^2/2$. With probability $1-o(1)$ also
$\|W\sigma\|_\infty\le3\sqrt{s h}$ by the sign tail bound.
Choose a word satisfying both conclusions and having an odd number of
negatives, an event of positive probability. This choice preceded all
the tests and functions $p$.

## Keeping the row sums small

Use one such slice, with its tests. Write $W_m$ for its Walsh
matrix. Every matching $M$ of permitted cheap opposite-color swaps
of size at least $m/32$ changes the word on the slice by a vector
$\Delta(M)$, with entry $-2\sigma_i$ on the matched labels and zero
elsewhere. For any real $z$ of $\ell_1$ norm at most one, take
$p=W_m^\top z$ in (2). Some matching has
$$
 z^\top W_m\Delta(M)\le6\epsilon |M|\le3\epsilon m.
$$
Hence the convex hull of the $W_m\Delta(M)$ meets
$[-3\epsilon m,3\epsilon m]^m$. Otherwise strict separation,
normalizing the functional by its $\ell_1$ norm, contradicts this
inequality.

Take edge weights given by **half** the convex combination of the
matchings at such a point. The weights form a fractional matching
on the bipartite graph of permitted cheap opposite-color swaps.
Its vertex degrees $b_i$ are at most $1/2$, and its total edge weight
is at least $m/64$. The factor $1/2$ leaves room for many outcomes.

Here are details of rounding. On a cycle of fractional edges
alternately increase and decrease the weights. If there is no cycle,
use a path between leaves of a nontrivial component of the fractional
edges. In either case move to a maximal step in one of the two
directions keeping weights in $[0,1]$, randomly choosing the
direction to preserve each expectation. Internal degrees are unchanged.
Each path endpoint has only its one fractional incident edge with
positive weight, since a degree is at most one. Thus the degree
constraints hold and at least one more edge becomes integral. At
termination write $I_i$ for the matched indicators.

For any subset $S$ of one color, the product of its current degrees
has nonincreasing conditional expectation. When two of them can
change they are endpoints on the same side, so the path is even
and their changes are opposite. The same proof works for complements.
Consequently
$$
 \mathbb E\prod_{i\in S} I_i\le\prod_{i\in S} b_i,\qquad
 \mathbb E\prod_{i\in S}(1-I_i)\le\prod_{i\in S}(1-b_i).
$$
Expanding the exponential moment as a product of $1+(e^t-1)I_i$
for $t\ge0$ bounds it by the independent Bernoulli moment. Applying
the same argument to complements gives the two-sided Hoeffding
bound $2\exp(-2v^2/m)$ at deviation $v$ for the count in any
one-color set.

Take $v=2\sqrt{mk}$. Simultaneously with probability $1-o(1)$
the matching has size at least $m/128$ by counting its positive
vertices, and the actual Walsh change in every coordinate differs
from its mean by at most $8v$. Indeed split each coordinate into
the four sets given by $\sigma_i$ and its Walsh sign, and sum the
tail bounds over at most $4m+1$ counts. The mean Walsh change is
bounded by $3\epsilon m/2$. Thus the total change has peak
$O(\sqrt{mk})$. A full Walsh character on this slice is a slice
character up to sign, so this bounds the change on every full row.

Each resulting word determines the matched positive labels. For a
good outcome these include at least $m/128$ prescribed vertices,
whose joint probability is at most $2^{-m/128}$. Hence at least
$2^{m/128-1}$ different good words occur. Each differs from the
initial word on at least $m/64$ labels.

## Many realizations of each word

Fix any permitted permutation $\pi$ giving one such word on the
slice. Select at least $m/3$ cheap physical labels with a common
color $\sigma_i$. On these labels form the binary matrix
$C_{ij}=f_i v_{\pi(j)}$. Its diagonal is one and its rank is
at most $R$. Join $i\ne j$ if $C_{ij}=C_{ji}=1$. On an independent
set the entrywise product $C\odot C^\top$ restricts to the identity.
This product has rank at most $R^2$ by expanding a rank decomposition,
so every independent set has size at most $R^2$.

Any $n\ge m/5$ remaining vertices have $\Omega(m^2/R^2)$ edges.
Indeed ordering the vertices randomly and retaining those first in
their closed neighborhood gives an independent set of expected size
$\sum_i 1/(1+\deg i)\ge n^2/(n+2|E|)$. Successively choose
$\lfloor m/16\rfloor$ disjoint edges. Dividing by the factorial of
their number still gives $\exp(\Omega(m\log m))$ matchings.
Interchange the assigned images of $\pi$ on each chosen pair.
Each new assignment satisfies all tests, preserves $u$, and has
the same output word since the two physical colors agree.
Different matchings give different assignments. This works also
from the identity permutation, giving the original word with
exactly $2\lfloor m/16\rfloor$ moved labels on each selected slice.

## Combining the slices

If $r<s$ use the largest power of two $m\le r$ and one slice in one
group $a$. If $r\ge s$ use $m=s$ and
$g=\min(\lfloor r/s\rfloor,s/2)$ distinct groups. Write $g=1$ in
the first case. Always $gm=\Theta(r)$ and $\log m=\Theta(\log r)$.
A probe in (1) imposes one character test on the image of $c$ in
its slice. There are $d/m$ group-slice pairs. For sufficiently small
$c$ in the probe budget, at least half the pairs have at most
$mk/8192$ tests. Take the indicated number of these pairs, fixing
the permutation elsewhere. No group uses two slices.

The product set of good words on these $gm$ labels has size at least
$2^{gm/128-g}$. Greedily keep words at pairwise Hamming distance
at least $\delta gm$ for small fixed $\delta>0$. Each choice removes
at most $2^{H_2(\delta)gm}$ words, leaving $\exp(\Omega(r))$ choices.
Every word is already at distance at least $gm/64$ from the original.
The formulas after (1) give all the claimed bounds on distances,
residues and peaks, since $\sqrt{mk}\le\sqrt{s h}$. For each word
we have $\exp(\Omega(r\log r))$ different labelled tables. We next
bound how many could coincide under the two signed axis actions.

## Counting the classes

Two signature observations will also be useful for the upper bound.

1. In any sign Hadamard of order $s$, $O(\log(2s))$ rows separate
   the $2s$ oriented columns. For independent uniform draws two
   distinct nonopposite columns have equal restrictions with probability
   $2^{-t}$ at $t$ draws, so a union bound suffices. Between two
   given tables there are at most $\exp(O(\log^2(2s)))$ ways to
   map one to the other by signed permutations. The signed images of
   these rows force the entire column map, then the row map.
2. In a fixed order-$d$ table there are at most $\exp(O(L^2))$
   unordered pairs of row and column partitions exhibiting (1)
   up to signed permutations. Here “unordered” means group names are
   omitted on each axis. By [grid signatures](../kh-sprint-2026-12-19/h1/grids.md#recovering-both-partitions-from-the-center)
   name $O(\log s)$ physical rows within one group whose restrictions
   separate the column groups up to sign. Such rows exist by the first
   observation on that group's factor. Their signatures recover the
   column partition. On any one whole column group, equality of rows
   up to sign recovers the row partition by orthogonality in $G$.

Fix a table in one equivalence class, trying it and its transpose.
Transport the partitions of a target in the construction back to this
table. Given these partitions, take one representative of each row
group and all columns of one column group. This is a signed copy of
$G$, so the first observation bounds the number of row-group
labellings by $\exp(O(\log^2 s))$. At a fixed unmodified group
$a$ take all its rows and one representative of every column group.
This is a signed copy of $W$, with the physical column groups in
the common order of $c$ up to the unknown permutation. The same
bound now applies to their labellings. Such an unmodified group
exists because $g\le s/2$, and the modified groups were fixed when
choosing the slices.

Finally repeat the latter restriction in each modified group.
With the column groups now labelled, each possible $\pi_a$ is the
column permutation in a signed equivalence to $W$. Independent
column signs from the chosen representatives are harmless. There
are at most $\exp(O(\log^2 s))$ choices per modified group.
This bounds the number of our tables in one whole class by
$$
                    \exp(O((g+1)L^2)).
$$
The logarithm is $o(r\log r)$ even at $r=L^2$. Thus each output
has $\exp(\Omega(r\log r))$ distinct classes. Since there are at
most $2^{gm}$ output words considered here, we may discard the class
of $A$ and select disjoint collections of classes for all outputs,
decreasing the constant in the exponent. This proves the claim.

## A small example and a failed swap

At $s=16$ take $\sigma$ negative at zero only. Test $x=1$ in every
group. In group $a=0$ swap labels 0 and 2. Also swapping 4 and 8
leaves this new output unchanged, since both physical colors are
positive. The two tables have different ranks after dephasing in bits,
which proves inequivalence. Swapping 0 and 10 alone passes the
character tests but fails to preserve $u$, and the column sums change.

Run this block with Python 3 and its standard library. The five
tables are the center, the first two alternatives, the swap of 0
and 4, and the failed swap. The output gives dephased binary ranks
`[8, 9, 10, 9, 9]`, distances from the center
`[256, 512, 256, 256]` and squared output distances for the three
successful swaps `[2048, 2048, 2048]`. Dephasing takes the rectangle
parities against two anchors. Its rank is independent of the anchors
since changing either anchor takes differences spanning the same
row or column difference space. The check tests the table identities
and the role of the color and $u$ constraints. It does not test the
asymptotic incompressibility or packing argument.

~~~sh
python3 -B - <<'PY'
s = 16
d = s*s
def chi(x,y):
    return (-1)**((x&y).bit_count())
def u(x):
    return chi(x,x>>2)
def rows(swaps):
    p = list(range(s))
    for i,j in swaps:
        p[i],p[j] = p[j],p[i]
    return [[u(x)*(1-2*(c==0))*chi(x,p[c] if a==0 else c)
             *u(a)*chi(a,z)*u(z) for c in range(s) for z in range(s)]
            for a in range(s) for x in range(s)]
def bits(v):
    return sum((x<0)<<j for j,x in enumerate(v))
def check(M):
    m = list(map(bits,M))
    assert all((r^t).bit_count()==d//2
               for i,r in enumerate(m) for t in m[:i])
    base = {}
    for r in m:
        r ^= m[0]
        if r&1:
            r ^= (1<<d)-1
        while r and r.bit_length() in base:
            r ^= base[r.bit_length()]
        if r:
            base[r.bit_length()] = r
    return len(base)
def sums(M):
    return list(map(sum,M))
A,B,C,D,E = map(rows,[[],[(0,2)],[(0,2),(4,8)],[(0,4)],[(0,10)]])
print(list(map(check,[A,B,C,D,E])))
print([sum((bits(x)^bits(y)).bit_count() for x,y in zip(A,M))
       for M in (B,C,D,E)])
assert all(A[a*s+1]==M[a*s+1] for M in (B,C,D,E) for a in range(s))
assert all(sums(zip(*M))==sums(zip(*A)) for M in (B,C,D))
assert sums(zip(*E))!=sums(zip(*A))
assert sums(B)==sums(C) and len({tuple(sums(M)) for M in (A,B,D)})==3
assert all(y!=0 and (y-x)%16==0 for M in (B,C,D)
           for x,y in zip(sums(A),sums(M)))
print([sum((x-y)**2 for x,y in zip(sums(A),sums(M))) for M in (B,C,D)])
PY
~~~

## When large factors change between copies

Here is a broader upper bound. Use [hidden rank-one grids](../kh-sprint-2026-12-19/h1/grids.md)
with arbitrary depth. At an internal node of order $n=RC$,
$R,C\ge2$, allow signed permutations and transpose of
$$
 B_{(a,b),(c,j)}=F_a[b,c]G_c[a,j].
$$
The $R$ children $F_a$ have order $C$ and the $C$ children $G_c$
have order $R$. Each leaf is an arbitrary sign Hadamard of its
own order. An occurrence counts separately even for identical leaves.

For each leaf order $s$ form a graph on **all** its occurrences
across the tree. Join two if they differ in at most $ps$ entries
after signed permutations and optional transpose. Require every
component to contain at least $s/\lambda$ occurrences, where
$p\ge0$, $\lambda\ge1$. Existence of one such tree suffices.
No factors, coordinate groups, tree or graph need be supplied.

**Bound.** Put $L=\log_2 d$ for root order $d\ge2$. In any ball
of radius $Kd$ around any sign table, $K\ge1$, the log count
of these labelled Hadamards is $O(KD)$ with the following $D$.

| Allowed representation | $D$ |
| --- | --- |
| One grid with all children leaves | $(1+p^2)L^2+\lambda$ |
| Arbitrary depth | $(1+p^2)L^2+\lambda L$ |

Consequently $O(dD)$ addresses distinguish any fixed Hadamard
from every different member, by uniform sampling and the union
bound on shells $2^i d\le\operatorname{dist}<2^{i+1}d$. The
[local-count tree](../kh-sprint-2026-12-19/h1/local_tree.md)
gives $O(dD)$ adaptive probes for identification under the promise.
Both allow exhaustive computation. For two arbitrary factors of
order $\sqrt d$, each repeated $\sqrt d$ times with independent
signed permutations, this gives $O(d\log^2 d)$ probes without a
pilot group. The [charged algorithm](../hs-structure/frames.md)
uses a supplied group and a more restricted wiring.

**Exposing the tree.** At a node put $\rho=\operatorname{dist}(B,Z)/n$
for the current known sign center $Z$. Stop when $\rho<1/2$ since
distinct sign Hadamards differ in at least their order of entries.
Call all visited nonstopped nodes active. Orient each active split
with $R\ge C$, and write $w=\log_2 n$, $g=\log_2 R$, $k=\log_2 C$.
The [partition description](../kh-sprint-2026-12-19/h1/grids.md#recovering-both-partitions-from-the-center)
costs $O(\rho wk)$ bits. In brief, send $O(k)$ rows in one group
separating column groups up to sign, with $O(\rho k)$ errors
against $Z$, by averaging. A column group with at most $\rho R$
errors then identifies row groups by projective distance below
$R/4$ off the $O(\rho)$ rows with at least $R/8$ errors. Name
those rows and a representative of each of their groups.

Extract the two sets of children by **plain restrictions** to
$b=b_0$ for $G_c$ and $j=j_0$ for $F_a$, doing this for $B$ and
$Z$. These children of $B$ differ from the originals only by
signed permutations, allowing transpose when reorienting. To
reassemble multiply their entries and the common anchor
$B_{(a,b_0),(c,j_0)}$ in that block. Send the $e$ anchor errors
against $Z$ explicitly. This adjustment to [child extraction](../kh-sprint-2026-12-19/h1/grids.md#extracting-child-centers)
keeps both expected child costs small. For independent uniform
anchors the expected sum of child radii on **each** side is $\rho$,
and $\mathbb E e=\rho$, by counting the sampled fractions.

Set $P(w)=Lw+w^2$. Since $P(w)-P(g)-P(k)=2gk$ and $w\le2gk$,
choose anchors satisfying
$$
 \sum_{\rm children}\rho_i(P(w_i)+w/8)+we/4\le \rho(P(w)-gk).
$$
The expectation proves existence since the new terms cost
$\rho w/2$ in expectation. Telescoping pays $O(KL^2)$
bits for partitions, anchors, their errors and node headers,
and gives $\sum_{\rm active\ leaves}\rho_i P(w_i)\le2KL^2$.
List the slots and flags of active children at $O(w)$ bits
apiece in the parent, paid for by $\rho_i w/8$ since
$\rho_i\ge1/2$. There are $O(KL^2)$ active internal nodes
and $O(KL)$ active leaves. All stopped children are now recoverable
from their centers. For a single grid instead minimize the sum
of both child radii and $e$, at most $3K$. This pays $O(KL^2)$
for the whole description so far, with $O(K)$ active leaves.

**Recovering a reference inside a stopped subtree.** A leaf
strictly below a stopped node can still serve as a neighbor.
Name the stopped root via its active parent and child slot.
In the known table there send one path, using the exact
partition signatures from the class count at each split.
They take $O(wk)$ bits including child index, orientation and
anchors, since only $O(k)$ signature rows are needed. Even down
the larger child, $w^2-g^2\ge wk$. Thus $O(L^2)$ bits recover
the desired leaf up to the allowed equivalence. In a single
grid a stopped child itself costs just one index.

**Paying for the changes.** In every component touching an
active leaf, root a spanning tree at an inactive occurrence if
one exists. Otherwise take the active leaf of least $\rho_i$.
The latter root of order $s$ costs
$$
 O(\rho_i^2\log^2(2s/\rho_i))=O(s\rho_i)
   =O\left(\lambda\sum_{\rm component}\rho_j\right)
$$
bits by the [cofactor count](../kh-sprint-2026-12-19/h1/cofactors.md)
about its own center. Here $x\log^2(2/x)$ is bounded on $(0,1]$.
This is where the component size is used.

Process the other **active** leaves in tree order, naming their
parent by index if active or by the stopped path above otherwise.
A signed copy of that parent, possibly transposed, lies within
$(p+\rho_i)s$ of the child's center. Choose it by the
[one-orbit count](../hs-transcripts/templates.md#a-sharper-count-inside-one-orbit),
then choose the child within $ps$ by cofactors. Together this
costs $O((1+p^2+\rho_i)w_i^2)$ bits, where $w_i=\log_2 s$.
Radii can be specified as integer distances. All choices may
use indices in finite lists. No inactive path is required for
a component with only active leaves. In the single-grid case even
an inactive parent takes just one index. At arbitrary depth there is
a final economy. When an inactive parent is needed and $\rho_i w_i\le L$,
send the child directly by cofactors about its center, at cost
$O(\rho_i^2 w_i^2)\le O(\rho_i Lw_i)$. Otherwise the stopped path
costs $O(L^2)\le O(\rho_i Lw_i)$. Active-leaf references and
their order cost $O(L)$ per active leaf. The potential thus pays
for all the references within $O(KL^2)$ bits. Summing the change
costs and the component roots gives the two rows of the table.

## How far consecutive legal changes can travel

A connected component need not have a common nearby prototype.
Let $T$ be **any** order-$q$ sign Hadamard, let $t$ be a sufficiently
large power of two with $t\ge 8q$, and set $s=qt^2$. Use order-$s$
leaves
$$
 T_{ij} W_t[x,b] W_t[a,y]\,e_{i,a,b},
$$
with rows $(i,x,a)$, columns $(j,b,y)$, and arbitrary signs $e$.
Row orthogonality follows by summing first over $j$, then $y$,
then $b$. Changing one sign $e$ flips exactly $s$ cells.

Begin with all signs positive. End with $e_{i,a,b}=E_{a,b}$
independent of $i$. Choose $E$ so that for distinct $a_1,a_2,a_3$
and $a_4=a_1+a_2+a_3$ every Walsh coefficient of the product of
these four rows has magnitude at most $t/2$ in the raw convention.
Independent signs work with positive probability by a union bound
$2t^4 e^{-t/8}<1$. We can normalize the first row and column to
positive without affecting this condition. The walk uses at most
$q(t-1)^2<s$ steps. Include all successive tables, padding with
repetitions to $s$ leaves. They can be the $F_a$ children of a
single order-$s^2$ grid, with $G_c$ all copies of another arbitrary
order-$s$ Hadamard. This has $p=\lambda=1$.

At the start there are $s^3/q$ ordered row triples whose first
two $i$ indices agree. Their products are rows of the table by
Walsh addition. Each of the four roles, including the resulting
row, is uniform over all rows. This remains true up to sign under
signed permutations, also starting from the transpose. At the
end only $3s^3/t$ triples at most can have raw peak above $s/2$.
Indeed with three distinct $a$ indices the $y$ sum forces the
fourth and the hypothesis on $E$ applies. Thus among the starting
quadruples at least a $1-3q/t$ fraction lose at least $1/2$ in
absolute normalized correlation. Changing a fraction $\delta$
of table entries can alter those correlations by at most $8\delta$
on average by uniformity of each role. The endpoint distance
even up to equivalence is therefore $\Omega(s^2)$. Since the
distance to the initial orbit changes by at most $s$ per step,
the walk visits $\Omega(s)$ inequivalent leaves.

The following Python 3 check prints `128 56 4`. It verifies every
intermediate row Gram matrix, the trade areas and the required peak
of a small choice of $E$ over the field of eight elements. Here
$t=8$, $q=2$ still give $1-3q/t>0$.

~~~sh
python3 -B - <<'PY'
from itertools import product, combinations
q,t = 2,8
s = q*t*t
def mul(a,b):
    v = 0
    while b:
        if b&1:
            v ^= a
        a = (a<<1)^(11 if a&4 else 0)
        b >>= 1
    return v
def cube(a):
    return mul(a,mul(a,a))
def e(a,b):
    return mul(cube(a),cube(b))&1
def chi(a,b):
    return (a&b).bit_count()%2
labels = list(product(range(q),range(t),range(t)))
M = [sum((chi(r,j)^chi(x,b)^chi(a,y))<<i
         for i,(j,b,y) in enumerate(labels)) for r,x,a in labels]
def check():
    assert all((x^y).bit_count()==s//2 for x,y in combinations(M,2))
check()
count = 0
for r,a,b in labels:
    if not e(a,b):
        continue
    mask = sum((v==b)<<i for i,(j,v,y) in enumerate(labels))
    rows = [i for i,(j,x,u) in enumerate(labels) if (j,u)==(r,a)]
    assert mask.bit_count()*len(rows)==s
    for i in rows:
        M[i] ^= mask
    check()
    count += 1
peak = max(abs(sum((-1)**(e(i,b)^e(j,b)^e(k,b)^e(i^j^k,b)^chi(x,b))
                   for b in range(t)))
           for i,j,k in combinations(range(t),3) for x in range(t))
print(s,count,peak)
PY
~~~

The scales in the graph assumption matter. Without neighbors,
a single changed factor can be an arbitrary smaller sign Hadamard
as in the [repeated-row construction](../kh-sprint-2026-12-19/h1/extensions.md#lower-examples).
At a specified hidden grid, can one still obtain cheap hits when
many such factors have small components and the exposed placements
themselves depend on the competitor?
