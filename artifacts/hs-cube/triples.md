# What a peak and the rest of its product can reveal

The [brief](../../records/7725d63d-4908-428d-8d3e-359e672a6b75.md)
identifies the external guidance from ChatGPT 6.3 Pro. Under robbiemu's
direction to continue the cube investigation, this note checks and derives
the alternative in §1 and the adversary and residual test in §2. The
**exact minimax value** below and the small exhaustive checks are additions
by the independent Codex agent reviewing those sections.

Let $A$ be a raw sign Hadamard of order $n=2^k$ with rows $a_p$, and
$U=A/\sqrt n$. The [zero-score experiment](../../docs/hs-structure.md#exact-next-experiment)
asks for large squared length in the two boxes
$$
                \|x\|_\infty,\ \|Ux\|_\infty\le1 .
$$
We count a full product by $A$ or $A^\top$ on polynomially bounded
integers separately from [exact-real work](../kh-sprint-2026-12-19/h1/scan.md#statement).
For example a transpose unit query supplies a row. A scalar observation
supplies one entry. We specify a different oracle for peak feedback below.

## A sign word or three rows

Fix an anchor row $a_0$ in advance, relabelling it if necessary. Take an
integer $\sqrt n\le h\le\sqrt n\,\mathrm{polylog}(n)$ with the polylogarithm
fixed. Define
$$
  P(z)=\|Az\|_\infty,\qquad D=(k+1)h,\qquad
  M=\sqrt{2n\ln(8n)},\qquad L=M+2D .
$$
For all sufficiently large $n$ there is a deterministic procedure with
$\mathrm{polylog}(n)$ full products, no additional entry queries and
$\widetilde O(n)$ auxiliary work returning one of the following.

* A sign word $z$ with $P(z)\le L$. Take $x=\sqrt n\,z/P(z)$ since
  $P(z)\ge\sqrt n$ by Parseval. Its squared length is $n^2/P(z)^2$,
  at least $\Omega(n/\log^2 n)$ for $h=\lceil\sqrt n\rceil$.
* Three distinct physical rows including the anchor whose componentwise
  product $z$ satisfies
  $$
                     L<P(z)<n-2h.                                  \tag{1}
  $$
  The procedure also gives $Az$. Any maximizing row is a fourth distinct
  row, since the correlation with any of the three reduces to an inner
  product of the other two.

In particular a gap excluding (1) for one **known** anchor suffices.
The bounds concern the maximum absolute correlation of each triple over
the whole table. The target is squared length. Few coordinates of the
scaled word may be tight.

### Accumulating generators

Write $d_\pm$ for Hamming distance minimized over an overall sign. With
$t$ rows acquired after the anchor, label column $j$ by $b_j\in\mathbb F_2^t$
using $(-1)^{b_{ji}}=a_i(j)a_0(j)$. Use $\chi_\ell(b)=(-1)^{\ell\cdot b}$
and consider the implicit words
$$
                     w_\ell(j)=a_0(j)\chi_\ell(b_j).
$$
For $t=0,\ldots,k$ make a sign trial $s$ whose correlations with all
current words are at most $M$ in absolute value. Pair columns in each
label class and assign opposite signs to $s_j a_0(j)$ in each pair.
At most one singleton remains per label. On the indicator of the
singleton labels use the [Walsh selector](../../records/73193263-8646-4757-b4e3-57aab9e79b51.md)
at width $2^t$ to choose the remaining signs of $s_j a_0(j)$. With $b$
singletons the raw peak bound $\sqrt{2b\ln(4\cdot2^t)}$ suffices.
Skip this step when $b=0$. Pairing and signing cost $\widetilde O(n)$.

If $P(s)\le L$, return $s$. Otherwise acquire a maximizing row
$a_{t+1}$ by transpose unit query. Changing at most $D$ signs can change
a correlation with $s$ by at most $2D$. Thus $a_{t+1}$ is farther than
$D$ from every old word up to sign. Each new word is an old word times
$a_{t+1}a_0$, with products understood componentwise. Its distance from
the anchor up to sign is precisely the old word's distance from
$a_{t+1}$. By induction every nonzero label is farther than $D$ from the
anchor. Cancelling common factors gives the same separation for every
pair of distinct labels.

After $k+1$ failures there are $2n$ labels. We need to find a word
farther than $D$ from **every** signed physical row without writing out
the array of all words.

### Finding an unrepresented label

The unnormalized Walsh transform of the label histogram gives all the
biases $\langle w_\ell,a_0\rangle$. If a nonzero label has absolute bias
above $2D$, take it. Separation handles the anchor and orthogonality to
the anchor rules out proximity to every other signed row.

Assume now that all nontrivial biases are bounded by $2D$. Let $B$ be
the largest power of four at most $n^2/(2^{18}D^2)$. Eventually $B\ge4$
and $G=2n/B=O(D^2/n)$ is polylogarithmic. Split $b_j=(v_j,u_j)$ in
binary spaces of sizes $B,G$ and write the word labels as $(i,g')$.
On the prefix define $c(v)=(-1)^{v_1\cdot v_2}$ for equal halves
$v_1,v_2$. Its unnormalized Walsh transform is $\sqrt B\,c$, since
summing in $v_2$ forces $v_1$ to equal the second half of the frequency.

For a suffix $g$ and prefix shift $z$ use the sign query
$$
          q_{g,z}(j)=a_0(j)\chi_g(u_j)c(v_j)\chi_z(v_j).
$$
Put $m_\delta(v)=\sum_{j:v_j=v}\chi_\delta(u_j)$ and
$e_\delta(v)=m_\delta(v)-1_{\delta=0}n/B$. If $E_\delta$ denotes
the unnormalized Walsh transform of $c e_\delta$ on the prefix, grouping
the columns by $v$ gives
$$
 \langle w_{i,g'},q_{g,z}\rangle
       =1_{g=g'}\frac{n}{\sqrt B}c(i+z)+E_{g+g'}(i+z).              \tag{2}
$$
The transform of $e_\delta$ is the bias slice indexed by $\delta$ with
the global constant coefficient removed. Parseval twice gives
$\sum_v e_\delta(v)^2\le4D^2$ and $\sum_i E_\delta(i)^2\le4BD^2$.
In particular
$$
 T_\delta=\{i:|E_\delta(i)|>n/(8\sqrt B)\},\qquad
 \frac{|T_\delta|}{B}\le\frac{256 BD^2}{n^2}\le\frac1{1024}.
$$
The histogram counts all repetitions. Transforms on the suffix at each
prefix and then on the prefix at each suffix compute the arrays in
$O(n\log n)$ work.

Give each pair $(\delta,i)$ weight one. In each of $R=32(k+1)$ rounds
choose a shift $z$ minimizing the total weight with $i+z\in T_\delta$,
and double the weights of those pairs. Repeated shifts are allowed.
The average over $z$ bounds the minimum by $1/1024$ of the total, so the
final total is at most
$$
                2n(1+1/1024)^R < 2^{R/8}.
$$
Indeed $\log_2(1+1/1024)<1/512$ and $\log_2(2n)=R/32$.
Each pair is hit on fewer than $R/8$ rounds. Compute all scores at once
by summing over $\delta$ the XOR convolutions of the current weights with
$1_{T_\delta}$. Walsh transforms, pointwise products and an inverse
transform cost $O(GB\log B)$ work per round with $O(\log n)$ bit integers.

Query all groups on these shifts and also on each $z+e_j$ for prefix
unit vectors $e_j$. Consider a row within $D$ of $\pm w_{i,g'}$.
Its response differs from the corresponding signed value of (2) by at most
$2D\le n/(256\sqrt B)$. For each $g$, outside fewer than $R/8$ bad
rounds the other error is at most $n/(8\sqrt B)$. Thus $g'$ is the
unique group whose base response exceeds $n/(2\sqrt B)$ in magnitude
on a majority of rounds. In that group compare the signs at $z$ and
$z+e_j$. Except on fewer than $R/4$ rounds both $i$ and $i+e_j$ avoid
the bad set after shifting. The sign product is then
$c(i+z)c(i+z+e_j)$, the sign of the opposite-half bit of $i+z$.
Removing the known bit of $z$ and taking majorities recovers $i$.
The row's overall sign cancels.

Assign at most one label to each row. Discard ambiguous groups and use
fixed tie rules for all other choices. Every label within $D$ of a signed
row must be assigned, so any of the at least $n$ unassigned labels works.
This uses $GR(1+\log_2 B)$ forward products. Query construction and decoding
each cost $\widetilde O(n)$ per product, still $\widetilde O(n)$ in total.
All indices are short. Binary characters can be generated recursively.

### Turning the missing label into a triple

Starting with $a_0$, multiply successively by the generators $a_i a_0$
selected by the missing label. Keep a signed physical row between steps.
At each step measure the product of the current signed row with the next
generator. A peak at most $L$ ends the search with a sign word. A peak at
least $n-2h$ gives a signed maximizing row within $h$ flips, by the
Hamming distance formula. Fetch that row and continue. In the open
interval (1) return the three physical indices, undoing the overall
sign on the measured product if needed. Repeated indices would give
peak $n$.

Multiplication by signs preserves Hamming distance. If every step used
the row replacement, the missing word would be within $(k+1)h=D$ of a
signed row, a contradiction. This final stage costs at most $k+1$ products
in each orientation. All product inputs so far have entries in
$\{0,\pm1\}$.

Signed and permuted Walsh tables have exact closure. If each physical row
is within $e$ flips of its counterpart in such a table, the corresponding
four rows give the replacement bound $4e$ by the triangle inequality.
Take $h\ge4e$ in the stated range. At the opposite extreme, the
[partial spread centers](../kh-sprint-2026-12-19/h1/spread.md#a-sign-table-with-small-four-column-sums)
chosen to satisfy the distinct four-column estimate also satisfy its row
version by symmetry. Any three distinct rows give raw peak
$O(\sqrt n\log^2 n)$ and hence squared length $\Omega(n/\log^4 n)$
with three transpose unit queries and one forward product.

## Feedback from a maximizing line

Use raw Walsh matrices $R_\ell$, normalized $W_\ell=R_\ell/\sqrt\ell$,
dyadic $r,s$ with $n=rs$, and independent private signs
$\sigma_{ab}$ in an $s$ by $r$ array. All index ranges start at zero.
The public layout is
$$
              A_{(a,u),(b,v)}=R_r[u,b]\,\sigma_{ab}\,R_s[a,v].       \tag{3}
$$
On each input block $x_b$ the first transform produces
$y_{ab}=(W_s x_b)_a$. Multiply by $\sigma_{ab}$ and apply $W_r$ over $b$
for each fixed $a$. This proves orthogonality for every completion.

Allow a deterministic algorithm arbitrary real queries in either
orientation and unlimited auxiliary computation. One request returns the
least index attaining the absolute maximum, its signed value and the
entire physical row or column determining it. A direct request for any
one row or column also costs one. These are the only observations.
The algorithm must give **one** vector $x$ satisfying the forward boxes
on every instance.

### A transcript with independent free signs

Keep a subfamily where specified rows $I$ and columns $J$ of $\sigma$ are
fixed and all other cells are free. For a peak request take the largest
attainable absolute value over the subfamily and the least coordinate
attaining it anywhere. Choose a witnessing completion. Freeze just its
row of $\sigma$ for a forward request or its column for a transpose
request. This fixes the entire reported physical line and signed value.
No remaining completion can exceed the chosen maximum or tie it at an
earlier coordinate. A direct request simply fixes the required line.
A report of the first $p$ maxima in order can be charged as $p$ steps
excluding the previously selected indices within that report.

After at most $T$ requests we have $|I|+|J|\le T$. The same returned
$x$ must work on the whole subfamily. On each fixed column, energy in $y$
is at most $s$ by the input box. On each fixed row it is at most $r$ by
the output box. For $a\notin I$, the zero frequency of $W_r$ lets the
free signs reinforce the contribution from $J$. Consequently
$$
 \sum_{b\notin J}|y_{ab}|\le\sqrt r,\qquad
 \sum_{b\notin J}|y_{ab}|^2\le\sqrt s\sqrt r
$$
using $|y_{ab}|\le\sqrt s$. Parseval and an upper bound counting the
intersection twice give
$$
 \|x\|^2
 \le s|J|+r|I|+(s-|I|)\sqrt n
 \le s\sqrt n+\max(r,s)T .                                          \tag{4}
$$
For $0<\alpha\le1$ with $\alpha\sqrt n\ge4$, choose dyadic
$\alpha\sqrt n/4\le s\le\alpha\sqrt n/2$. Then $r=n/s\ge s$.
A guarantee of $\alpha n$ forces $T\ge\alpha s/2\ge\alpha^2\sqrt n/8$.
In particular any fixed inverse-polylogarithmic fraction requires
polynomially many requests. This argument allows genuinely adaptive
choices. It does not bound algorithms keeping additional statistics of
the products.

### Exact minimax value for a square ratio

Here is the additional result from this review. Suppose $q=r/s$ is a
power of four at least four. For integer $0\le T\le s$, the largest
worst-case squared length guaranteed with at most $T$ requests is
$$
                         s\sqrt n+(r-\sqrt n)T .                    \tag{5}
$$
The first inequality of (4) proves the upper bound since
$r-\sqrt n=s(q-\sqrt q)\ge s$. For the matching strategy, read physical
rows $(a,0)$ for $T$ distinct $a$. Restricting to $v=0$ reveals those
$T$ rows of $\sigma$.

Write $b=(c,j)$ with $q$ values of $c$ and $s$ of $j$. Route block $b$
only to output group $a=j$ by taking
$x_{b,v}=\lambda_b R_s[j,v]$. Its only nonzero possible first-stage
entry is $\sqrt s\,\lambda_b$ at $a=j$.

* For a learned $j$, take $\lambda_b=\sigma_{j,b} f(c)$ with
  $f(c)=(-1)^{c_1\cdot c_2}$ on two equal halves. After sign cancellation
  the raw order-$q$ Walsh peak of $f$ is $\sqrt q$. The normalized
  output magnitude throughout that group is $\sqrt{s/r}\sqrt q=1$.
  Those input blocks supply energy $sq=r$.
* For each remaining $j$, use $\lambda_b=1$ for any $\sqrt q$ choices
  of $c$ and zero elsewhere. The triangle inequality bounds the normalized
  peak by $\sqrt{s/r}\sqrt q=1$ for all unknown signs. This supplies
  energy $s\sqrt q=\sqrt n$.

The input blocks and output groups are disjoint across $j$. This attains
(5) using $O(n\log(2n))$ or less work. At $T=s$ the energy reaches $n$,
the input-box maximum, which also settles all larger budgets.

**Order 16.** Take $r=8,s=2$. Each $j$ has four blocks of two signs.
With no information, activate two of the four blocks in each group.
Their signed contributions have magnitudes $1/2$ each, so even perfect
alignment is safe. Learning one private row allows all four blocks of
that group with the bent signs $(1,1,1,-1)$ after cancellation. Every
Walsh coefficient of these signs has magnitude two. The guaranteed
squared lengths at budgets $0,1,2$ are exactly $8,12,16$.

### What full access changes

One forward product on $x_b=e_0$ gives $R_r\sigma_{a,:}^\top$ in each
group $a$. Invert with Walsh transforms in $O(n\log(2r))$ work.
Alternatively the $n$ physical entries at $u=v=0$ read all the private
signs directly. When $r\ge s$, the all-learned construction applies.
For odd $\log_2 q$ ignore one bit in the bent word. Its raw peak is
$2\sqrt{q/2}$, so dividing the input by $\sqrt2$ suffices.

Even under arbitrary hidden signed permutations, (3) is the example in
[the two translation groups result](../kh-sprint-2026-12-19/h1/two-groups.md#6-exact-transforms-and-examples).
Shifting $u$ and shifting $v$ give mutually annihilating translation
spaces of orders $r$ and $s$ in dephased bits. Their product is $n$.
The earlier theorem already gives fast products and charged sharp
[HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) selection
on this promise. In particular, at $r=s$ a minus sign precisely on
$a=b$ changes $\sqrt n$ entries in each row from Walsh. On $u=v=0$ the
negative-entry bits contain an identity of order $\sqrt n$, and dephasing
subtracts at most two from the binary rank. The gap alternative tolerates
this high rank with $h=4\sqrt n$.

## Intermediate peaks and a residual test

Let $r,s$ be powers of four at least four. For an index $i$ let $F(i)$
be the binary dot product of its two equal halves at the relevant width.
Take $\sigma_{ab}=(-1)^{F(a)F(b)}$. Multiply three rows of (3).
Summing over $v$ in its image forces $a_*=a_1+a_2+a_3$ in binary addition.
Within this group the result is $s$ times the Walsh transform on $b$ of
a character multiplied by
$$
             (-1)^{[F(a_1)+F(a_2)+F(a_3)+F(a_*)]F(b)} .
$$
A zero bracket modulo two gives a singleton with raw peak $n$.
An odd bracket gives the entire group with peak $n/\sqrt r$. For the
first case choose three distinct $u$ in one group. For the second choose
$a_1=0$ and $a_2,a_3$ corresponding unit bits of opposite halves.
At $r=s$ the second peak is $n^{3/4}$ and lies strictly in (1) for all
sufficiently large orders. Row signs change only overall signs or
output signs, column signs cancel from four-row products and permutations
relabel the support. At square orders this second case supplies a true
group for [repeated-factor discovery](../hs-structure/frames.md).

For any sign word $z$, write $c=Az/n$ and
$S=\{p:|c_p|>K/\sqrt n\}$ with $K>0$. Keep $c_S$ zero off $S$.
A transpose product on $n c_S$, with integers of magnitude at most $n$,
gives the exact correction in
$$
 u=z-A^\top c_S,\qquad
 C=\max(1,\|u\|_\infty,K),\qquad
 x=u/C,\qquad
 \|x\|^2=\frac{n(1-\|c_S\|^2)}{C^2}.
$$
Indeed $\|c\|=1$ and $Au=n(c-c_S)$, proving both the length identity
and the output box. A polylogarithmic $C$ and inverse-polylogarithmic
remaining energy suffice. One can exchange $A,A^\top$. For a point
built in the transposed boxes return its normalized image under $A^\top$
to solve the forward boxes, using the already known residual coefficients.

For the entire-group example, the nonzero $|c_p|$ all equal $1/\sqrt r$,
so $K<\sqrt s$ removes **all** energy. At equality the strict test
removes none. A general intermediate peak need not exhibit this group
structure. The residual test alone gives no progress guarantee there.
The alternative leaves these cases open along with the cost of full
products on a general raw table, nonzero scores and arbitrary real banks.

## Small independent checks

Run this block from a shell with Python 3.10 or newer. It checks (2) with
repeated labels, the triple spectra in both orientations, the adversary's
line and tie choices through complete ordered reports, and the order-16
strategy one private line at a time. The latter suffices since routing
kills every input block assigned to another output group. These tests use
small integers. They do not exercise the large-order choice of $B$ or
prove the complexity estimates.

```sh
python3 -B - <<'PY'
from itertools import combinations, product

def W(i, j):
    return (-1)**((i & j).bit_count() % 2)

def apply(A, x):
    return [sum(u*v for u, v in zip(row, x)) for row in A]

def table(r, s, signs):
    return [tuple(W(u,b)*signs[a*r+b]*W(a,v) for b in range(r) for v in range(s))
            for a in range(s) for u in range(r)]

f = (1, 1, 1, -1)
labels = [(0,0), (0,0), (1,0), (1,2), (2,1), (3,1), (3,2), (3,3)]
for i, h, g, z in product(range(4), repeat=4):
    direct = sum(W(i,v)*W(h,u)*W(g,u)*f[v]*W(z,v) for v,u in labels)
    m = [sum(W(g^h,u) for v,u in labels if v == w) for w in range(4)]
    err = sum(W(i^z,v)*f[v]*(m[v]-2*(g==h)) for v in range(4))
    assert direct == 4*(g==h)*f[i^z] + err

sigma = [(-1)**((a==3)*(b==3)) for a in range(4) for b in range(4)]
A = table(4,4,sigma)
for M in (A, list(zip(*A))):
    counts = {16: 0, 8: 0}
    for i,j,k in combinations(range(16),3):
        z = [a*b*c for a,b,c in zip(M[i], M[j], M[k])]
        y = apply(M,z)
        support = {p for p,v in enumerate(y) if v}
        peak = max(map(abs,y))
        counts[peak] += 1
        assert support.isdisjoint((i,j,k))
        assert len(support) == (1 if peak==16 else 4)
        assert {p//4 for p in support} == {(i^j^k)//4}
        assert apply(zip(*M),y) == [16*v for v in z]
    assert counts == {16: 304, 8: 256}

for tr in (False, True):
    for x in ((0,)*8, (1,)*8, (1,0,0,1,0,-1,0,-1), tuple(range(8))):
        live = list(product((-1,1), repeat=8))
        left = set(range(8))
        def answer(S):
            M = table(4,2,S)
            if tr:
                M = list(zip(*M))
            y = apply(M,x)
            p = max(left, key=lambda i: (abs(y[i]), -i))
            return abs(y[p]), -p, y[p], M[p]
        while left:
            reply,S = max((answer(S),S) for S in live)
            p = -reply[1]
            fixed = range(p//2,8,4) if tr else range(4*(p//4),4*(p//4+1))
            live = [V for V in live if all(V[j]==S[j] for j in fixed)]
            assert all(answer(V)==reply for V in live)
            left.remove(p)

for T in range(3):
    for a in range(2):
        for signs in product((-1,1), repeat=8):
            rows = [tuple(W(u,b)*signs[b]*W(a,v) for b in range(8) for v in range(2))
                    for u in range(8)]
            x = []
            for b in range(8):
                c,j = divmod(b,2)
                scale = signs[b]*f[c] if j<T else int(c<2)
                x.extend(scale*W(j,v) for v in range(2))
            assert max(map(abs,apply(rows,x))) <= 4
            assert sum(v*v for v in x) == 8+4*T
print("256 identities, 560 triples per orientation, 64 reports, lengths 8 12 16")
PY
```
