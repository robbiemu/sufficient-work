# What a full basis would cost on a raw input

ChatGPT 6.3 Pro supplied *What it costs to guarantee every shift in HS*
in the discussion after the [first circuit result](shifts.md).
Sections 1–4 of that guidance are the sources of the query
reductions, list obstruction and density calculation below. robbiemu
had proposed reopening circulants and brought the follow-up into the
investigation. OpenAI Codex audited the access in the construction.
Independent reviewers supplied qualifications and the order-eight
example. We freeze the full-basis target here.

## The first expensive input

Let $M$ be a raw dyadic sign Hadamard of order $d$ and $H=M/\sqrt d$.
In [the construction](shifts.md#representing-all-the-shifts) choose
$k=d$, $F$ consisting of the coordinate rows and the rows of $H$,
$N=2d$. The chirps and dyadic twiddles can be computed independently
of $M$. The first actual use of $M$ to generate coefficients is the
**transpose on row codes**. It can be factored as follows.

* Clear a common denominator using a nonzero rational approximation
  to $1/\sqrt d$. On the $d$ table rows form distinct nonzero
  idempotents $e_p$ as in the [residue encoding](../kh-sprint-2026-12-19/h1/crt.md#encoding-one-axis).
  Compute
  $$
                   g_j=\sum_p M_{pj}e_p .
  $$
  The coordinate part is public. This needs just one real invocation of
  $M^\top$ on $d$ entries, followed by public operations. For the
  general affine bank the corresponding sums need at most a constant
  number of transposes per label, with masking and scaling outside.
* Each modulus is a prime power of polylogarithmic bit length chosen
  above twice the one-row numerator bound, in particular above two.
  The product $P$ of the moduli has $\widetilde O(N)$ bits. An
  idempotent between zero and $P$ is divisible by all moduli except
  its own. Its bit length is **at least** $N-1$ in this implementation.
  A packed output has $\widetilde O(N)$ bits as well. Reducing $g_j$
  at row $p$ gives $M_{pj}$ exactly. Hence reproducing these registers
  would already identify the whole table in the query sense. Ordinary
  digit splitting into polynomially bounded inputs may use
  $\widetilde O(N)$ products. That is not the budget of a single
  polylogarithmic batch.
* Packed columns then serve all the merge and walk operations in
  the Laurent ring. The generator is fixed when the phases and the
  public Cayley construction are fixed. [Choosing one shift](shifts.md#selecting-after-the-weights-arrive)
  with the codes retained compares two means at each bisection with
  no further calls to $M$. The common phase vector alone does not
  supply the coded weighted means. Testing one specified column to
  inverse-polynomial accuracy only needs one ordinary product in
  this flat case. For example round $\sqrt d\,q$ to denominator
  $d^{20}$. Numerators are $O(d^{21})$ and the raw error is at most
  $d^{-19}$ per row.

The **charged** algorithm uses a supplied circuit on exact registers
and pays setup. The [prior circuit theorem](../kh-sprint-2026-12-19/h1/circuit.md)
already buys sharp HS that way. This use of the method buys a
reusable basis. It does not relax the access charge. Deleting the
sum over shifts still leaves the row codes in this merge algorithm.

## One common basis

Here and below all decision trees are deterministic, computation
between queries is free and identification means the entire labelled
table is determined at the leaf. A success at every sufficiently
large dyadic order is required. Suppose each final transcript admits
a common orthogonal $Q$ with
$$
                \|Q\|_{\max}\le K/\sqrt d,\qquad
                \|M Q\|_{\max}\le B                                 \tag{1}
$$
on **all** its consistent tables. The maximum is entrywise. Let $K,B$
be polylogarithmic. A generator requiring future access to determine
its entries need not be such a witness.

Acquisition with $\widetilde O(d)$ scalar probes implies identification
at order $t$ with $\widetilde O(t)$ scalar probes. This still holds
when both problems can also use polylogarithmically many bounded
integer products, or when using just those products. It is a
reduction across orders. The acquisition transcript need not
identify its own input.

Use the [independent blocks](../h-geometry/amplification.md)
$$
 N=t^7,\qquad d=t^8,\qquad
 M[(a,y),(b,j)]=W_N[a,b]A_b[y,j],
$$
where $W_N$ is raw Walsh and the $A_b$ are independent order-$t$
sign Hadamards. These are orthogonal rows by the two successive
sums on $j,b$. The first Walsh row is all ones. A scalar read
concerns one block. For a forward product, applying $W_N^\top/N$
on the outer output index recovers the individual block products.
For a transpose use $W_N^\top$ on the input before the block
products. Thus the consistent sets remain Cartesian products.

For each of the $V$ blocks still variable, take two surviving
tables and let $r_b$ be a nonzero half-difference in row $y_b$,
extended by zero elsewhere. For any column $q_l$ of $Q$, varying
independent pairs at a fixed $y$ gives an interval of possible
extremes at output $(0,y)$ of width $2\sum_{b:y_b=y}|r_b^\top q_l|$.
Consequently
$$
 \sum_{b:y_b=y}|r_b^\top q_l|\le B,\qquad
 1\le (K/\sqrt d)\sum_l |r_b^\top q_l| .                            \tag{2}
$$
The second inequality expands $QQ^\top r_b$ at a nonzero site.
Summing gives $V\le KBt\sqrt d=KBN/t^2=o(N)$.

Fix a polynomial envelope for block query entries large enough to cover
$NU(d)$ when the global integer entries are bounded by $U(d)$.
Let $D_j(\mathcal F)$ be the optimal maximum scalar cost on a
block family with at most $j$ further product calls. Answer a
scalar read to keep $D_j$ at least its old value minus one.
Answer a product to keep $D_{j-1}$ at least the old $D_j$. Such
replies exist by taking the queried operation as the first step
in an optimal continuation. The choices in different blocks are
independent. If global budgets are $P(d),p(d)$ for scalar reads
and products, respectively, this proves
$$
            P(d)\ge (N/2)D_{p(d)}(\mathcal H_t)                      \tag{3}
$$
for large $t$, where $\mathcal H_t$ is the whole labelled family.
It also implies $\log_2|\mathcal H_t|=\widetilde O(t)$ under the
specified costs, since each product reply uses $O(t\log t)$ bits.
The [zero-score halves](../../docs/hs-structure.md#the-two-halves)
give the same reduction on normalized $W_2\otimes H$ with first
halves on both axes. Its two copies of the output, after the
stronger box scaling, are $H v$. One product at doubled order
can be simulated by two ordinary products.

Conversely, after identification take independent signs on the
mutually orthogonal real Fourier projectors $P_i$ of rank one or
two, giving a symmetric orthogonal circulant $Q=\sum_i\epsilon_iP_i$.
For every unit $u$ the variance of $u^\top Qe_l$ is at most
$\sum_i\|P_i u\|^2\|P_i e_l\|^2\le2/d$. Take the coordinate vectors
and the normalized rows of $M$ for $u$. The sign tail bound and
union bound give some $K,B=O(\sqrt{\ln(2d)})$ in (1).
Enumeration is free here. This does not give every smaller choice
of constants. At $K=B=1$ and nonsquare $d$, flatness forces
$\sqrt d\,Q$ and $M Q$ to be sign matrices, violating integrality.

## A common fraction of a cyclic orbit

Suppose instead we have a unit $q$ bounded by $K/\sqrt d$ in
every coordinate, with orthonormal cyclic shifts, and a **common**
set $T$ of size at least $\rho d$ meeting the raw output bound
$B$ for every compatible table. Let $1/\rho$ be polylogarithmic.
The same probe implication holds.

Maintain positive contractions $W_b$, initially $I_t$, and write
$W=\operatorname{diag}(W_b)$, $\mu=\operatorname{tr}W/d$.
Before a fresh call on $M\Pi^\top$ arrange the blocks, one per
slot $\{b+Nj:0\le j<t\}$, by a signed permutation $\Pi$.
For $F=\Pi W\Pi^\top$ the only possible cyclic diagonals are
$h$ divisible by $N$. We can make **all** unnormalized discrete
Fourier coefficients of
$$
           a_h(i)=F_{i,i+h}-\mathbf1_{h=0}\mu
$$
at most $\sqrt{128Nt^2 L}$ in magnitude, $L=\lceil\log_2(8td)\rceil$.
Indeed choose a uniform permutation of the blocks and independent
uniform internal signed permutations. The entries of $a_h$ have
mean zero. Reveal the block permutation one image at a time,
coupling continuations by a swap. Each real and imaginary conditional
increment is bounded by $4t$, from at most $2t$ changed positions.
Then reveal the $N$ internal choices, costing at most $2t$ per
increment. The martingale tail bound gives failure probability at
most $4e^{-64L/40}$ per coefficient, less than $1/(td)$.
The placement can be found by free search.

For a possible subsequent reply, $b_h(i)=q_iq_{i+h}$ has norm
at most $K/\sqrt d$. The deviations $q_l^\top F q_l-\mu$ are
the sum over $h$ of cyclic correlations of $a_h$ with $b_h$.
Parseval bounds their Euclidean norm by $Kt^{3/2}\sqrt{128L}$.
Let $X$ contain the selected shifts in slot coordinates and let
$P_b$ be the diagonal blocks of $\Pi^\top XX^\top\Pi$. Summing
on $T$ gives
$$
 \sum_b \operatorname{tr}(W_bP_b)
   \ge \rho\operatorname{tr}W - E,\qquad E=Kt^{3/2}\sqrt{128dL}.
$$
Each $P_b$ is a positive contraction. Replace
$W_b$ by $(I-P_b)W_b(I-P_b)$. The trace decreases at least by
the displayed sum since $2P_b-P_b^2\succeq P_b$.
After $m=\lceil\ln(16t)/\rho\rceil$ calls the trace is at most
$d e^{-\rho m}+E/\rho\le N/16+o(N)$.

Keep all answers between rounds but run the acquisition tree
afresh. Its common witnesses can be chosen from each transcript,
including by preassigning choices at the finitely many leaves.
For free algebraic search one may take explicit integer upper
envelopes for $K,B$ and a rational lower envelope for $\rho$,
enumerate compatible tables and $T$, and solve the resulting
polynomial constraints. The actual hidden table need never be
chosen to do this.

Choose the $r_b$ of (2) on the final variable blocks. Their pairs
survived every round. For $u_b=r_b/\|r_b\|$ in local coordinates
and any selected column $x=\Pi^\top q_l$, ternarity gives
$|u_b^\top x_b|^2\le(K/\sqrt d)|r_b^\top x|$. By the first half
of (2), in round $s$,
$$
                    \sum_b u_b^\top P_{b,s}u_b\le KBt\sqrt d .
$$
Here and below this sum uses just variable blocks. The final
$u_b^\top W_b u_b$ is the squared norm of the product of the
contractions $I-P_{b,s}$ in reverse application order on $u_b$.
Telescoping against the identity gives vector displacement at most
$\sum_s\|P_{b,s}u_b\|\le\sqrt{m\sum_s u_b^\top P_{b,s}u_b}$.
At most $4m^2 KBt\sqrt d=o(N)$ blocks can exceed displacement
$1/2$. Every other variable block contributes at least $1/4$
to the trace. Hence $V\le N/4+o(N)$, and (3) follows with
$mP(d),mp(d)$ as the budgets.

### Why a common set matters

At order eight reveal all columns of raw Walsh with column signs
$(1,1,-1,1,-1,1,1,-1)$ except columns 1 and 5, indexed from zero.
Also reveal their two positive entries on row zero. The two free
columns must lie in the span of the two missing Walsh characters.
A sign vector in that span equals one of them up to sign since
both their sum and difference coefficients must take values
$\pm1$. Hence there are exactly two completions, related by
swapping those columns. Use
$$
                    q=(-1,-8,6,-2,4,2,6,8)/15 .
$$
Its shifts are orthonormal. At $B=25/15$, with $q_l(i)=q(i-l)$,
the good sets are $\{1,4,6\}$ and $\{0,2,5\}$. The calculation
below checks the entire transcript.

~~~sh
python3 -B - <<'PY'
from itertools import product
def dot(x,y): return sum(a*b for a,b in zip(x,y))
s = [1,1,-1,1,-1,1,1,-1]
cols = [[v*(-1)**((i&j).bit_count()) for i in range(8)] for j,v in enumerate(s)]
known = [c for j,c in enumerate(cols) if j not in (1,5)]
unknown = [[1,*tail] for tail in product((-1,1), repeat=7)
           if all(dot([1,*tail],c)==0 for c in known)]
assert sorted(unknown)==sorted([cols[1],cols[5]])
q = [-1,-8,6,-2,4,2,6,8]
X = [q[-l:]+q[:-l] for l in range(8)]
assert all(dot(x,y)==225*(i==j) for i,x in enumerate(X) for j,y in enumerate(X))
for expected in ([31,23,31,37,25,29,25,27],[25,29,25,37,31,23,31,27]):
    peaks = [max(abs(dot(row,x)) for row in zip(*cols)) for x in X]
    assert peaks == expected
    print([j for j,p in enumerate(peaks) if p<=25])
    cols[1],cols[5] = cols[5],cols[1]
PY
~~~

This rules out inferring common successes **for that generator**
from a count on each table separately. The proof above does not
address a guarantee allowing a different successful set per table.

## A preset menu can fail

Give any normalized sign Hadamard and $L$ predetermined real
vectors $x_i$ with coordinate cap one and $r_i^2=\|x_i\|^2\ge\beta d$,
$0<\beta\le1$. Write $u=\ln(8d^2)$. For
$$
                   1\le L\le \beta^2 d/(128u^2)
$$
there is a common signed column permutation on which each vector
has a normalized peak above one. The choice from the menu could
even see the whole table.

Designate $L$ distinct raw rows and apply a random common column
permutation, giving $w_i$. Let $z_i=w_i\odot x_i$. For $i\ne j$ the
product $w_i\odot w_j$ is a uniform balanced sign vector, obtainable
by a random pairing and independent opposite signs on each pair.
The squared differences of $x_i\odot x_j$ on pairs sum to at most
$2r_i^2$. The fair-sign exponential tail bound and the union bound
therefore give a permutation with
$|\langle z_i,z_j\rangle|\le2r_i\sqrt u$ for every ordered pair
of different indices.

Now choose fair signs $\epsilon_j$ and set $y=\sum_j\epsilon_j z_j$.
The same bounds permit simultaneously
$$
 \|y\|_\infty\le C=\sqrt{2Lu},\qquad
 |\langle z_i,y-\epsilon_i z_i\rangle|
                  \le 2r_i\sqrt{2L}\,u
$$
since the sum of squares in the latter sign sum is at most
$4Lr_i^2 u$. Each failure probability so far is at most $2e^{-u}$.
Round $y/C$ independently to signs $\sigma$ with those means.
The bounded-sum inequality gives simultaneous inner-product errors
at most $r_i\sqrt{2u}$ with positive probability. Thus
$$
 |\langle z_i,\sigma\rangle|
 \ge r_i^2/C-(2+\sqrt2)r_i\sqrt u
 \ge r_i^2/(2C)>\sqrt d ,
$$
using $C\le\beta\sqrt d/(8\sqrt u)$. Apply $\sigma$ as column
signs. This obstruction allows one designated row per candidate.
It does not rule out generating a new candidate after observing
a product.

## One direction after seeing the weights

For the [request](../hs-transcripts/motion.md#paying-for-a-list)
let $k$ be the live count, $L=k(G-\operatorname{diag}G)$ on the
live set, $\operatorname{tr}L=0$, $L\succeq-3I$, and let $R$ be the
number of test rows of norm at most one. Apply any fixed orthogonal
matrix to a uniform sign seed, obtaining $x$. Its squared length is
$k$, and $x^\top Lx/k$ has mean zero and is at least $-3$. Hence
the probability that this quotient is at most $\nu$ is at least
$p=\nu/(3+\nu)$. Each test and coordinate has tail at most
$2e^{-D^2/2}$ at
$$
                   D=\sqrt{2\ln(4(k+R)/p)}.
$$
By subtraction at least $p/2$ of all seeds satisfy all requirements.
Return $x/D$ on success. Real orthonormal Fourier synthesis makes
$x/\sqrt k$ a circulant generator, since the two paired complex
coefficients of $x$ are $(\pm1\pm i)/\sqrt2$ and the singletons
are signs. Normalized Walsh at dyadic sizes and the identity work
for the same probability calculation. A forward product on the
raw Walsh transform of the seed has integral entries of input
magnitude at most $k$. It suffices to test the flat case at
zero score. The density bound alone supplies no deterministic
search in the allowed time.

The [direct experiment](adaptive_check.py) tests generating the
next input from the observed output. The distinct [image requirement](../hs-structure/motion-products.md#rounding-with-an-arbitrary-source-of-motion)
already suffices for exact integer products on all requested dyadic
supports at the stated accuracy. One full-width response supplies
no such coverage by itself.
