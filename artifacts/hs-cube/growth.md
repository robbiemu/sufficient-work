# Growing words from failed cube tests

In the [triple argument](triples.md) a high peak supplies a generator.
For a scored test the peak might be small and the score might still be
bad. Here a failed **second moment** supplies the next generator for the
[auxiliary circulant method](orbit.md). Start with one row of the actual
table and no supplied dictionary.

Let $A$ be a raw order-$n=2^k$ sign Hadamard with rows $a_p$.
Fix an anchor $a_0$ and a public partition of the columns into $P$
nonempty parts. One part is allowed. Use normalized bank inputs $u_i$ or
zeros, $1\le m\le n$. For a single scored request one may instead use
envelopes of norm at most one with $|U_i|+|V_i|\le|u_i|$.
Write $c_{iI}=\|u_i|_I\|_2$ and $u_{iI}$ for the restriction to part
$I$ divided by $c_{iI}$, keeping a zero vector zero. Put
$$
 d_{iI}(x,y)=\sum_{j\in I}|u_{iI,j}|\,1_{x_j\ne y_j}
$$
on sign words. We will allow an overall sign explicitly.

## A bank-dependent alternative

Choose $K\ge1$, integer $r\ge k$ with $K,P,2^{r-k}$ at most
polylogarithmic in $2n$. Take $b=(r+2)K$. Each task below has
a deterministic procedure using $\widetilde O(m)$ bounded products
by $A$ or $A^\top$ and $\widetilde O(mn)$ further
[exact-real work](../kh-sprint-2026-12-19/h1/scan.md#statement).

* Return a sharp [HS mask](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).
* For a specified [scored request](../hs-transcripts/motion.md#paying-for-a-list)
  on any nonempty live set, return a move with both boxes, the requested
  score and inverse-polylogarithmic relative squared length. Up to scaling
  on the live set it is a column of a real orthogonal circulant.

The allowed alternative to either result is one part $I$ and
$r+1$ **distinct** nonanchor measured rows $a_{p_j}$ for which every
nonempty subset $S\subseteq[1,r+1]$ satisfies
$$
 \exists i\quad
 \min_{\sigma=\pm1} d_{iI}\left(
       \prod_{j\in S}(a_0\odot a_{p_j}),\sigma\mathbf1\right)>b .
                                                                    \tag{1}
$$
The input $i$ can depend on $S$. The procedure can give all these
witnesses in the same cost bound. Each failed extension has one
common $i$ for all subsets ending at that generator.

**A sufficient hypothesis.** On each $I$, let $s_p$ be some unknown
sign words there. Suppose the bits of $s_0\odot s_p$, considered
modulo the constant bit vector, span a binary space of dimension at
most $r$. Suppose also
$$
       \max_{p,i}\ \min_{\sigma=\pm1} d_{iI}(a_p,\sigma s_p)\le K .    \tag{2}
$$
Allow a different such table for each part. No matching or linear
transform for these tables is required. Under this hypothesis the
procedure succeeds. Indeed some nonempty subset in (1) has ideal
product constant. For each $i$ at most $r+1$ row errors and one
anchor error suffice to cover the differences up to a sign, since
the anchor occurs modulo two. This contradicts (1).

For a flat input covering the full width, $P=1$ and $r=k$, this
allows $K\sqrt n$ errors **per row** near an unknown signed and
permuted Walsh table. It also applies to any bank with
$\max_{ij}|u_{ij}|\le C/\sqrt n$ at $K\sqrt n/C$ errors per row.
The error budget can be larger on less relevant coordinates.

## The algorithm

For each part start with no generators, and maintain the restricted
words
$$
          w_\ell=a_0\odot\prod_{j:\ell_j=1}(a_0\odot a_{p_j})
$$
on that part. With $t$ generators these $2^t$ words are a dictionary
with a circuit of size $O(n(1+t)+2^t(1+t))$. Group the input coefficients
after multiplication by $a_0$ according to the $t$ bits at each
column and take a Walsh transform. The labels may repeat. Stop the
growth with (1) as soon as a part has $r+1$ generators.

At each step in the [list calculation](orbit.md#turning-the-signs-into-circulant-columns)
include the coordinate atoms and each $U_i$ restricted to the live
set $J$. For every label include, on $J\cap I$ and zero elsewhere,
$$
                 V_i\odot w_\ell/c_{iI}
$$
for every word on every part with nonzero denominator. The labels
here include whichever orientations are requested. The atoms have
norm at most one. Round the individual coefficients before the Walsh
circuit as in the [bank construction](orbit.md#learning-from-failed-checks).
All ratios have magnitude at most one. Pad to $\widetilde O(mn)$
atoms and gates fixed in advance, including all possible word slots.
Use the pair guarantee (7) of that note at
$$
 B=1+\sqrt P(1+2b),\qquad \delta=\epsilon/(4 B^2).
$$
This produces a list of the same length $T$ for every retry at
fixed accuracy.

If for some physical row $a_p$ and one label $i$, every part
has a word within $d_{iI}$ distance $b$ up to sign, then
$a=(U_i+V_i\odot a_p)|_J$ has total absolute coefficient cost at most
$B$. Pay one for $U_i$, at most $c_{iI}$ for the word on
each part, and at most $2b c_{iI}$ on coordinate atoms for the
error there. Sum by Cauchy–Schwarz. Thus the absolute second-moment
error on $a$ is at most $B^2\delta=\epsilon/4$.

Test all actual projections and row norms as in (8) of that note.
A measured absolute error over $\epsilon/2$ with precision $\epsilon/8$
exhibits a physical row $p$ and a label $i$ for which some part has
**no** such word. Read the row by a transpose unit product. To find
the part, compute all weighted correlations with its signed words
using one Walsh calculation per part. Indeed the minimum distance
over both orientations is half the absolute weight sum minus half
the absolute correlation. Append $p$ just to that part and retry.
The new word distances from the anchor give (1) for all subsets
ending there, since multiplying both words by a sign pattern
preserves distance. Reusing any generator of that part or the
anchor cannot be a failure. The number of retries is at most $Pr+1$.
The correlations on all final words give the witnesses in (1).

On success, the [score and relative walk](orbit.md#spending-a-successful-list)
use the same list tests, precision margins and product charges.
In particular use $\epsilon=\nu/4$ at a scored request and
$\epsilon$ equal to the relative walk's second-moment tolerance at
every state for sharp HS. Retain the generators across the entire
walk. No change of the bank is needed as signs evolve.

## Many disjoint triple failures

The procedure can be restarted to give a stronger alternative. Fix any
positive polylogarithmic integer $L$ and an integer
$\sqrt n\le h\le \sqrt n\,\mathrm{polylog}(2n)$. Use $b=2(r+2)K$ throughout this variant. In the same asymptotic
cost it either solves the requested task or gives **$L$ vertex-disjoint
triples** of distinct physical rows. For each product $z$ of one of
these triples it returns the entire $Az$, and a part $I$, with
$$
 \text{no signed row }y\text{ satisfying }\quad
 d_{\rm Ham}(z,y)\le h,\qquad
 \max_i d_{iI}(z,y)\le K .                                          \tag{3}
$$
The same overall sign must work in both tests. Thus either
$\|Az\|_\infty<n-2h$, or the unique close signed row fails the
weighted test. In the second case its index can be included as a
fourth vertex, keeping **all** the resulting sets disjoint.
The conclusion holds at sufficiently large widths for the fixed
polylogarithmic parameters. Bounded widths can use the scan for a
mask and a live coordinate vector for a scored request. The latter
is a column of the identity circulant, of squared length one and
zero score.

In particular, a set of fewer than $L$ exceptional physical rows can
be completely unknown. If each triple avoiding them can be replaced
by a close signed row as in (3) on every part, the algorithm solves
the task. It even suffices that every failure meet the exceptional
set after including the fourth vertex when present. Unlike (2), the
replacement hypothesis makes no reference to a center or to a rank.

**Protect the rows already used.** Keep the set $F$ of at most $4L$
forbidden physical indices and their measured rows. Start each run
with an anchor outside $F$. Include $V_i\odot a_f$ on the live set
for $f\in F$ as additional atoms of norm at most one. This only
changes the padding and preserves the guarantee that a row of $F$
cannot give a failed second moment. Thus all generators in (1) avoid
$F$. Restarting from scratch after each new triple costs at most $L$
runs. We explain how to use (1) to obtain a new triple avoiding $F$.
A single path of replacements can run into a forbidden row, even
when its generators are all allowed.

There is also a simpler restart just for (2). After (1), forbid all
$r+1$ generators and their anchor, add their atoms and start over.
This permits any polylogarithmic number $e$ of arbitrary unknown
exceptional rows in the rank and error hypothesis. Among $e+1$
disjoint such sets one would be entirely good, contradicting (1).
Here compute rank up to signs using any good row as the reference,
which gives the same span of differences for every good anchor.

**Translate the paths.** Use all $t=r+1$ generators from the last
part $I$ as full physical rows. Put $N=2^t\ge2n$, $D=t h$ and
$$
 m_\ell=\prod_{j:\ell_j=1}(a_0\odot a_{p_j}),\qquad
 v_{y,\ell}=a_y\odot m_\ell .
$$
Choose $B_y=1+4(t+1)|F|$ distinct trial starting rows $y$.
For each $\ell$ take the path adding its bits in increasing order,
including the empty and final prefixes. Call this label unsafe at $y$
if **some** prefix $s$ has $v_{y,s}$ within $D$ ordinary flips of a
signed row from $F$. For fixed $\ell,s,f$ at most one starting row is
excluded because the $v_{y,s}$ are mutually orthogonal over $y$ and
$2D<n/2$. Thus some start has fewer than $N/4$ unsafe labels. When
$F$ is empty all starts work. Fix such a start. It lies outside $F$.

Testing this assertion does not enumerate the table. For each
trial start and each $f\in F$, group the entries of $a_y\odot a_f$
by their $t$ generator bits. One Walsh transform gives all
$\langle v_{y,s},a_f\rangle$. Mark the bad prefixes at absolute
correlation at least $n-2D$. Scan each label's at most $t+1$
prefixes. The work is $\widetilde O(n)$ using only the polylogarithmic
number of starting and forbidden rows.

**Find a path to test.** Call an endpoint covered if $v_{y,\ell}$
is within $D$ flips and within every $d_{iI}$ distance $tK$ of one
signed physical row. We find at most two safe labels of which at least
one is uncovered.

* If a nonzero $s$ has $|\sum_j m_s(j)|>4D$, take safe labels
  $\ell,\ell+s$. Such a pair exists since more than half the labels
  are safe. If both were covered by different physical indices, their
  correlation could have magnitude at most $4D$ by orthogonality.
  If covered by the same index, their distances up to an overall sign
  would all be at most $2tK$ with that same sign. Equation (1) applied to $s$ contradicts
  this possibility.
* Otherwise apply the [simultaneous decoder](triples.md#finding-an-unrepresented-label)
  with reference signs $a_y$, these same bits and radius $D'=2D$.
  All nontrivial biases are bounded by $2D'$. Use the largest power
  of four at most $n^2/(2^{18}D'^2)$ for the prefix size. There are
  $N$ labels in place of $2n$ and the ratio of $N$ to this prefix
  size is still polylogarithmic. Use $32t$ rounds, so the starting
  weight is $N=2^{32t/32}$. The same bad-shift bound and majority
  signs apply. Each physical row is assigned at most one label,
  and every label at ordinary distance at most $D$ from a signed
  row is assigned. Since more than $N/2\ge n$ labels are safe,
  one safe label is unassigned.

**Trace the missing replacement.** Start each chosen path at $a_y$.
At bit $j$ multiply the current signed row by $a_0\odot a_{p_j}$.
Measure the product against all rows. When the peak is at least
$n-2h$, read the unique close signed row and check its distances
$d_{iI}$. Replace by that signed row if all pass. Each successful
step adds at most $h$ flips and $K$ weighted distance per input
to the prefix error, since multiplication preserves both metrics.
A path completing all its steps would have a covered endpoint.
Some tested path therefore returns (3). Strip any overall sign
from its product and its measured response. A repeated physical
index among the three factors would have allowed exact replacement.
The current row and any final close row avoid $F$ by prefix safety,
since at step $j$ even the unsuccessful close replacement would
use at most $t h$ flips in total. This proves the disjointness
and finishes the cost bound.

### Keeping large responses apart

For any inverse-polylogarithmic $0<\tau\le1/2$ one can keep the vertex
sets disjoint even after adding **every** index with
$|(Az)_p|>\tau n$ to each triple. Moreover for different returned
words $z,z'$ one can require $|\langle z,z'\rangle|\le\tau n$.
Again the polylogarithmic exponent in the cost may change.

Put the extra physical indices into $F$ after each run, at most
$1/\tau^2$ of them by Parseval. Use as test words $\mathcal W$
all the $a_f$ for $f\in F$ and all earlier $z'$. At every prefix
exclude starts for which
$$
                 |\langle v_{y,s},w\rangle|>\tau n/2
                 \quad\text{for some }w\in\mathcal W.
$$
For one prefix and one $w$ the sum of squared correlations over
all starts is $n^2$. Hence there are at most $4/\tau^2$ offending
starts. Taking $1+\lceil16(t+1)|\mathcal W|/\tau^2\rceil$ trial
starts suffices by the same averaging. Compute correlations just
as above. Since $2D\le\tau n/2$ eventually, a safe path avoids
the original forbidden rows even for the near replacements.
The product at the first failure differs from the corresponding
prefix by at most $D$ flips up to sign. Thus every correlation
in the display has magnitude at most $\tau n$ there, as claimed.

For instance with $\tau\le1/(2L)$ the unit vectors $z/\sqrt n$,
and equally the normalized responses $Az/n$, have Gram eigenvalues
in $[1/2,3/2]$ by the row sums of absolute off-diagonal entries.
This gives a well-conditioned family of actual failures. A
polylogarithmic number of such vectors does not ensure the flatness
of a linear combination needed at scale $\sqrt n$.

### The zero-score consequence

Take one all-positive flat input, one part and $K\ge h/\sqrt n$. The second
test in (3) is then automatic for close words. For the two unit
boxes, scale any returned mask as in the [peak argument](triples.md#a-sign-word-or-three-rows).
Also accept any intermediate trial triple with
$\|Az\|_\infty\le\sqrt{2n\ln(8n)}+2(k+1)h$ by that scaling.
Consequently one obtains the original length at
$h=\lceil\sqrt n\rceil$, or **all** $L$ disjoint triples land
strictly in the original intermediate interval. Run on the transpose
as well if desired. A success in that orientation is transferred by
one product and scaling. The two lists then give separate statements
on physical row and column indices.

## Examples and limits

In the [twisted family](triples.md#intermediate-peaks-and-a-residual-test)
with phase $(-1)^{F(a)F(b)}$, the entire dephased bit matrix has
rank at most $k+1$. The row features are the bits of $u,a$ and
one extra value $F(a)$. Taking $r=k+1$ therefore solves both tasks
even when clipping one response leaves zero energy. The result
persists with an unknown set of weighted errors as in (2).

As an exact check on the partition option take the same family on
two groups of sizes $s$ and $v$ with arbitrary private signs
$\sigma_{ab}$, rows $(a,u)$ and columns $(b,w)$, $n=sv$.
On a fixed $b$ the row word is a sign times the Walsh character
of $a$ in $w$, so one part per $b$ suffices for polylogarithmic $v$.
To see a larger rank gap, instead use the following two parts.
For $n=2d$, concatenate two independently row-permuted order-$d$
Walsh tables $W_1,W_2$ in
$$
             A=\begin{pmatrix}W_1&W_2\\ W_1&-W_2\end{pmatrix}.
$$
Column orthogonality is immediate. Each part has rank at most
$\log_2 d$ modulo row signs even if its row and column labels
are completely unknown. Globally, for $d=2^{2e}$ take identity
labels $(a,b)$ first and the permutation
$(a,b)\mapsto(a,b+f(a))$ second. Choose $e$ linearly independent
quadratic monomials for the $e$ components of $f$, possible for
$e\ge3$. The column bit functions include all $2e$ coordinates,
the half bit and the $e$ monomials in their span. They are independent
by uniqueness of the multilinear representation on a binary cube.
Column zero is constant and the first row may be all positive, so the
dephased rank is $3e+1$, far above $k+O(\log k)$. The two-part
procedure still handles (2). Other structured algorithms already
cover exact Walsh blocks.

The disjointness statement is a test of the failure mechanism.
In the twisted example with equal group sizes $\sqrt n$, take
the plane generated by two **corresponding** unit bits $e,f$ in
opposite halves of the first field. In each coset with representative $a$ take the three
rows with first fields $a,a+e,a+f$ and second field zero.
Their response has peak $n^{3/4}$ on the entire group $a+e+f$
and vanishes elsewhere. These sets of four fields are disjoint
across cosets. Indeed the second difference of $F$ in these two
directions is one. With 16 values per field, $e=1,f=4$ gives
16 peaks of magnitude 64. With $e=1,f=8$ the second difference
is zero and a single peak has magnitude 256.
For $L$ such words, even a unit coefficient
combination of the normalized responses has peak at least
$n^{-1/4}/\sqrt L$ by taking a largest coefficient.
Thus disjointness and a perfect Gram matrix alone leave a gap.
The [two-group construction](../kh-sprint-2026-12-19/h1/two-groups.md)
already has a charged raw algorithm. All conclusions here count
bounded products separately. General access and unrestricted HS
remain open.

OpenAI Codex developed this argument by combining the generator
and decoder ideas in ChatGPT 6.3 Pro's guidance with the auxiliary
circulant investigation reopened by robbiemu and the earlier
[failed-check method](../hs-transcripts/directions.md#learn-only-the-rows-that-spoil-a-step).
