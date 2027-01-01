# A polynomial cost for errors in repeated patterns

Use the [noisy pattern problem](robust.md). There are $K\le t$
orthogonal sign patterns of length $t$, with $t$ a power of two. Each
has $h$ copies, in arbitrary order. Each copy has its own overall sign
and at most $e$ adversarial errors. The parameters are known and
$t>8e$.

**Claim.** A deterministic algorithm finds the partition up to overall
sign in
$$
 \widetilde O\big((e+1)^{10}Kh+(e+1)^5 Kt\big)
$$
time and at most that many scalar probes. In particular, the dependence
on $e$ permits any polylogarithmic error bound. The exponents are upper
bounds for a direct implementation. The [fixed-error proof](robust.md)
counts all possible fragments of a signature. Instead we will group
nearby signatures and reduce the comparison radius from phase to phase.

Include a formal negative of every row. Write $n=2Kh$ for the resulting
number of indexed rows, $X$ for this sign table and $E=e+1$. Each of
the $2K$ signed types has precisely $h$ copies. A signature is the
observed sign string on a common list of distinct selected columns.
Write $q$ for Hamming distance between signatures. Same-type copies
always have $q\le2e$.

Use the integer parameters
$$
 \begin{aligned}
 L&=\lceil\log_2(4Kht)\rceil,& R&=(2^{20}EL)^2,& D&=16R,& \Delta&=2D,\\
 H_k&=4\Delta(1+\log_2 k),&
 M&=2^{14}L(H_t+1),& B&=LM .
 \end{aligned}
$$
Here $k$ ranges over powers of two from $t$ to one. We will select
at most $B=O(E^2L^5)$ columns. When $t\le64(B+e+1)$, read everything.
Across different signed types the full distance is at least
$t/2-2e>2e$. Greedy comparison to one representative per signed type
therefore works in $O(nKt)=\widetilde O(nE^4)$ time in this case.
After either algorithm join the signed classes of formal opposites.

## Grouping the current signatures

For any current signature length at most $B$ we construct disjoint
groups $g$, with a representative $c_g$ in each, and positive integers
$b_g$. They satisfy
$$
 q(r,c_g)\le\Delta\quad(r\in g),\qquad
 q(c_g,c_{g'})>D\quad(g\ne g'),\qquad
 \#\{\text{signed types in }g\}\le b_g,\qquad
 \sum_g b_g\le4K .                                                     \tag{1}
$$
No type labels are used in the construction.

Start a recursion with all $n$ rows. Each node has a set of assigned
rows $I$ and an expanded set $J$ containing them. Initially both are
the full set. The invariant is that $J$ contains **all** $h$ copies
of every type represented in $I$. Drop nodes with empty $I$.

We split by a function $f$ that is 1-Lipschitz in Hamming distance,
assigning rows of $I$ according to $f\le a$ or $f>a$ for an integer
threshold $a$. Give the left child all rows of $J$ with $f\le a+2e$
in its expanded set, and the right child all with $f>a-2e$. This
preserves the invariant. We choose $f,a$ so the overlap has at most
$|J|/(4096L)$ rows and each child either finishes with expanded diameter
at most $D$, or has expanded size at most $(511/512)|J|$.

### When many signatures are close

Let $z$ be the coordinatewise majority of $J$, breaking ties positively.
If at least $3/4$ of $J$ lies within distance $5R$ of $z$, take
$f(x)=q(x,z)$ and try all integer $a$ in $[5R+2e,6R]$. The left
expanded set has diameter at most $12R+4e\le D$, and the right one
has size at most $|J|/4$. Each row belongs to the overlap for at most
$4e$ choices, so a minimum-overlap choice works.

If this case fails then no ball of radius $R$ contains at least $3/4$
of $J$. Indeed, for such a ball each position where $z$ differs from
its center contributes at least $|J|/4$ disagreements inside the ball.
The total is at most $|J|R$, so the center and $z$ are within $4R$.
The entire ball would be within $5R$ of $z$.

### When many signatures are far apart

Encode signatures by bits $x_j$. For a four-wise independent list
of signs $\sigma$ consider $f_\sigma(x)=\sum_j\sigma_j x_j$. The
difference $Y=f_\sigma(x)-f_\sigma(x')$ at distance $q$ has second
moment $q$ and fourth moment $3q^2-2q$. By Cauchy,
$\Pr(Y^2\ge q/2)\ge1/12$ for $q>0$. At least $|J|^2/4$ ordered
pairs have distance greater than $R$ in this case. Thus some
projection separates at least $|J|^2/48$ ordered pairs by more than
$\sqrt{R/2}$.

This choice can be made by enumeration. In a binary space with
size the least power of two at least $2(B+1)^3$, choose $B$ labels
successively, excluding all sums of zero through three distinct earlier
labels. Counting excluded sums shows this is possible. Any four or
fewer labels are independent over the binary field. Enumerating all
linear functionals and taking signs gives the required family, using
the first labels for the current positions.

Sort the values of each candidate projection. For $m=|J|$ take the
$\lceil m/512\rceil$-th value from each end, writing them as $u,v$
in increasing order. Some candidate has $v-u\ge\sqrt{R/2}$. Otherwise
every separated pair above for the successful projection would need
an endpoint outside the middle interval, accounting for fewer than
$4m^2/512$ ordered pairs. Take such a candidate, then minimize the
overlap over integers $u+2e\le a<v-2e$. There are at least
$2^{18}EL$ choices, with at most $4e$ overlaps per row across these
choices. Both expanded sets omit at least $\lceil m/512\rceil$ rows,
as required. Fix all enumeration ties deterministically.

### Finishing the groups

There are at most $1024L$ levels by the shrinking bound. Counting
finished leaves at later levels with their masses unchanged, total
expanded mass at the leaves is at most
$n(1+1/(4096L))^{1024L}<2n$. Each surviving leaf has expanded size
at least $h$, hence there are at most $4K$ leaves.

Take an assigned row as representative in each leaf. Process leaves
in order. Merge the assigned set into the first existing group whose
representative is within $D$ of that leaf's representative, or start
a new group with that representative. Representatives never move.
The diameter bound on each leaf gives the radius $\Delta$ in (1).
Take $b_g$ to be the floor of the sum of expanded sizes of the leaves
of $g$, divided by $h$. Their expanded sets cover all copies of all
types in $g$. This proves (1), including its total budget.

## Progress with an approximate neighborhood

Write $N_r(H)=\#\{r':q(r,r')\le H\}$. For phases
$k=t,t/2,\ldots,2$ the entry invariant is
$$
 \max_r N_r(H_k)\le 2kh .                                                \tag{2}
$$
It holds initially and remains true within a phase because distances
only increase. Start each phase with every row active. At each step
rebuild the groups for the current signatures. For a group $g$ define
its neighborhood $C_g$ as the union of groups $g'$ with
$q(c_g,c_{g'})\le H_k-2\Delta$. For every $r\in g$,
$$
 \{r':q(r,r')\le H_{k/2}\}\subseteq C_g\subseteq
 \{r':q(r,r')\le H_k\}.                                                  \tag{3}
$$
This uses $H_{k/2}=H_k-4\Delta$. Remove all active rows in $g$ if
$|C_g|<kh$. A row stays removed for the rest of the phase even if
the grouping changes. When none are active, (3) at each removal and
monotonicity give (2) for the next phase.

There are at most $2k$ groups in $C_g$. Each of their representatives
has all $h$ copies of its type within $H_k$ of $c_g$, by $2e\le2\Delta$.
These sets of copies are disjoint by the separation in (1).
Also, every type present in $g$ has all its copies within
$\Delta+2e\le H_k$ of $c_g$. We can thus use the sharper type count
bound $K_g=\min(b_g,2k)$ for both $g$ and any nonempty subset of $g$.

Let $A$ be the still active rows and $g(r)$ the group of $r$. Define
$$
 U=\sum_{r\in A}|C_{g(r)}|,\qquad
 F_j=\sum_{r\in A}\sum_{r'\in C_{g(r)}}{\bf1}_{X_{rj}\ne X_{r'j}}
$$
for a fresh column $j$, and set $F_j=0$ for a previously selected
column. If $A$ is nonempty we show below how to find $F_j\ge U/32$.
Append this column to the signatures. For the analysis use the
integer potential
$$
 \Phi=\sum_{r\in A}\sum_{r'}\max(0,H_k+1-q(r,r')) .
$$
It is independent of the current choice of representatives. Every
pair counted by $F_j$ decreases it by one by (3). Other terms cannot
increase, including when active rows are removed. Since
$$
 \Phi\le |A|\,2kh(H_k+1)\le 2U(H_k+1),
$$
there is a multiplicative decrease by a factor at most
$1-1/(64(H_k+1))$. From $\Phi\le n^2(H_t+1)$ this gives less than
one after $M$ steps, since $\ln(n^2(H_t+1))<100L$. The diagonal term
of any active row is positive. Thus each phase terminates within $M$
column selections, justifying the budget $B$.

After the phase at two we have $N_r(H_1)<2h$ everywhere. Rebuild
the groups once more. If a group contained two different types, all
copies of both would be within $\Delta+2e\le H_1$ of its representative,
which is impossible. Since each group is now pure, the separation
in (1) prevents the same type from occurring in two groups. This
recovers the signed partition.

## Finding the column

Use the first $s$ columns for the smaller of $t$ and the least power
of two at least $\max(16t/k,64(B+e+1))$. For each active row its
neighborhood has at least $kh$ members, at most $h$ of any signed
type. Hence the squared norm of their ideal mean is at most $t/k$.
Indeed for fractions $p_y^+,p_y^-$ of the two orientations, this norm
is $t\sum_y(p_y^+-p_y^-)^2\le t\sum_{y,\pm}(p_y^\pm)^2\le t/k$.
On the list the average absolute observed mean is at most
$\sqrt{t/(ks)}+2e/s$. Any source disagrees with at least
$(1-|b|)/2$ of a population of signs of mean $b$. Even zeroing the
old columns leaves average score at least
$$
 U\left(\frac{1-1/\sqrt2-1/32}{2}-\frac1{64}\right)>U/16 .
$$

Use the [shifted sampler estimate](robust.md#finding-one-column-without-reading-the-list)
with $\eta=1/(65536L)$, $C=\lceil(1+2e)/\eta\rceil$ and exceptional
fraction $\eta/(2K_g)$. Apply it separately on each whole group
and on its nonempty active subset. For clarity, its bound needs only
the number of latent types present and at most $e$ errors per row.
A type with fraction $p$ contributes at most
$p\eta+2\eta/(2K_g)$ to the weighted total variation by the
[seed assignment](sampler.md#a-deterministic-schedule-of-probes).
The sum is at most $2\eta$. On a list of $s'>C$ slots, cyclically
using $C$ consecutive shifts per sampled slot preserves this bound.
There are at most $e$ corruptions in each run, giving clipped mean
estimates with average absolute error at most
$4\eta+2e/C+2e/s'\le6\eta$.

For each neighboring pair use the active-source mean and whole-target
mean in $(1-\mu\mu')/2$, multiplied by the two population sizes,
zeroing old columns. This identity counts ordered disagreements
also when the source is contained in the target. Average absolute
score error is at most $6\eta U$. Keep the half with larger estimated
total. The loss in true average is at most $6\eta U$ by subtracting
the half sums and dividing by $s'$. At $s'\le C$ read all remaining
columns and choose the largest exact score. There are at most $L$
halvings, yielding the required $U/32$.

## Work and scope

The projection labels cost $\widetilde O(B^4)$ to generate once
by marking the forbidden sums at each position. Each grouping costs
$\widetilde O(nB^4+K^2B)$, since the expanded mass per level is at
most $2n$, each node can try $O(B^3)$ projections of length at most
$B$, and the leaf merges and group distances use $O(K^2)$ comparisons
of signatures. Thresholds can be tested by direct scans as their
number is $O(B)$. Here the tilde hides powers of $L$, with
$\log(B+1)=O(L)$.

At a halving, seed enumeration and generation, including the $C$
shifts, cost
$$
 \widetilde O\left(E\left(n+s\sum_g K_g^{3/2}\right)\right)
 =\widetilde O\left(E(n+KtB)\right).
$$
Indeed $s=O(Bt/k)$ and $\sum_g K_g^{3/2}\le4K\sqrt{2k}$.
Scoring the at most $2k$ neighbors of each group costs
$O(Kks)=O(KtB)$ more. Reading the final at most $C$ columns costs
$O(nC)$. There are $O(B)$ groupings and $\widetilde O(B)$ halvings.
Using $K\le t$ and $B=O(E^2 L^5)$ gives the claimed polynomial bound.

For the [perturbed product mask](robust.md#application-to-masks) with
$K=h=t$, a specified pilot may therefore have polylogarithmically
many errors per physical row while keeping near-linear cost. For
instance, allowing up to $\lfloor(\sqrt{2\ln(4d)}-1)/4\rfloor$
errors in every row of every public block fits the raw peak estimate
$t+4\sum_b E_b$ there, with $d=t^2$. No exact pilot is needed.
The construction still uses near-repetitions of hidden patterns.
It does not select a mask on an arbitrary supplied Hadamard.

## One hint with errors in both directions

The [single-group argument](blocks.md#how-to-choose-the-signs) still works under an extra promise. Give the positions of one pilot block instead of every block. Besides the row bounds above, suppose each physical column differs from the ideal grid on at most $e'$ entries **within each true row class**, where $e'$ is polylogarithmic and $t>8e'$. After recovering the row classes from the pilot, choose any one of them. Apply the same noisy theorem to its transpose. Within this row class the ideal columns are signed copies of the distinct orthogonal columns of one outer factor $P_y$, each repeated $t$ times. The extra hypothesis supplies the error bound in this second call. Thus the two partitions needed for the mask are recovered in near-linear work. The row bounds alone do not supply this transposed error promise.
