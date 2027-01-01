# Finding rows that certify a common set of flags

Use a supplied sign Hadamard of dyadic order $2N$. Inherit $1\le S\le N$, $\tau>0$ and fixed $c\ge1$ from the flag contract. Write $U,V$ for its first and second halves of rows on the $N$ selected columns $J$, and $V'$ for the second half on the remaining columns. These are **raw** signs, with no normalization. Any physical halves are allowed. We want the [flags](lift.md#what-would-suffice) for $\ker U$ at squared length $S/W$, where $W=(100\ln(4N))^c$, $c\ge1$. Count all [charged work](../kh-sprint-2026-12-19/h1/scan.md#statement).

Here are two sufficient tests using adaptive scalar access. Both have observable success conditions. The first can give a numeric vector even in an unpaired kernel. The second can report all the flags without learning any mates. Neither test is guaranteed to succeed on every input. A [restricted lower bound](#what-comparisons-within-candidate-pairs-miss) explains a cost of replacing scattered sign reads by comparisons.

## Completing a short list of rows

Let $B$ be an $N$-row sign matrix with $l\le N$ columns and $\|B\|^2\le bN$, $b=1$ or $2$. Give any list $R$ of $q\ge1$ row indices. Find **all** rows $T$ in the real span of the given rows of $B$. This means membership restricted to the specified $l$ columns. Write $r=\operatorname{rank} B[R,:]$. For $l>0$,
$$
                       |T|\le bNr/l .                              \tag{1}
$$
In fact, after testing the first $s$ columns the number of survivors is at most $bNq/s$. Each surviving prefix has squared norm $s$ in a common space of dimension at most $q$. The energy of the whole matrix projected onto that space in these columns is at most $bNq$. Using $r$ at the final step proves (1).

Read the given rows. In physical column order use elimination on the $q$-vectors of anchor entries, retaining pivot columns and expressing each nonpivot as a combination of earlier pivots. For each candidate row store its pivot entries. Check each new nonpivot by that same combination, dropping the row on a failure. This tests exactly prefix membership because the pivot columns account for every linear relation. One can double the prefix length at each round, querying the fresh interval on all previous survivors, then applying these tests in order. The bound above gives $O(Nq\log(2N))$ probes and $O(Nq^2\log(2N))$ work in $O(\log(2N))$ rounds, including elimination. For $q=1$ this just follows rows agreeing up to sign with a given row. This uses an energy bound as in [learning repeated patterns](../h-geometry/sampler.md). Completing one span needs no hypothesis of equally repeated types.

## An actual vector from a dependence

Apply this procedure to $B=V'$ with $b=2$. Write $t=|T|\le2r$ and $d=t-r$. If $d>0$, take a unit vector $g$ on $T$ annihilating $V'[T,:]$ on the left. Then
$$
      v=V[T,:]^\top g,\qquad Uv=0,\qquad
             \|v\|^2=2N,\qquad \|v\|_\infty\le\sqrt t .            \tag{2}
$$
Indeed, the same combination of the full rows vanishes off $J$. Orthogonality gives the equation and the length. Read $V[T,:]$ to compute $v$. Divide by its peak and report its flags. This succeeds without errors if $2N/t\ge S/W$. In particular $q\le W$ suffices whenever there is a dependence. A relation with just one participant missing from the anchor list is found without being given that index or any coefficients.

There is a second bound when $q$ is larger. Compute an orthonormal basis $g_i$ of the $d$-space and use $g=\sum_i\epsilon_i g_i$ with signs. For each column $j$ the sum of squares of its coefficients $\langle g_i,V[T,j]\rangle$ is at most $t$. For independent fair signs the expected sum over $j$ of $\cosh(\theta v_j)$ is at most $N\exp(\theta^2t/2)$. Use $\theta=\sqrt{2\ln(4N)/t}$ and fix each sign to minimize the conditional expectation. The conditional expression for a column is the cosh of its scaled partial sum times the product of the remaining coefficient coshes, by the addition formula. Thus the peak is at most $\sqrt{2t\ln(4N)}$, while squared norm is $2Nd$. This suffices if
$$
                      Nd/(t\ln(4N))\ge S/W .
$$
Both computations fit the preceding work bound, including basis construction, the $d$ images and the sign choices. In particular $q$ can be any fixed log power for near-linear work.

**Small unpaired example.** Take the raw order-16 table $(-1)^{i\cdot j}$ on four-bit indices, second-half rows $0,1,2,3,4,5,6,8$ and excluded columns $1,2,3,5,6,9,10,11$. Starting at $0,1,2$ adds just row $3$. On the excluded columns the four rows sum to zero. The first three have rank three, and adjoining each other row except $3$ raises the rank. The sum on the selected columns in increasing order is $(4,4,0,4,4,0,0,0)$. Its boxed version has squared length four. Columns $0,4$ of $U$ have inner product $-2$, so this is outside the paired assumption below. A trivial closure on independent anchors gives no direction by (2).

## A test with no supplied pairing

Assume the columns of $U$ are projectively equal or orthogonal. If $U_j=\sigma U_i$ for distinct positions then $V_j=-\sigma V_i$ by full orthogonality. This also prevents a third occurrence, and all other orthogonalities carry over to $V$. Write $K\ge N/4$ for the known number of pairs and $D=N-2K$ for the singleton count. The kernel has one line on each pair, with coefficients $1,-\sigma$, and vanishes on the singletons. Here $S=2K$.

Read any one top row $x$ and bottom row $y$. Split $J$ by the sign
$$
                            z_j=U_{xj} V_{yj}.
$$
Each side $L$ contains exactly one member of every pair, hence has mutually orthogonal columns in **either** half. Take $A=U$ or $V$, complete any $q$ anchors on $B=A[:,L]$ with $b=1$ and read $A[T,:]$. By (1), $t=|T|\le Nr/|L|\le4q$. Retain just the positions
$$
                  P=\{j:A[T,j]\in\operatorname{span} A[T,L]\},    \tag{3}
$$
where the span in (3) is of columns. Test it by elimination in $O(Nq^2)$ work.

Every matched position passes. Picking one copy of each distinct projective column in $P$ gives an orthogonal family. Each has squared energy $t$ on $T$ in a space of dimension $r$, so the number of **singletons** passing is at most
$$
                         \lfloor Nr/t\rfloor-K .                  \tag{4}
$$
Intersect the retained sets of any polylogarithmic number of such tests, varying the halves, the split rows, the side or the anchors. If the measured intersection has size at most $2K+E$, print set there and clear elsewhere, for $\tau<1$. The same unit coefficients on **all** true pairs, zero on every singleton, witness every bit except the at most $E$ retained singletons. For $\tau\ge1$ all clear already works. This is a deterministic near-linear test for polylogarithmic $q$. It does not require the tests to find the same row relations.

* If one anchor has a second row agreeing up to sign on its side, its one-anchor test has $r=1,t\ge2$. Then (4) leaves at most $N/2-K=D/2$ singletons. This covers the entire band $E<D\le2E$ under this extra hypothesis, despite the [fixed-answer obstruction](cutoff.md#blocks-with-many-compulsory-clears).
* If $|L|=N/2$ and this happens, the side already accounts for the whole capacity $N/2$ of distinct projective columns. Thus **all** singletons on the opposite side fail (3). One such test on each side, potentially in different halves of rows, identifies the paired support exactly for every $K$.

For the second case put $m=N/2$. Use any four order-$m$ sign Hadamards with columns $u_i,v_i,p_i,q_i$, each positive on a chosen anchor row after signing. For the top basis take $a_i=(u_i,u_i)$ and $b_i=(v_i,-v_i)$, and for the bottom take $c_i=(p_i,p_i)$ and $d_i=(q_i,-q_i)$. Combine a top vector $w$ and a bottom vector $z$ into the two full columns $(w,\pm z)$. For $1\le i\le K$ combine $(a_i,c_i)$ and $(b_i,d_i)$, selecting both columns of the former and neither of the latter. For $i>K$ combine $(a_i,d_i)$ and $(b_i,c_i)$, selecting just the positive branch of the former and the negative branch of the latter. Each basis is used exactly once, giving a genuine Hadamard. The chosen anchors in the first copies split the selected columns into the $a_i$ on top and the $c_i$ on bottom. Every row has a repeat on the corresponding side. The other row positions, all column positions and signs and the four bases can be hidden. The split condition concerns the two rows actually used.

The repeat is a real condition. At $N=8$ use two copies of each order-eight binary character on top with opposite copies on bottom. Choose the positive branch on $0,1,2,4$ and negative on $0,1,3,5$. With zero rows for the split, both sides affinely span the label cube, so neither half has a projective row repeat on either side. Every one-anchor test for this split retains all eight positions.

## An obstruction for every split and every short anchor list

For **each** $N/4\le K<N/2$ there are inputs where even adaptive choices of splits and anchors yield no dependence in (2) and exclude no position by (3) with $q=o(\sqrt{N/\ln N})$. More generally this holds if the sides are replaced by arbitrary sets containing at least one member of each true pair. The obstruction is simultaneous, so the number of these tests is immaterial.

Put $m=N/2$. Take any two order-$m$ sign Hadamards $F,G$ and signs $\eta_j$. Form a sign Hadamard basis of size $N$ using
$$
                 a_j=(F_j,\eta_jG_j),\qquad
                 b_j=(F_j,-\eta_jG_j),
$$
where subscripts denote columns. Use both $(w,\pm w)$ for each basis vector. For a set $C$ of $K$ labels select both branches of $a_j$ on $C$. For every remaining label select the positive branch of $a_j$ and the negative branch of $b_j$. There are $N$ selected columns. Every side contains a copy up to sign of each $a_j$ for $j\in C$ in either half. The excluded columns include all $b_j$ in the same range.

Choose $C,\eta$ so all distinct rows of the $a$ columns restricted to $C$ have absolute inner product at most $L=4\sqrt{m\ln(4m)}$. To see existence, include labels independently with probability $K/m$ and independently take fair signs $\eta_j$. Within either half of this basis each row product sum has mean zero by orthogonality. Across the halves the signs give mean zero. In each case the summands are independent in $[-1,1]$, so the probability of exceeding $L$ in magnitude is at most $2\exp(-L^2/(2m))$. The union bound over row pairs is below $1/(m+1)$. The desired size $K$ is a mode of the binomial law, so its probability is at least $1/(m+1)$. The same choice works automatically for the $b$ columns, since changing the signs of the last $m$ rows preserves absolute row products.

On any $s$ rows the Gram on $C$ is at least $(K-(s-1)L)I$ as a quadratic form, by bounding each cross term by the sum of the two weighted squares. Consequently if $qL\le K/2$, every $q+1$ rows on every side and on $V'$ are independent. The closure of $q$ distinct anchors is just those anchors. Test (3) retains everything, and the left kernel in (2) is zero. Indeed **every** combination of at most $q+1$ rows with unit coefficient norm has squared energy at least $K/2$ on the excluded columns in the second half. Even approximate concentration on the selected columns fails for such a combination. This argument restricts the type of witness or exclusion test. It imposes no probe lower bound on unrelated ways of finding flags.

## What comparisons within candidate pairs miss

Here is a barrier even if the solver is told **more** about the possible mates. In this section only, allow adaptive reads of whole raw rows and columns plus scattered comparisons within specified candidate pairs. An arbitrary number of alternating rounds is allowed. A comparison gives the product of the two signs in one candidate pair at any one row. The solver can use the unselected pairs as well. The lower bound applies even with unlimited computation. At the end we show exactly how unrestricted scattered probes evade it.

Let $E=\lfloor N^{3/4}\rfloor$, $f=\lfloor E/2\rfloor+1$, $K=N/2-f$, $\tau\le 1/(8\sqrt W)$. These examples have $D=2f$ just beyond the no-read range. Take a dyadic number of groups $B$ dividing $N$ with $8W\le B\le4Wf$ and put $m=N/B$. For all sufficiently large orders no deterministic solver on the family below can always meet all three bounds
$$
    \#\text{raw rows}\le m/4,\qquad
    \#\text{raw columns}\le B/(8W),\qquad
    \#\text{comparisons}\le N^2/(512W^2 f).                         \tag{5}
$$
For example take $B$ of order $N^{1/4}$. Charging even one unit per comparison and $2N$ per line gives $\widetilde\Omega(N^{5/4})$ total cost. The exponent is attainable on this family even by comparisons alone.

### Genuine inputs

Index the rows in either half by $(x,y)\in[B]\times[m]$ and the candidate slots by $i=(b,j)\in[B]\times[m/2]$. Take any order-$B$ sign Hadamard $F$ and order-$m/2$ sign Hadamards $G_b$. Independently in each group use a hidden bijection $y\mapsto(h_b(y),a_b(y))$ onto $\{0,1\}\times[m/2]$. Define
$$
 A_i(x,y)=F_{xb} G_b[a_b(y),j],\qquad
 C_i(x,y)=(-1)^{h_b(y)} A_i(x,y).
$$
The $N$ columns $A_i,C_i$ are orthogonal, by summing in $x$ across groups and over the bijection within each group. Use both full columns $(w,\pm w)$ for each of them. The selected candidate pair at $i$ is
$$
                   (A_i,A_i),\quad (w,-w),
$$
where $w=C_i$ on a hidden set $I$ of $f$ slots and $w=A_i$ elsewhere. The two remaining columns at $i$ form the unselected candidate pair, with $(C_i,C_i)$ first. Thus a slot in $I$ gives two singletons and every other slot a true pair. All the layouts and factors except the bijections and $I$ can be public.

### Maintaining the transcript

Answer comparisons as though $I$ were empty, giving $+1$ on top and $-1$ on bottom. When a full column touches a group for the first time, exclude that group from $I$ and finish its bijection consistently. In every group still available for $I$, assign each $y$ touched by a raw row to a distinct unused $(0,a)$ on its first occurrence. The raw signs then agree with either choice of membership in $I$. At most $m/4$ of those slots have been used in any available group.

Any legal answer must set **both** positions in at least $N/(4W)$ candidate slots. Indeed if their number is $L$, squared length is at most $2(L+E)+4N\tau^2$. A true pair missed by this count and incident to no error must have both magnitudes below $2\tau$. Singletons are zero. The bound on $L$ follows from $(N-2f)/W$ and $E=o(N/W)$.

Discard all slots in the groups excluded by whole columns, at most $N/(16W)$ slots. Also discard slots with more than $Q_0=N/(32Wf)$ comparisons in either pair combined, at most $N/(16W)$ more by (5). Among the slots set twice there remain at least $N/(8W)$ eligible choices. If the output was already too short, use all eligible slots for the completion.

Take $f$ choices for $I$, capping each group at $a=\lfloor8W f/B\rfloor$. This is possible since $4W f/B\le a\le m/2$ eventually. If $l_b$ eligible choices remain in a group, then
$$
          \sum_b \min(l_b,a)\ge(2a/m)\sum_b l_b\ge f.
$$
In each such group at most $aQ_0\le m/4$ further $y$ values occurred in comparisons on these chosen slots. Assign all of them to bit zero too and complete the bijection. Every earlier answer is unchanged. The same counting with all eligible slots ensures feasibility of every prefix. Now $2f>E$ set positions must be zero, or the output was already too short. This proves (5).

### Two upper bounds on the family

For the comparison bound choose $g=\lceil2B/W\rceil$ groups. Mark their slots set on both positions, clearing any slot detected in $I$, and clear everything outside. The true pairs in these groups alone give squared length at least $gm-2f\ge S/W$ eventually. It suffices to have at least one member of $I$ outside the groups or detected within them, since $2(f-1)\le E$.

Put $k=\lceil f/g\rceil$. In each group it suffices to detect one member if at least $k$ occur. Embed the $m/2$ slot labels $j$ distinctly in the binary cube of size $m$. For each $j$ compare on top at every $y=j+u$ for the same list of shifts $u$, using any fixed $x$. Use the [binary shifts](../hs-actions/flags.md#first-call-fix-a-signed-subtotal) with field size the least power of two at least $4\log_2(m)\sqrt{m/k}$. Their mean-zero operator norm is at most $\frac14\sqrt{k/m}$ by the polynomial root bound. For any $k$ labels and the $m/2$ addresses with $h_b=1$, the average hit count over shifts is at least
$$
                    k/2-\tfrac14\sqrt{k/m}\sqrt{km/2}>0 .
$$
The list costs $\widetilde O(m/k)$ including generation. Trial division to find the field polynomial fits this bound since the field size squared already fits it. Thus total work is $\widetilde O(gm^2/k)=\widetilde O(N^2/(W^2 f))$. This matches the comparison scale up to log factors.

With raw access, in each group compare the **first** selected column of one slot with the **first unselected** column of that slot over the $m$ values of $y$ at fixed $x$. Their product gives $(-1)^{h_b(y)}$. One negative address exposes all the exceptional slots in this group by the allowed comparisons there. This costs $O(N)$ including finding the addresses and gives exact flags. It uses the supplied slot and group layout of this lower-bound experiment. It explains why (5) cannot be charged to unrestricted raw access.

For a small illustration take zero-based labels, $B=m=8$ and $h_b(y)=\lfloor y/4\rfloor$, $a_b(y)=y\bmod4$. Take all twelve slots of groups $1,2,3$ for $I$, or all twelve of groups $4,5,6$. The order-128 tables agree on all rows with $y<2$, all columns of group zero, and all allowed comparisons at $y=2,3$. The cross comparison sees the negative sign at $y=4$, where the within-pair tests distinguish the two hidden sets. This illustrates the information in a probe, independently of the asymptotic length and budget estimates.

The open question is how to locate enough useful row relations or other separating tests in the unrestricted pairing problem when no slot layout is supplied. The row-span procedure pays for locating a missing row given anchors. It gives no guarantee that a short anchor list generates useful relations.
