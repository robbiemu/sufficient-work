# When can two matrix products approach zero without reaching it?

Use the [joint shared decoder](shape-rate.md#decoder-and-rate) with finite public real books. The first and second targets are $F=XY_1$ and $S=XY_2$, of sizes $m\times n_1$ and $m\times n$, with inner dimension $k$. Every draw has
$$
  \operatorname{rank} F=r,\qquad \operatorname{rank} S=k,
  \qquad 1\le r\le k,\quad n_1\ge r,\quad m,n\ge k.
$$
A single sender sees the three inputs and selects one word from each book. The same $m\times k$ word $U$ is used in both $UV$ and $UW$. The other words have sizes $k\times n_1$ and $k\times n$. With book sizes $(a,h,q)$ the charge is $ahq$, including unused triples. The budget is $ahq\le M$ and at $b$ bits take $M=2^b$. Allow stochastic encoding and optimize all three books and the split. The books are fixed across a finite law. Errors $D_1,D_2$ are mean squared Frobenius errors.

**If $r=k$, approachable simultaneous zero is always attainable.** Otherwise prescribe first row spaces $A,B\subseteq\mathbb R^{n_1}$ of dimension $r$, allowing $A=B$. Require precisely those spaces to occur. Write
$$
  d=\dim(A+B)=2r-\dim(A\cap B),\qquad
  u=\mathbf 1_{m=k},\qquad v=\mathbf 1_{n=k}.
$$
The table gives the **least** capacities and integer bits at which some such law can approach zero on both outputs without attaining it.

| First row spaces | Least Cartesian capacity | Least bits |
|---|---:|---:|
| $r<d\le k$ | $(2+u)(2+v)$ | $2+u+v$ |
| $d=r$ or $d>k$ | $2(2+u)(2+v)$ | $3+u+v$ |

At every integer bit rate from the indicated one up, a law below has this failure with $D_2=0$ all along the approximating sequence. We give its full answer at every budget on $D_2$. The law may vary with rate. The separate capacity column concerns the first possible failure when the bound $M$ may be any integer. The integer-bit answers also hold under separate field rounding.

These examples allow strictly positive inputs whenever each prescribed space contains a strictly positive vector, a necessary condition. The decoder entries can have either sign. For arbitrary real row spaces the claims hold with real inputs.

* For $r<k$ without prescribed row spaces, the least bits are $3+u+v$ when $n_1=r$ and $2+u+v$ when $n_1>r$. In the latter case one can take two spaces sharing $r-1$ independent rows. For instance, use subsets of $r+1$ independent positive rows.
* For **any** law the larger lower bound applies if all first kernels coincide or the span of all first rows has dimension above $k$. A common kernel fixes the row space. It can matter even with many first columns.
* Thus for $r=2,k=3$ and $m,n>3$, two first columns require three bits. Three first columns permit two bits with distinct first planes. In four first coordinates, two planes meeting only at zero require three bits again.

## Two draws at two bits

Take $m=n=4$ in the three-column case above. Let $w(t)=(1,t,t^2,t^3)^\top$ and use $X_i=[w(1),w(2),w(i)]$ for $i=3,4$. Let $V$ have rows $(1,t,t^2)$ for $t=1,2,3$. Define
$$
 T_3(\epsilon)=\begin{pmatrix}1&0&0\\0&1&0\\1&1&\epsilon\end{pmatrix},
 \qquad T_4(\epsilon)=\begin{pmatrix}\epsilon&1&1\\0&1&0\\0&0&1\end{pmatrix}.
$$
Use the two strictly positive triples $(X_i,T_i(0)V,X_i^\top)$ with equal masses. The first row spaces share exactly the middle row direction of $V$. At split $(2,1,2)$, use $U_i=X_iT_i(\epsilon)$, first word $V$ and $W_i=T_i(\epsilon)^{-1}X_i^\top$. For $\epsilon>0$ second predictions are exact and first errors vanish in the limit. Exact second products need at least two shared and two second words because both their column and row spaces differ, by Vandermonde independence. Each shared word must be injective, so the different first row spaces need two first words. Thus four cells suffice to approach zero and eight are necessary and sufficient to attain it, the latter by the source factors.

## How the row spaces enter

Suppose both errors tend to zero. Pass to a subsequence with one split and one assignment on the positive-mass atoms. For each atom a message with combined error no greater than the conditional mean exists. Finiteness gives the subsequence, and every used prediction converges to its target.

Make a bipartite graph of used $U,W$ indices with an edge for every used pair. Within each component choose inner coordinates making $k$ rows of a root $U$ the identity. A nonsingular limiting minor of one incident $S$ certifies this choice eventually. Read neighboring $W$ words off these rows, then recover neighboring $U$ words by inversion on fixed nonsingular column minors. Continue along a tree, using row minors for the other direction. Every word on the component converges in these coordinates and retains rank $k$. Left inversion now gives a finite limiting first word for each first label used in this component. Those words solve all the local equations. If $r=k$, use the same normalization on the graph of $U$ versus **all** $V,W$ labels, since both products have rank $k$. The limits then solve every equation.

### A linear test for an assignment

For any fixed assignment first solve the local equations just described. They can also be solved directly using the exact targets and the same tree procedure, checking every edge and repeated first label. A failed local check precludes approximation. Solutions within a component differ only by one invertible inner change, since normalization fixes them uniquely.

Concatenate the local first words in label order within component $i$ and let $X_i$ be the row space of that block. Let $\pi_i$ project all $h$ first-label blocks of coordinates onto those present in $i$. Form
$$
       L=\bigcap_i\pi_i^{-1}(X_i).
$$
Exact realization is equivalent to $\pi_i L=X_i$ for every $i$. Indeed the rows of a global concatenated first book must lie in $L$ and span each projection. Conversely $k$ rows of $L$ can simultaneously span all these images. For each image of positive dimension, some full-size minor of its projected list of $k$ rows is a nonzero polynomial in coordinates on $L^k$. The product of finitely many such polynomials is nonzero somewhere over the reals. Two matrices with $k$ rows and the same row space differ by invertible left multiplication, by row reduction. This aligns each component with the resulting book.

When a common block of labels occurs in every component and all remaining labels are used in only one component each, let $Z_i$ be the local word matrix on that common block. Exactness requires and suffices that all $\operatorname{row} Z_i$ coincide. Approximation requires and suffices that their sum have dimension at most $k$.

Indeed the stack of the normalized common blocks along the sequence has rank at most $k$, since all are left multiples of a single book block. This rank bound persists in the limit. Conversely take a $k$-row matrix $Z$ spanning the sum and write $Z_i=T_i Z$. Approximate each $T_i$ by invertible matrices $T_i'$ and use $UT_i'$ and $(T_i')^{-1}W$ on this component with common block $Z$. Apply $(T_i')^{-1}$ to its private first words too. Only the common first predictions can have an error and that error tends to zero. For exactness all $T_i$ can be chosen invertible precisely under the equality condition. In particular this argument covers $h=1$. For multiple shared labels, testing the **concatenation** matters. The two first labels in the [vector example](shape-rate.md) each have the same one-dimensional row space in every component, yet the concatenated pair loses rank on the low group.

### Counting below the thresholds

In any failure the graph on shared and second labels must have several components, so $a,q\ge2$. If $m=k$ and $a=2$, each component has just one $U$. There are at most $ah$ distinct first and $q$ distinct second targets. A joint sender can store them in private lists with one shared identity. If $n=k$ and $q=2$, each component has just one limiting, invertible $W$. Absorb it into every $U$ there, apply its inverse to the local first words and use one second identity. At most $hq$ first words suffice. Neither move increases capacity or the sum of separately rounded field lengths.

Consequently $a\ge2+u$ and $q\ge2+v$. The common-block test excludes failure with $h=1$ when the first row spaces all agree or their total span exceeds $k$. This proves both lower bounds, including after taking the ceiling of the base-two logarithm.

## The higher threshold by extension of the vector source

Use the [vector construction and budget proof](shape-rate.md#positive-sources-at-every-remaining-rate) unchanged on the second output. In its notation $j=1,2$ distinguishes two first columns. Replace these labels by matrices with row spaces $A,B$ respectively.

Choose a column $z$ not annihilated by either space. For each label choose a basis $\alpha_j,\beta_{j,3},\ldots,\beta_{j,r+1}$ of its space with
$$
   \alpha_j z=1,\qquad \beta_{j,l}z=0.
$$
Replace **every** first private column $f$ of label $j$, including the preliminary inputs and decoder words, by
$$
    f\alpha_j+\sum_{l=3}^{r+1} e_l\beta_{j,l}.
$$
All the vector construction's changes of inner coordinates that act on $f$ before the final positivity change leave the added coordinates fixed. In particular, the low shared matrix sends $e_l$ to the same column of $Z$ along the approach and at the endpoint. Each new first target has rank $r$ since its original column is independent of the added columns. For positivity take $z=e_1$, choose positive $\alpha_j$ and scale the other basis rows sufficiently small. The vector source after its positive coordinate change had strictly positive first inputs, which remain positive after the perturbation. For general spaces one can omit the positivity change.

Right multiplication by $z$ recovers the vector targets and turns **any** competing decoder into a vector decoder of the same rate. It preserves exact first output, takes vanishing first error to vanishing first error and leaves the entire second problem unchanged. Conversely the lifted approach has first errors equal to the old error columns times $\alpha_j$, and the lifted endpoint is exact on the first task. Thus for the same $N,\delta$ the first infimum is zero at every $D_2$ budget $\mathcal B\ge0$ and is attained exactly when $\mathcal B\ge4\delta^2/N$. Negative budgets are infeasible. An extra first word still gives exact zero on both tasks, using the original three-word construction with the same additions. The shared upgraded word corresponds to label 1 on the low and high draws.

This proves the integer-bit upper bound. A smaller packed witness at the three boundary shapes is checked below.

## Different spaces fitting in one first word

Assume $r<d\le k$. Put $s=d-r$ and $c=k-s$. Then $c\ge r\ge s\ge1$. First choose the number $p$ of shared groups and the number $l$ of high second modes.

| Rate | $p$ | $l$ |
|---|---:|---:|
| Any integer $b\ge2+u+v$ | $2^{b-1-v}$ | $1+2v$ |
| Least Cartesian capacity | $2+u$ | $1+v$ |

The budget is $p(l+1)$. There is one low draw in group 0 with mode $\lambda=1$. Each group $1\le i<p$ has one high draw for each of the first $l$ numbers in $(1,3,5)$. Write $f=L,H$ for low or high and $N=1+l(p-1)$. Take uniform probabilities.

### A source and an approaching code

Use full-rank factors $B_i,C_i,R_f,T_f$ of respective sizes $m\times c,m\times s,c\times n,s\times n$ with $B_i^\top C_i=0$ and $R_fT_f^\top=0$. Take all columns in the combined list of the $B_i$ from a positive Vandermonde matrix with distinct positive nodes, so every subset of at most $m$ columns is independent. Take the rows in both $R_f$ from such a list in dimension $n$. Write $D_L,D_H$ for $c\times n_1$ matrices of rank $r$ spanning $A,B$ by rows. They may be strictly positive, by taking a positive row and small independent variations of it. The targets are
$$
       F_i=B_iD_f,\qquad
       S_{i\lambda}=\lambda(B_iR_f+\delta C_iT_f).
$$
Here $\delta>0$ is small. Below we specify how to choose the tail factors for the two sets of examples.

Stack blocks vertically as $[D_f;0]$. The preliminary inputs are $[B_i,C_i]$, $[D_f;0]$, $\lambda[R_f;\delta T_f]$. Their products have ranks $r,k$. To get strictly positive inputs when the $D_f$ are positive, first rescale $C_i$ by $\eta$ and $T_f$ by $1/\eta$. Left-multiply the private factors by
$$
 E=\begin{pmatrix}I&-P\\0&I\end{pmatrix}
   \begin{pmatrix}I&0\\Q&I\end{pmatrix},
$$
where $P$ is the $c\times s$ all-ones matrix and $Q$ is an $s\times c$ matrix of small equal positive entries. Right-multiply the shared factors by $E^{-1}$. At $\eta=0$ the latter products $[B_i,0]E^{-1}=[B_i,B_iP]$ are strictly positive. For small $Q$, both $E[D_f;0]$ and $E[R_f;0]$ are positive by inspection. Thus choose $Q$, then small $\eta>0$, then small $\delta>0$. This change only describes the source inputs.

Take a single $k$-row word $V$ spanning $A+B$ by rows. Choose invertible $G_f$ with
$$
                  G_f V=[D_f;J_f].
$$
Indeed append $s$ independent rows modulo the row space of $D_f$ to span the sum and use row reduction. An approaching code of sizes $(p,1,l+1)$ uses
$$
   U_i=[B_i,\epsilon C_i]G_f,\qquad
   W_{f\lambda}=\lambda G_f^{-1}[R_f;(\delta/\epsilon)T_f].
$$
Second errors vanish identically. First offsets are $\epsilon C_iJ_f$. At $\epsilon=0$ use a zero lower block in the private second words. This makes the first task exact with mean second error
$$
       B_{\rm rank}=\frac{\delta^2}{N}\sum_{i,\lambda}\lambda^2\|C_iT_f\|_F^2.
$$
Two first words $[D_f;0]$ with the preliminary shared and second inputs give both outputs exactly at one extra bit.

### Forced counts and the first possible capacity

Take the columns of $B_i$ in order, with every node at group $i+1$ larger than those at group $i$. Choose all rows of $D_H$ to have value one on a fixed linear functional. Take one such row and add independent variations vanishing on the functional, using repetitions if needed. For positive rows one can normalize at the first coordinate. Thus the second rows distinguish all high $F_i$. Low and high already have different row spaces. The $N$ nominal second products at $\delta=0$ are distinct as well. Their $(1,1)$ entries separate the modes, the second rows separate high groups at fixed mode, and the two kinds have different row spaces.

For the least-capacity examples extend each $B_i$ and $R_f$ to full rank $k$ using further distinct Vandermonde columns and rows projected off the old spans. These extended spaces are distinct across groups when $m>k$ and across kinds when $n>k$.

Exact zero requires
$$
             ah\ge p,\qquad aq\ge N,\qquad ahq\le p(l+1).
$$
For $n>k$ in these least-capacity examples the two second row spaces force $q\ge2$, hence $q=2$. All highs use one $W$, so $a\ge p-1$. For $p>2$ this forces $h=1$. For $p=2$ we have $m>k$ and the second column spaces give $a\ge2$, with the same conclusion. For $n=k,p\ge3$, $2N>p(l+1)$ already gives $h=1$.

For $n=k,p=2$, counting second cells gives $h\le2$. The different column spaces give $a\ge2$. If $h=2$, its two words must have row spaces $A,B$ because each used $U$ is injective. No two high modes can share $W$. Indeed the corresponding shared matrices would then be proportional with the ratio of the modes, by right inversion. They cannot give the same nonzero $F_1$ on the same first word. This would require $q\ge l$ and $aq\ge2l>l+1$, impossible.

Finally $h=1$ cannot give both outputs exactly. More quantitatively, exact first products require $\operatorname{rank} V\ge d$. Each used $U$ must kill at least $d-r=s$ independent directions in the image of $V$ to give first rank $r$. Each second prediction has rank at most $c$. This costs at least $B_{\rm rank}$, since the two terms in each target are orthogonal in both row and column spaces. Choose $\delta$ small enough that their positive singular values are ordered with the dominant $c$ first. The squared error of any rank-$c$ approximation is at least the squared norm lost by projection onto its row space. Such a projection retains at most the sum of the top $c$ squared singular values, by expanding in right singular vectors with weights between zero and one summing to at most $c$.

### All second budgets at the indicated integer bit rates

For $\mathcal B<0$ the problem is infeasible. For every $\mathcal B\ge0$ the first infimum is zero. The following cases determine exactly when it is attained. They include additional choices of the tails that ensure the stated answers. Write $Z_i=C_iT_f$.

| Shape and rank condition | Exact first error zero is feasible when |
|---|---|
| $n=k,\ p\ge4$ | $\mathcal B\ge B_{\rm rank}$ |
| $n>k,\ 2c>k$ | $\mathcal B\ge B_{\rm rank}$ |
| $n=k,\ p=2,\ s<r$ | $\mathcal B\ge B_{\rm rank}$ |
| $n>k,\ 2c=k$ | $\mathcal B\ge\min(B_{\rm row},B_{\rm col})$ |
| $n=k,\ p=2,\ 2c=k$ | $\mathcal B\ge B_{\rm col}$ |
| $n=k,\ p=2,\ s=r,\ 2r<k$ | $\mathcal B>B_{\rm high}$ |

Here $2c=k$ implies $s=r=k/2$. Only $m>k$ permits $p=2$. All the cutoffs are strictly positive. The row and column bounds concern **different** reallocations. The last row is an open endpoint.

For the lower bounds suppose the first output is exact. At each atom keep an exact-first message of least second cost among those used. This deterministic choice suffices even for stochastic senders. We need only consider mean second error at most $B_{\rm rank}$. All individual second predictions are then within $O(\delta)$ of their nominal products. In particular $aq\ge N$ persists. The same holds for every rank exclusion below based on a nominal nonzero minor, by finiteness. No bound on the entries of the decoder is used.

For $n=k,p\ge4$ the count $2N>p(l+1)$ forces $h=1$. For $n>k,2c>k$ the two nominal second row spaces together span more than $k$ dimensions. They cannot share $W$, so the previous argument for $q=2$ applies. When $p=2$ the nominal second column spaces together also exceed $k$, forcing $a\ge2$. This proves the first two rows of the table.

For $n=k,p=2$ the counts require $h\le2$ and, if $h=2$, $aq=4$. With $2c>k$ low and high cannot share $U$ by nominal column spaces. Thus $a=1$ is impossible and $(a,q)=(2,2)$ cannot provide three high modes on a single high matrix. With $(4,1)$ two high modes use the same first word as well as the same second word. Since the first products agree and have rank $r$,
$$
   \operatorname{rank}(\widehat S_{1\lambda}-\widehat S_{1\mu})
    =\operatorname{rank}((U_\lambda-U_\mu)W)\le k-r.
$$
The same bound holds for any repeated private pair on two high modes. If $s<r$, the nominal difference has rank $c>k-r$, which proves the third row.

#### Two ways to keep a common space

Suppose $2c=k$. For $n>k$ write $\mathcal R$ for the span of the rows of $R_L,R_H$ and $P_{\mathcal R}$ for orthogonal projection onto it. The dimension is $k$. Take the first row of each $T_f$ nonzero perpendicular to $\mathcal R$, and the remaining $s-1$ rows independent in $\mathcal R$ perpendicular to $R_f$. Choose mutually orthogonal columns within each $C_i$. Define
$$
  B_{\rm row}=\frac{\delta^2}{N}\sum_i\|Z_i(I-P_{\mathcal R})\|_F^2.
$$
In this case there is one mode per group. A single $W$ puts the vertical stack of all second predictions in a common row space of dimension at most $k$. At $\delta=0$ the stack has row space $\mathcal R$. The stack's actual Gram matrix has no cross terms between $\mathcal R$ and its complement, by the orthogonality choices. For small $\delta$ this space therefore retains the top $k$ singular directions. Projection achieves the indicated least error. To realize this with exact first outputs, take $W$ with rows a basis of $\mathcal R$ and choose $U_i$ by $U_i W=S_{i1}P_{\mathcal R}$. Choose $L_f$ with $R_fL_f=D_f$ and $T_f L_f=0$ by full row rank. Then $V_f=W L_f$ gives $F_i$ because $T_fP_{\mathcal R}L_f=0$. This fits $(p,2,1)$.

When $p=2$, let $\mathcal C$ be the $k$-dimensional span of both $B_0,B_1$ by columns, with orthogonal projector $P_{\mathcal C}$. Take at least one column of some $C_i$ outside $\mathcal C$. The common column-space cost is
$$
  B_{\rm col}=\frac{\delta^2}{N}
        \sum_{i,\lambda}\lambda^2\|(I-P_{\mathcal C})Z_i\|_F^2.
$$
For $p>2$ set $B_{\rm col}=+\infty$. For $p=2$ a single shared $U$ giving exact first products must span $\mathcal C$ since each $D_f$ has rank $c=r$. This lower bound is achieved by taking a basis of $\mathcal C$ for $U$, two first words for the $F_i$, and a second word for the projected product on every draw. The split is $(1,2,l+1)$.

For $n>k$, only $h,q\ge2$ remain. Then $ah=p$, $q=2$ and the $p$ distinct first targets occupy every first cell. Each row uses at least two such targets, whose columns together have rank $k$ since $r=c$ and the $B_i$ are in general position. Thus each $U$ is injective. The first label of the unique low target has row space $A$ and would have to occur on every row. Consequently $a=1$ and $p\le2$ by the number of second targets. This proves the fourth row.

For $n=k,p=2,2c=k$, choose $C_i$ almost in $\mathcal C$ while keeping a nonzero component outside it. Specifically, start with a basis in $\mathcal C$ perpendicular to $B_i$, then perturb a column by a small nonzero vector perpendicular to $\mathcal C$. Ensure
$$
                       N B_{\rm col}<2\delta^2\|Z_1\|_F^2.
$$
This choice is independent of $\delta$ after cancellation. With $h=2$, $(a,q)=(4,1)$ repeats a private pair on two high modes. So does $(2,2)$. Indeed three distinct high second targets require both shared indices. One of them must also serve the low. That word is injective by the two first column spaces, so the two first labels have row spaces $A,B$. Only the latter can serve a high. By the rank bound on differences, the sum of the two squared errors is at least
$$
     \tfrac12(\lambda-\mu)^2\delta^2\|Z_1\|_F^2
          \ge 2\delta^2\|Z_1\|_F^2.
$$
This uses the squared norm inequality for the difference of two residuals and the best rank-$c$ tail. The remaining possibility with $h=2$ is $a=1$, which gives precisely the column cost. This proves the fifth row.

#### An open endpoint even with strictly positive source inputs

In the last row $s=r$ and $2r<k$. Write $Y=B_1R_H+\delta Z_1$ and put
$$
                     B_{\rm high}=35\delta^2\|Z_1\|_F^2/N.
$$
Here $35=1^2+3^2+5^2$. Scale $Z_0$ so its smallest positive singular value squared exceeds $35\|Z_1\|_F^2$, before choosing $\delta$. At cost at most $B_{\rm high}$ the low second prediction must have rank $k$. The counting above leaves only $(4,2,1)$ as $B_{\rm high}<B_{\rm rank}$. Its $W$ is invertible and the low first word has row space $A$, so all highs use the same other word $V_H$.

Consequently every high prediction $\widehat S_{1\lambda}$ takes $W^{-1}V_H$ to $F_1$. Choose $r$ independent columns of $F_1$ and let $\mathcal M$ be the span of the corresponding columns of $W^{-1}V_H$. Their images certify that $\dim \mathcal M=r$. On $\mathcal M$ every high prediction is the same map $L$ of rank $r$ into the column space of $F_1$. Extend $L$ by zero on $\mathcal M^\perp$. Write $P$ for column projection onto $\operatorname{col} F_1$ and $Q$ for projection onto $\mathcal M$. Restricting all three second errors to $\mathcal M$, their sum is at least
$$
 \sum_\lambda\|\lambda YQ-L\|_F^2
 =35\|(I-P)YQ\|_F^2+8\|PYQ\|_F^2+3\|L-3PYQ\|_F^2.
$$
The sum of the first two terms is the trace on $\mathcal M$ of $Y^\top(35(I-P)+8P)Y$. Its bottom $r$ directions are precisely the rows of $T_H$. Indeed $P C_1=0$ and $B_1^\top C_1=0$, so the two parts are orthogonal also in this weighted norm. Choose $\delta$ small enough for strict spectral separation. The minimum trace is $35\delta^2\|Z_1\|_F^2$ and requires $\mathcal M=\operatorname{row} T_H$, by the same projection argument as for the top singular values. Then $PYQ=0$ while $L\ne0$. The cutoff cannot be reached.

For every larger budget, use $W=I$ and the exact low shared word $S_{01}$ with any first coefficient giving $F_0$. Factor $F_1=H D$ through $r$ columns and take a right inverse $T_H^+$ of $T_H$. For the three high words and their common first word use
$$
     U_\lambda=\lambda B_1R_H+\epsilon H T_H,\qquad
     V_H=\epsilon^{-1}T_H^+D,
$$
choosing the right inverse with columns in the row space of $T_H$. Then $R_HT_H^+=0$, so the first output is exact and the second error tends to $B_{\rm high}$. Selecting $U_\lambda$ on a high draw uses joint information.

## The first possible Cartesian count for the higher threshold

For this count only, specialize the [shape construction](shape-rate.md#positive-sources-at-every-remaining-rate) to $p=2+u$ and $l=1+v$ high modes from $(1,3)$, replacing the mode count called $d$ there by $l$. The target capacity is $2p(l+1)$. The same positivity and approach hold, with the same small-$\delta$ recipe. By the matrix extension above it suffices to exclude exact vector decoding. All row and column indices below refer to the books. A row denotes one shared label.

The vector argument gives
$$
      ah\ge2p,\qquad aq\ge l(p-1)+1,\qquad hq\ge 2(l+1).
$$
Indeed the first and second target counts give the first two bounds. A fixed private pair $(v_j,W)$ requires the stack of its $[S,F]$ blocks to have rank at most $k$. The [rank tests](shape-rate.md#fixing-the-size-before-optimization) exclude sharing between the two lows, between a low and a high, and between distinct high types $(j,\lambda)$. These tests work for the indicated subsets of modes, which keep the values $f_j/\lambda$ distinct. Thus $a\le p$ and $h\ge2$. For $m>k$ the column spaces force $a=p$ with one row per group.

* If $n>k$, low and high second row spaces force $q\ge2$, hence $q=2$ and $ah=2p$. Each low uses the same $W$, and each high uses the other $W$. Within a group the common second product therefore fixes one $U$ by right inversion. All first cells are occupied by distinct targets, so duplicate rows are impossible. Each group uses exactly two first cells on its row. If $p=3,a=2,h=3$, three groups of two cells do not fit. Hence $a=p,h=2$.
* For $n=k,m>k$ we have $p=2$, $a=2$ and the high row needs $q\ge2$. Thus $(h,q)$ is $(2,3)$ or $(3,2)$. In the latter case each second word is paired with two different first labels on the high group. Both lows must use the same second word since their shared matrix is injective. Only one first label remains for it, which is impossible.
* For $m=n=k$, $p=3$. The inequalities give precisely $(a,h,q)=(2,3,3),(3,3,2),(3,2,3)$. The first two require additional checks below.

For $(2,3,3)$ all first cells are occupied by distinct targets. Each high first target stays on one row for both modes. Two different high groups on a row would require four second words. Thus each row serves one high group and one low. On either row the high modes use proportional private matrices, since $U$ is invertible. The two pairs of second indices must intersect. The lows must use different second indices, since otherwise their common second target would fix identical shared words. Hence all three second words are proportional. This would make the low second target proportional to a high one. That is impossible for small $\delta$. At zero the low target has rank $k-1$ and each high target has rank $k$, so they remain linearly independent as matrices.

For $(3,3,2)$ all six private pairs are occupied, one per type, including the two lows as separate types. For a fixed mode, both high first labels must use the same second index. Otherwise each of the two groups' second targets at this mode occupies two different second cells, requiring at least seven cells for the five distinct targets. The two modes must use different second indices since four types cannot use three first slots at one index. Hence each second index also serves one low. At a fixed $W$, the coefficients $S^{-1}F=W^{-1}v$ for the three slots are therefore, as unordered triples,
$$
    (f_1,f_2,\alpha x),\qquad
    (f_1/3,f_2/3,\beta x),\qquad
    x=S_\delta^{-1}g=(4,3,0,\ldots,0)^\top/25,\quad
    \{\alpha,\beta\}=\{1,2\}.
$$
An invertible change must identify the triples. Their unique relations have coefficient lists $(6\alpha,-\alpha,-25)$ and $(18\beta,-3\beta,-25)$, since $25x=6f_1-f_2$. Comparing the sole positive term and the two negative ratios to it forces $\alpha=3\beta$, impossible.

In the remaining split $(p,2,l+1)$ every first cell and private pair is used exactly once per respective target or type. The two high labels use different first words. For $l=1$ this follows from the unique high $W$. For $l=2$ each high label keeps one first word across both modes, and the four types cannot fit in three second slots on a single first word. Consequently each first word occurs with $l$ high second indices. A mixed low and high row is impossible. For $l=1$ the unique high $W$ on that row occurs with the low first word on another high. For $l=2$ the analogous overlap follows because two sets of size two in three indices must meet. Stacking the mixed row's low first and high second predictions with that other high's pair gives rank at most $k$, contrary to [rank test 3](shape-rate.md#fixing-the-size-before-optimization). The two lows therefore share a row. Each high row combines the two labels of one group, since two different groups would need either two different targets on the unique high $W$ or four second indices. The high pair forces independent first words. An injective low matrix cannot send them to $g,2g$. This finishes the capacity count.

## Verification and limits

Run `python3.11 -B check_matrix_threshold.py` here. The [rational fixtures](check_matrix_threshold.py) and [transcript](check_matrix_threshold.txt) cover both rates, the overlap test, split counts, the open endpoint, source positivity, and the competing projections. The lift fixtures check identities and exact rank exclusions at $\delta=1/(300k)$. For the lifted all-budget conclusion take the small parameter prescribed by the vector proof. The vector premise is [shape-rate.md](shape-rate.md) at SHA256 `af4434e1e932bff75d6432bd95db0f6af4315f88ad23066591b4c64cc713de0d`. The proofs supply the quantifiers over dimensions, laws and arbitrary reals.

A finite recipe for small parameters uses the choices in order above. For the matrix construction, halve positive trial values for $Q,\eta$ until the stated positivity tests hold, in that order. Bound all residuals under $B_{\rm rank}$ about their nominal targets by $2\delta\sqrt{\sum\lambda^2\|Z_i\|_F^2}$. Choose $\delta$ small enough for positivity and the indicated singular-value separations. Require twice the residual bound to be below all nonzero nominal second separations and the smallest positive singular values in the nominal rank exclusions. For rational inputs these tests can use the [minor bound](shape-rate.md#checking-and-accounting), with sums of absolute values as norm upper bounds. Constructing the products takes linear work in the number of draws at fixed dimensions. An all-pairs check of the nominal separations and ranks takes quadratic work at fixed dimensions. Neither estimate charges real bit precision.

The thresholds concern simultaneous zero under a free, jointly chosen packed split. The lower bounds do not settle general positive optima. The examples use a source designed for each rate. A remaining question is how the threshold changes when three or more first spaces are individually prescribed and only some pairs fit together in $k$ dimensions.
