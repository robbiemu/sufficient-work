# Overlap two allows arbitrary local row changes

Fix $G=\mathbb F_2^k$, $d=2^k$, $W[x,y]=(-1)^{x\cdot y}$. For a sign Hadamard $B$ define $U=BW^\top/d$. For each row $x$, let $S_x$ be the support of $U_x$ and $F_x$ the affine hull of $S_x$ in $G$. Assume
$$
 |F_x\cap S_z|\le 2\qquad(x\ne z).                                      \tag{1}
$$
In particular this holds for Walsh quotient replacements on row flats with pairwise intersections at most two, even if each changed row comes from a different local sign Hadamard on its own flat. Indeed multiplication of Walsh row $x$ by any sign pattern on cosets of $V_x^\perp$ puts $S_x\subseteq x+V_x$. Unchanged rows have singleton supports and impose no additional requirement under (1). There is **no bound on the number of flipped cosets** here.

For $K\ge1$, the log count of such $B$ with at most $Kd$ differences from $W$ is
$$
 O(K(k+1)^5).                                                          \tag{2}
$$
Consequently some $O(d(k+1)^5)$ individual probes distinguish $W$ from all alternatives satisfying (1). Finding this list may take exhaustive computation. This is an obstruction to a construction of indistinguishable full completions at a fixed Walsh transcript. It does not solve the signing problem.

## Rectangles and components

The matrix $U$ is orthogonal. Every distinct pair of columns in $S_x$ occurs together in exactly one further row $z$. At least one such row exists by column orthogonality. If there were two, the three restrictions to those two columns would be mutually orthogonal nonzero vectors in two dimensions since their pairwise overlaps are exactly those columns. The partner rows for all pairs in $S_x$ are different by (1).

In each such rectangle the two rows are orthogonal on the two columns and vice versa. Its diagonally opposite entries therefore have equal magnitudes. Indeed for block rows $(a,b),(c,e)$, $ac=-be$ and $ab=-ce$ imply $c^2=b^2$ and $a^2=e^2$. For any $j\in S_x$, the other nonzero entries in column $j$ correspond bijectively to $S_x\setminus\{j\}$ via the partner rows, since each row sharing $j$ must share a second column. Thus the multiset of absolute nonzero entries is the same for row $x$ and column $j$. In every connected component of the bipartite support graph, all rows and columns have a common degree $n$ and the same multiset.

Call a component dominant if its largest magnitude $a$ is greater than $4/5$. Then each row has a unique entry of magnitude $a$ and so does each column. Match each row to its corresponding column, relabel the row by that column and negate it if necessary to put $a$ on the diagonal. Use $V$ for this relabeled signed matrix on the component, with column indices unchanged. Its off-diagonal part is skew-symmetric. Indeed if $V_{xz}\ne0$ for $x\ne z$, rows $x,z$ share $z$ and one other column. Opposite $V_{zz}$ in the rectangle must be the unique dominant entry in row $x$, hence the other column is $x$. The two-row equation gives $V_{zx}=-V_{xz}$.

Write $\rho=(1-a)/2$ on such a component. The squared norm off the diagonal in each row is $1-a^2\le4\rho$. Put $r_x=(1-U_{xx})/2$, the original fraction of changed entries in row $x$. For each original row in a dominant component, $\rho\le r_x$. When its matching or sign is not the original positive diagonal, $r_x\ge1/5$ because a nondominant entry has magnitude at most $3/5$. On all other components $r_x\ge1/10$.

Encode the indices of all rows in nondominant components. For each of those rows send its flat $F_x$, the degree $n$, one nonzero index and its value. Send the exceptional matched row indices, matching labels and signs in dominant components. All other original rows have their original labels and signs. This costs $O(K(k+1)^2)$ bits because $\sum_x r_x\le K$, each flat has a point-and-basis description, and entries are multiples of $1/d$ in $[-1,1]$. The names of dominant rows after relabeling are separate from the physical names in nondominant components. No listing of the connected components themselves is necessary.

## The common sampling step

Set $g=k+1$, $A=128g^2$. In each component sample rows independently with probability $p=\min(1,A/n)$. For a specified row $x$, form a graph on its $n$ support positions by retaining a pair if its partner row is sampled. The edges are independent since the partner rows are distinct. With high probability, simultaneously for all $x$ and every affine flat $H$ for which $N=|S_x\cap H|\ge n/2$, the induced graph on $S_x\cap H$ is connected.

Indeed for $p=1$ this is automatic. Otherwise a disconnected graph on $N$ vertices has a nonempty cut side of size $j\le N/2$ with no crossing edge. Its probability after summing over cuts is at most
$$
 \sum_{j=1}^{\lfloor N/2\rfloor} n^j \exp(-p jN/2)
 \le \sum_{j\ge1}(d\exp(-A/4))^j.
$$
Sum over $d$ rows and at most $2^{k^2+k}$ flats. The total is below $1/16$.

Here is how the sample is used. Suppose $H\subseteq F_x$ is known, contains a known nonzero coordinate with known value, and contains at least half of $S_x$. Suppose the full sampled rows are known, in the same indexing and signs as row $x$. For each sampled row other than $x$ with exactly two nonzero entries on $H$, use the corresponding two-term linear relation on the unknown row. It is valid because (1) excludes any further common coordinate outside $H$. Thus if one of the two entries of the unknown row is nonzero, the other one is as well and its value is determined. Propagating from the known coordinate recovers exactly $S_x\cap H$ and all values there, since the induced graph described above is connected. Every unreachable position of $H$ has value zero.

For a nondominant component send the full sampled rows by lists of their $n$ indices and values in $O(n g)$ bits each. Taking $H=F_x$ gives all these rows of the table. The expected cost is $O(K A g)$, since there are at most $10K$ original rows here.

## Learning unknown flats in dominant components

A dominant component with $a=1$ already has $V=I$. For the others, use successive stages indexed by $l=0,1,\ldots,k$, with $t=n/2^l$. At entry to a stage we know part of each row including the diagonal, with at most $t$ unknown nonzero coordinates. Initially just the diagonal is used. We explain below how the decoder learns the starting values and parameters.

The missing vector of Fourier coefficients has absolute sum at most $L=2\sqrt{\rho t}$ by Cauchy. If $\rho t<1/4$, stop. The known part evaluated on any Walsh column differs from the actual sign by less than one, so its sign recovers that whole signed row of $B$, and hence its Fourier coefficients. Otherwise select fresh independent rows with probability $p_t=\min(1,A/t)$, using the common sample at $l=0$. Encode each selected row in full **relative to its known part**, at cost $O(\rho t g^2)$ bits.

To justify the cost, the missing vector is the expectation of $L$ times a random signed coordinate vector or zero, by assigning mass proportional to absolute value divided by $L$. A mean of $\lceil128\rho t g\rceil$ such draws differs after evaluation on each Walsh column by at most $1/2$ simultaneously with positive probability. Indeed Hoeffding and the union bound give failure at most $2d\exp(-128\rho t g/(8L^2))<1$. Send the word of draws. Adding to the known evaluations and rounding to signs recovers the exact row. Include the selected index, $a$ and $n$ with every word, costing $O(g)$ additional bits already covered since $\rho t\ge1/4$. At stage zero this gives all selected rows without prior knowledge of their components.

At any stage the sampled rows whose supports contain the column $x$ are exactly the sampled indices of $S_x$, by skew-symmetry off the diagonal. The decoder therefore knows the affine hull $H$ of $x$ and these sampled indices, and $H\subseteq F_x$. With high probability every such hull misses at most $t/2$ support positions. For a fixed row and a particular affine flat missing more than $t/2$, the chance that all sampled support positions lie inside it is at most $\exp(-A/2)$, or zero if $p_t=1$. Summing over at most $d g 2^{k^2+k}$ choices of rows, stages and flats costs less than $1/16$.

For a component reaching stage zero, $n\ge2$ and the connected graph on the full support at stage zero has at least one edge incident to the diagonal of every row. Its partner is a sampled neighbor, so the decoder can find all such component labels from the sampled supports and identify their $a,n$. Every other dominant label has $V=I$ on its component. To check that no nontrivial component bypasses stage zero, a missing norm with $\rho n<1/4$ would allow rounding the positive diagonal alone, giving exactly $V=I$ as proved above.

Use the sample from **stage zero** for the two-term equations on every current $H$. The simultaneous connectivity assertion includes this choice even though it depends on the samples. Since $|S_x\cap H|\ge n-t/2\ge n/2$, the known diagonal determines all entries there. Use precisely these as the known part for the next stage, which consequently has at most $t/2$ unknown nonzero positions. The stage schedule only needs $a,n$ per row. By $l=k$ one has $t\le1$ and $\rho t<1/4$, so the process terminates.

## Total cost and probes

All sample sets can be drawn before forming the descriptions. In each stage the expected formal cost for a dominant row is at most $O(A\rho g^2)$, even when $p_t=1$. Sum over at most $g$ stages and all such rows using $\sum\rho\le K$. Together with the nondominant rows and the initial lists this is $O(Kg^5)$ bits, counting delimiters and the list of selected indices. Markov's inequality gives this order of cost at the same time as both high-probability events, by increasing the constant. The reconstruction proves (2).

For $B\ne W$ there are at least $d$ changes, since $\Delta=(W-B)/2=-B\Delta^\top W/d$ and the magnitude of each entry on the right is at most the number of changes divided by $d$. Put alternatives in shells $Kd/2<\operatorname{dist}(W,B)\le Kd$ for $K=1,2,4,\ldots,d$. A list of $C d g^5$ independent uniform probes misses a specified alternative with probability at most $\exp(-CKg^5/2)$. For a large enough absolute $C$, summing this bound using (2) gives a probability below one. A list can thus be found by exhaustive search. This argument concerns a fixed known center and does not supply an efficient generator or decoder for arbitrary raw inputs.

A boundary for the method is that an additional coordinate of overlap can invalidate a two-term equation. In particular a pair of support positions lying in several partner rows no longer produces independent edge samples. The earlier common-column argument allows larger overlaps if every row is sparse in its own quotient.
