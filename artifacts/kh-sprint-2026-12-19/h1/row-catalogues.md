# A row catalogue gives linear local entropy, without a shared partition

Let $A$ be a fixed sign Hadamard of order $d$. For each physical row $i$ give a known catalogue of at most $M$ possible sign rows. Include $A_i$ by increasing $M$ by one if needed. The catalogues can be unrelated. Put $L=\lceil\log_2(4dM)\rceil$.

**Theorem.** The number of sign Hadamards $B$ from these catalogues at distance at most $Kd$ entries from $A$ has natural logarithm $O(KL^2)$ for $K\ge1$. A fixed list of $O(dL^2)$ scalar probes distinguishes $A$ from every other such table simultaneously, without a distance bound. Also $O(dL^2)$ deterministic adaptive probes identify any input from the catalogues. The probe bounds allow unrestricted computation, including building the lists.

For a particular $B$ write $\rho_i$ for the changed fraction on row $i$, $\Delta=(A-B)/2$ and $Q=\Delta A^\top/d$. Then
$$
 \sum_i\rho_i\le K,\qquad Q=-B\Delta^\top/d,\qquad
 |Q_{ji}|\le\min(\rho_j,\rho_i),\qquad \sum_j Q_{ji}^2=\rho_i.
$$
Indeed $I-2Q=BA^\top/d$ is orthogonal, so $Q^\top Q=(Q+Q^\top)/2$ with diagonal $\rho_i$. Both expressions for $Q$ give the entrywise bounds.

## A short message

Independently draw counts $N_j$ from Poisson distributions of means $s\rho_j$ with $s=256L$. Transmit the sampled row indices with repetitions and the actual catalogue member at each occurrence. Also transmit the indices and row choices of all rows with $\rho_j\ge1/4$. These have a separate list of length at most $4K$.

Use the sample list to form
$$
 u_i=\frac1s\sum_{j:\rho_j>0} N_j Q_{ji}^2/\rho_j.
$$
Only transmitted data and $A$ are used. With failure probability at most $2d\exp(-s/16)$, all $\rho_i/2\le u_i\le3\rho_i/2$. Indeed a zero fraction gives zero identically. Otherwise $a_j=Q_{ji}^2/(\rho_i\rho_j)$ lies in $[0,1]$ on nonzero rows and $\sum \rho_j a_j=1$. The exponential moment of $\sum N_j a_j$ at $t$ is at most $\exp(s(e^t-1))$ by convexity of $e^{ta}$ on $[0,1]$. Take $t=\ln(3/2)$ and $-\ln2$ respectively for the two tails.

For each $i$ and catalogue row $r$ consider
$$
 J(i,r)=\{j\ne i:\langle B_j,r\rangle\ne0\}.
$$
The chance the sample misses this set is $\exp(-s\sum_{j\in J(i,r)}\rho_j)$. With failure probability at most $dM\exp(-s/8)$ every such set of weight at least $1/8$ is hit. The chance of more than $4sK$ draws is at most $1/4$ by the mean. Hence there exists a sample with all three properties.

## Decoding

For each untransmitted index $i$ keep only candidates $r$ differing from $A_i$ on less than $d/4$ positions. Insist on orthogonality to each sampled row of index $j\ne i$. For all $j\ne i$ require
$$
 |\langle A_j,r\rangle|/d\le 4u_j .
$$
The true row survives because changing $A_j$ to $B_j$ alters its normalized inner product by at most $2\rho_j$. A surviving false row differs from $B_i$ on a fraction $0<\sigma<1/2$ of the positions.

Set $v=(B_i-r)/2$, $c_j=\langle B_j,v\rangle/d$. Then $\sum c_j^2=\sigma$ by orthogonality, $c_i=\sigma$ and $|c_j|\le\sigma$ by support. For $j\ne i$ the tests also give
$$
 |c_j|=|\langle B_j,r\rangle|/(2d)\le 2u_j+\rho_j\le4\rho_j.
$$
The nonzero coefficients away from $i$ occur precisely on $J(i,r)$. Therefore
$$
 \sigma(1-\sigma)=\sum_{j\ne i}c_j^2
 \le4\sigma\sum_{j\in J(i,r)}\rho_j .
$$
Some sampled row must reject $r$, a contradiction. The message uniquely determines $B$. Each entry needs $O(L)$ bits, with list terminators and repetitions, proving the logarithmic bound.

## Consequences and scope

A distinct input has at least $d$ differences by $\Delta=-B\Delta^\top A/d$. For each shell $u/2<K_B\le u$ with $u=1,2,4,\ldots$ up to the first power of two at least $d$, put $K_B=\sum\rho_i$. A uniform sample of $C d L^2$ cells misses any one such input with probability at most $\exp(-CuL^2/2)$. Taking $C$ a sufficiently large absolute constant, the union bound over all inputs in all shells is below one. This gives the fixed distinguishing list. Applying the [local decision tree](local_tree.md) with any catalogue member as center gives the adaptive identification claim. A fixed list for one center need not distinguish arbitrary pairs.

For example, in Walsh coordinates each row might change on at most $b$ affine flats, with arbitrary directions and dimensions, even allowing overlaps or taking binary sums. There are at most $2^{k^2+k}$ affine flats on $k$ bits by listing a point and a padded basis. This gives $L=O(b(k+1)^2)$ and a common $O(db^2(k+1)^4)$ probe bound. One can even specify a different known row dictionary at every physical index. This rules out deriving a larger adaptive probe lower bound from these families for polylogarithmic $b$, without any intersection assumption. It leaves their efficient deterministic implementation open.

At order four swap two rows of Walsh. Their changed fractions are both $1/2$ and their two-by-two block of $Q$ is $\frac12\left(\begin{smallmatrix}1&-1\\-1&1\end{smallmatrix}\right)$. Either row contributes $1/2$ to each of the two corresponding unscaled estimates $Q_{ji}^2/\rho_j$. A sign reversal of one row instead has no off-diagonal correlations at all. The large-row list is what prevents an ambiguity of this kind. For arbitrary supplied Hadamards $M$ can be exponential in $d$. The argument does not produce a short list of candidates for a general row and gives no unrestricted H1 selector.
