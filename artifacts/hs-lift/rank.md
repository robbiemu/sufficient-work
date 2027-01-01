# Matching the degree bound for mask selection

In the [selection example](selection.md) one can make the least sufficient degree of row-invariant flag observations
$$
                          \Theta(\ln d/\ln\ln d).
$$
Use one bank for both bounds. With the enlarged bank below all other conclusions there still hold. The observation model allows arbitrary computation between exact invariant polynomial queries on **one** reply. No raw reads. The upper bound only uses counts on the unhalved test bits, and the lower bound allows all physical bits.

A row of corrupted bits may spuriously satisfy **every** conjunction we test. But it can increase the rank of a sum of row outer products by at most one. We use this to pay for the same $\lfloor N^{3/4}\rfloor$ arbitrary additional errors without assuming their independence.

## Bank and the claim to prove

Write $P=9+2c$, $k=da^2/32=\Theta(d/(\ln d)^P)$ as in the [initial trial](selection.md#reading-the-decision-from-any-legal-word), and $\zeta=1/\ln d$. Take
$$
      T=\operatorname{pow2ceil}((\ln d)^{100+20\lceil c\rceil}).
$$
Use $T$ independent **pairs** of signings. Apply [the carrier construction](selection.md#two-carriers-and-a-bank-of-small-perturbations) to all $2T$ signings, with all ordered combinations. Use just the original first $t$ signings for the efficient list decoder and for the labelled-reply lower bound. The new bank size is still polylogarithmic. All estimates involving $\ln(4md)$, $k$, $R$ and $\tau$ retain their orders, and every probability union over the bank still costs at most a log power times the original polynomial in $d$. The carrier bound, mask proof, four-read decision, [invariant lower bound](ledger.md) on the group-supported Gaussian draw and short-support producer therefore apply to this bank. The decoder's offsets use $t$, not $2T$.

Below we use only the identity shift. Suppose there is a legal physical word from each type giving identical invariant counts to degree $4r$ where
$$
                r=\left\lceil 8\ln d/\ln\ln d\right\rceil .
$$
For the witnesses absorb all column signs into their respective unit directions $u,w$, each of peak at most $1/\sqrt k$. Row reversals are harmless. Use $A$ and $B$ for the unsigned templates, ordering rows by their true labels separately in the proof.

A row and direction define a unit coefficient vector $x=A_i\odot u$ or $x=B_j\odot w$. For signing pair $l$, form the two-vector
$$
           X_l(x)=(\langle x,S_{2l-1}\rangle,\langle x,S_{2l}\rangle).
$$
Call $x,y$ weakly correlated if $|\langle x,y\rangle|\le1/2$. Say pair $l$ permits a collision if the matrix with rows $X_l(x),X_l(y)$ has smallest singular value at most $\zeta^{6}$.

On an uncorrupted row the [offer rule](selection.md#reading-the-decision-from-any-legal-word) supplies two clear flags for a carrier and one perturbation using either order of the signing pair. If a second uncorrupted row, from either word, has those **same two clear flags**, the pair permits a collision. Indeed either $(1,\lambda)$ or $(\lambda,1)$ makes each scalar residual at most $10\tau/(\gamma b\min(\sigma,\sigma'))=o(\zeta^6)$ after division by the respective scale. Its norm is at least one. This implication is simultaneous for all honest choices in the gray interval.

## Few persistent collisions

For a fixed pair of directions put an edge on any weakly correlated pair of rows permitting collisions on at least a fraction $\zeta$ of the $T$ signing pairs. Use both the pairs within $A$ and the pairs between $A$ and $B$. With probability tending to one the following assertion holds uniformly over the directions. After removing $O(d\zeta^{P+1})=o(k)$ rows, **no edges remain**.

Here are details for the uniformity, since the witnesses and their supports can depend on every signing. For a fixed pair of coefficient vectors with absolute correlation at most $2/3$, the probability of a collision is $O(\zeta^4)$, also with a smooth majorant. Use the function of the four entries equal to one for smallest singular value at most $\zeta^6$, supported on values at most $4\zeta^6$, taking values in $[0,1]$, with Lipschitz constant $O(\zeta^{-6})$ and third derivatives $O(\zeta^{-18})$. This follows by convolving a piecewise linear cutoff with a smooth probability density on a ball of radius $\zeta^6/2$, since the singular value is 1-Lipschitz. Replacing the signs by normals costs $O(\zeta^{-18}/\sqrt k)$ by Taylor expansion, since each coefficient pair has norm $O(1/\sqrt k)$ and their squared norms sum to a constant.

In the normal case the matrix norm exceeds $1/\zeta$ with probability smaller than any fixed power of $\zeta$. Take an $O(\zeta^7)$-net on the unit circle with $O(\zeta^{-7})$ points. On the remaining event a small singular value requires some net point to have image of length $O(\zeta^6)$. At each fixed point the normal image has covariance with least eigenvalue at least $1/3$. Its bounded density gives probability $O(\zeta^{12})$ there. This proves the asserted upper bound.

Fix a matching of size $H=\lceil d\zeta^{P+1}\rceil$ of either kind. Average the smooth scores over these pairs and all signings with denominator $dT$, writing $F$ for this average. If the fixed matched correlations are at most $2/3$ in magnitude, the mean is $O(\zeta^4 H/d)$. Having all the edges forces $F\ge\zeta H/d$. For two signing arrays the change of $F$ is at most
$$
               C\zeta^{-6}\sqrt{\mathcal D},\qquad
     \mathcal D=\sum_{l,j:S_{lj}\ne S'_{lj}}(u_j^2+w_j^2)/T
$$
by orthogonality on each list and Cauchy–Schwarz. Use $w=u$ for an internal matching. The squared weights sum to $O(1/(Tk))$.

As in [the layout bound](ordering.md#one-bank-for-all-witnesses-and-layouts), unless the event is empty, weighted Hamming distance to $F\ge\zeta H/(2d)$ has expectation $\Omega(\zeta^{12}(\zeta H/d)^2)$ by Jensen. Bounded differences give a probability at most
$$
            \exp(-\Omega(Tk\,\zeta^{4P+32})).
$$
The exponent in magnitude grows faster than $d\ln d$ by the chosen $T$. Sum over the matchings and two nets of mesh $\zeta^{P+10}$ within the capped unit sphere, a total of $\exp(O(d\ln d))$ choices. Moving to the net changes correlations by $o(1)$ and the average by $O(\zeta^{-6}\zeta^{P+10})=o(\zeta H/d)$, by orthogonality. Thus no matching of size $H$ of either kind is possible. Remove the endpoints of a maximal matching of each kind. This proves the assertion.

## Keeping many different rows

We can discard another $o(k)$ rows on the $A$ side to ensure **every** remaining cross pair is weakly correlated. For each distinct first field component $p_x$ among exceptions choose one high-correlation pair $A_p,B_j$. The vectors $A_p\odot B_j$ divided by $\sqrt d$ have pairwise absolute inner products at most $1/L$ by [the character sum](invariant.md#a-small-family-of-shifts-that-cannot-all-be-hidden). For $b_0$ chosen pairs the Gram norm is at most $1+b_0/L$ by row summation. Testing on $u\odot w$ of squared length at most $1/k$ gives
$$
                   b_0/(4d)\le (1+b_0/L)/k .
$$
Hence $b_0=O(d/k)$, accounting for at most $O(L^2 d/k)=o(k)$ exceptional rows. Inside $A$ each row has at most $4d/k$ partners with absolute correlation above $1/2$ by Walsh orthogonality applied to $u^2$.

Discard all rows touched by errors on either word, another $o(k)$. Greedily keep a set $I$ of $\Omega(k)$ remaining $A$ rows pairwise weakly correlated, deleting the high-correlation neighbors after each choice. Retain every remaining $B$ row. Some $r$ signing pairs suffice to rule out a collision on all $r$ choices for every distinct pair within $I$ and every pair from $I$ to retained $B$. Indeed a uniform independent sample with replacement has failure probability at most $2d^2\zeta^r<1$. This is an existence statement for comparing two putative words.

## Why a few bad rows cannot fake the counts

For each $i\in I$ form one Boolean function $f_i$ of a row of flag bits. For each chosen pair of signings, select two clear flags on row $i$ as above. Multiply their clear indicators over the $r$ choices. This has degree at most $2r$. By construction the vector $f=(f_i)_{i\in I}$ equals the corresponding coordinate vector on each selected row of $A$ and is zero on every retained row of $B$.

The invariant counts through degree $4r$ determine the matrix
$$
                           \sum_{\text{rows }x} f(x)f(x)^\top .
$$
On the first word it dominates the identity, hence has rank $|I|$. On the second its rank is at most the number of discarded $B$ rows, which is $o(k)$. This is impossible. It does not matter that the functions were chosen after seeing the two hypothetical explanations. We assumed equality of **all** these counts.

This proves disjointness of the possible count vectors. There are only polynomially many such counts, since $(1+q_{\rm row})^{4r}=d^{O(1)}$ where $q_{\rm row}$ is the polylogarithmic number of designated bits per row. One can query all counts, determine the possible type by free exhaustive computation and return its mask. For instance enumerate tables and bits, guess error sites and signs of set signals, and check feasibility in the compiled linear equations and boxes with the squared-length lower bound. The honest clear and set requirements impose strict linear bounds after signs are chosen. Test strict feasibility, and on the closure test the maximum squared norm at vertices. If this maximum equals the required length, a qualifying point must itself be a vertex by strict convexity. Otherwise a strictly feasible point can be mixed toward a maximizing vertex when the maximum is larger. This is a finite procedure on the exact trial parameters. The brute-force upper bound is solely for the observation model. The charged [list sort](selection.md#reading-the-decision-from-any-legal-word) uses the row lists directly.
