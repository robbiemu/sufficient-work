# One quadratic comparison can be forced on an actual initial bank

The [single flat input](changing.md) admits common answers even to many sparse polynomial comparisons. Changing just the **bank** yields a different conclusion.

At every sufficiently large dyadic width $d$ there is a bank of $m=O(\ln\ln d)$ flat vectors, and two supplied sign Hadamards differing only by a permutation of the rows, with these properties on a common promised initial trial.

1. One comparison of a sum of products of two physical bits, including complements, distinguishes the tables on **every** legal reply, allowing $\lfloor N^{3/4}\rfloor$ extra bit errors. Each bit participates in at most one product. The comparison takes $\widetilde O(md)$ work given the flags. The procedure uses just the test halvings.
2. Even $N^\alpha$ adaptive comparisons of arbitrary real affine forms of the same word admit a common path, for every fixed $0<\alpha<1/8$. This second claim uses the stated error allowance. Even with none, a single affine comparison cannot separate this pair for the constructed bank.
3. All valid HS masks are identical as sets on the two tables. In fact a sharp shared mask for this family can be obtained with no table reads and $\widetilde O(md)$ arithmetic using the [Walsh selector](../../records/73193263-8646-4757-b4e3-57aab9e79b51.md).

The forced statistic is an **output-output** correlation. It uses no signs of hidden coordinates and no distributional convention on returned flags. The construction is existential in the bank. Uniform random signs in the specified pairs succeed with high probability. We give no efficient deterministic search for that bank. The result does not encode the general two-private-packet identification test or give a lower bound on HS.

## The flat bank really reaches this call

Use the [packet construction](marginals.md#the-physical-request) with a power of two $m$ at most polylogarithmic in $d$, $M=2md$, $h'=2m$ repetitions, $s_0=M\mu\delta/(16\ell)$ and
$$
 a^2=s_0/(M W_N),\qquad W_N=(100\ln(4N))^c,\qquad
 b=\sqrt d\,\beta\sim e^{-4}.
$$
Take inputs $\sigma_l/\sqrt d$ with sign words $\sigma_l$. On the [initial grid](../hs-cube/lift.md#implementing-the-request-in-the-walk) every weight $1/(2md)$ is exact since $2md$ is dyadic and divides $d^{24}$ eventually. The offsets are zero, and the multipliers are $\beta\sigma_l$ for the same positive rounded $\beta$ on every label. Each bank block contributes $\beta^2 I/m$ to the Gram by column orthogonality. Both screens keep every site, the score vanishes, and the residual is $fI$. For the normalized supplied table $H$ the [test register](../hs-cube/equations.md#data-for-a-trial) consists of the $m$ blocks
$$
                            bH\operatorname{diag}(\sigma_l)v
$$
and zeros. All other measurement registers are public functions of the packet, residual and free variables, with small internal signals cleared.

Use the bin containing $2\mu$, so $|f|\le 5/8$. The sign draw of amplitude $\sqrt{s_0/M}$ on input coordinates, with the free register zero, supplies the full promised length. The probability of test overflow is at most $2md\exp(-M/(2s_0))=o(1)$. In fact this bin is promised for every table and every such bank. On a returned word the [length bound](../hs-flags/clipping.md#how-large-a-subtotal-suffices) gives
$$
             \|v\|^2\ge s_0/(32 h' W_N)=c_0 d a^2,\qquad
             \|v\|_\infty\le1
$$
with $c_0=1/32$ at large $d$ for fixed parameters. Indeed before replacing the loss by its upper bound, $Ps_0/W_N\le24Ph'\|v\|^2+36M+1$ and $P\ge1024W_*M/s_0$ with $W_N\le W_*$. Here $a^{-2}$ grows as a fixed log power. In the stated [motion schedule](../hs-transcripts/motion.md#paying-for-a-list) and the packet choice of $\delta$, $\mu=\Theta((\ln d)^{-3})$, so $a^2=\Theta((\ln d)^{-(9+2c)})$ for fixed $c$. The threshold $\tau=R^{-6}$ satisfies $\tau=o(a)$.

## Two layouts and the observable comparison

Label Walsh rows and columns by binary vectors. Put $e=(1,0,\ldots,0)$ and $\chi_e(j)=(-1)^{e\cdot j}$. Take the first layout to be normalized Walsh. In the second leave rows $(0,y)$ unchanged and replace row $(1,y)$ by $(1,Ly)$, where both $L$ and $I+L$ are invertible binary maps on the remaining bits. For example take multiplication by a field element different from zero and one.

Use $m=2t$ flat inputs in pairs,
$$
                 S_l,\quad \chi_e\odot S_l,\qquad 1\le l\le t ,
$$
before normalization, with independent uniform entries in the $S_l$ for the existence proof. Compare row $(0,y)$ of the first output in a pair with row $(1,y)$ of the second. Under Walsh they are exactly equal. Under the permuted layout the raw rows acting on $\operatorname{diag}(S_l)v$ are
$$
                  A_{yj}=\chi_{(0,y)}(j),\qquad
                  B_{yj}=\chi_{(0,Ly)}(j).
$$
For each pair and $y$, take a designated flag $X_{ly,j+1}$ at halving depth $j+1$ of the first signal, and $Z_{ly,j}$ at depth $j$ of the second. Use the sum
$$
                 C=\sum_{l,y,j} X_{ly,j+1}(1-Z_{ly,j}).             \tag{1}
$$
Take all depths $j\ge0$ with both copies present on the chains. Use separate physical positions for every summand. In the first layout an honest set in the deeper copy requires the common magnitude to exceed $2^{j+1}\tau$, forcing an honest set at the shallower copy. Thus $C\le\lfloor N^{3/4}\rfloor$. Equal depths would not work, because two honest bits in the gray band may disagree.

In the second layout put $\sigma=\|v\|/\sqrt d$, $u=v/\|v\|$. Thus $\sigma\ge\sqrt{c_0}a$, and $\|u\|_\infty\le1/\sqrt{k}$ for $k=c_0 da^2$. We prove below that for $t$ a power of two sufficiently large compared to $\ln(ed/k)$, with positive probability the chosen signs have the following property for **every** such unit $u$. A constant fraction of all $(l,y)$ obey
$$
       |(A\operatorname{diag}(S_l)u)_y|>1,\qquad
       |(B\operatorname{diag}(S_l)u)_y|<1/256.                       \tag{2}
$$
This takes $t=O(\ln\ln d)$ since the schedule gives $\ln(ed/k)=O(\ln\ln d)$ uniformly for such $t$.

The two unhalved test values are $b\sigma$ times these responses. Take $j$ with $2^j\tau\in[b\sigma/32,b\sigma/16]$. This depth and the next exist by the threshold and the scaling of the internal circuits. Each pair in (2) forces a contribution at that level unless one of its bits is corrupted. Thus $C\ge\Omega(td)-\lfloor N^{3/4}\rfloor>\lfloor N^{3/4}\rfloor$ eventually, since $N=\widetilde O(d)$. The decoder compares (1) with the error budget. It need not know $v$ or choose the level.

## Why the common modulation works uniformly

Use the [smooth function and predictable ordering](tuple.md#a-uniform-test-against-many-random-signings) with $t$ independent signings here, each applied to **both** members of a tested pair. Use the average
$$
        F_S(u)=\frac2{td}\sum_{l,y}g\left((A\operatorname{diag}(S_l)u)_y,
                                          (B\operatorname{diag}(S_l)u)_y\right).
$$
As in that proof consider the event of probability $P$ that some allowed $u$ has $F_S(u)\le\mu_0/4$. On the event choose one such $u$, then a rounded unit $w$ of peak $O(1/\sqrt k)$ with $F_S(w)\le\mu_0/3$. The Lipschitz bound now has constant at most $2\operatorname{Lip}(g)$ since both rectangular matrices have norm $\sqrt d$. The [prefix prediction bound](tuple.md#weighted-cost-of-predicting-signs) is unchanged. The [coupling](tuple.md#a-coupling-and-a-normal-comparison) uses one fresh sign for both entries. Orthogonality of the full Walsh table bounds the squared change for each of the two lists separately. Thus the difference in expected test averages under the failure law is again at most
$$
            C_1\left(\frac{\ln(ed/k)}{t}+
                           \frac{\ln(1/P)}{tk}\right)^{1/4}.
$$

It remains to obtain the normal mean on the fresh signs. For a fixed $l,y$ the two-dimensional increments in the disclosure order have predictable covariance
$$
       w_j^2
       \begin{pmatrix}1&A_{yj}B_{yj}\\A_{yj}B_{yj}&1\end{pmatrix}
$$
at the step with current index $j$. The sum has diagonal one and off-diagonal $\rho_y=\sum_j w_j^2 A_{yj}B_{yj}$. Although the coefficients are random, pathwise
$$
              \sum_y\rho_y^2\le d\sum_j w_j^4=O(d/k).
$$
Indeed $A_{yj}B_{yj}=\chi_{(0,(I+L)y)}(j)$ are distinct Walsh rows.

Here is a stopping argument to handle this random covariance. Put $\eta=k^{-1/4}$. Start the comparison with remaining covariance $(1+\eta)I_2$. Stop just **before** an increment would leave a matrix that is not positive semidefinite. For each accepted increment add the fresh signed vector and subtract its covariance from the remainder. At every step track the expectation of $g$ at the current sum plus a centered normal vector with the remaining covariance. The decision to accept precedes the sign. The normal replacement argument of the tuple proof applies also to singular covariance matrices, by averaging the derivatives of $g$ itself. Thus the total expected change in the tracked value is $O(\sum_j |w_j|^3)=O(k^{-1/2})$ using the pathwise bound on this sum.

On any path with $|\rho_y|\le\eta$, every partial covariance fits since the increments are positive semidefinite. There is no stop, and the added normal at the end has expected squared length $2\eta$. Removing it changes the value by $O(\sqrt\eta)$ by Lipschitz continuity. On all other paths just bound the difference by one. Averaged over $y$ these paths cost $O(1/(k\eta^2))$ even under the failure conditioning. The initial normal mean tends to $\mu_0$. Thus the expected fresh average is $\mu_0+o(1)$. As in the tuple proof, this implies $P\le\exp(-c_1tk)$ at $t\ge C_2\ln(ed/k)$ with suitable constants. In particular one bank works simultaneously on every possible witness.

## What a degree-one test misses

For the two layouts take $v=a\varepsilon$ with uniform independent signs and free register zero. The packet supplies the required returned length. Condition on all tests fitting. The event has positive probability by the same sign tail bound, and is identical for the two tables because one permutes the rows. Multiplying the input signs by any Walsh character only shifts the outputs within each block in the first layout. Hence the conditioning is invariant under these changes, and each output magnitude has the same conditional distribution at all row indices in its block. Use the common rule setting bits at magnitude at least $2\tau$ on every copy and halving, clearing the tiny internals. Every bit has the same expectation on both tables under these two legal laws. No affine comparison can force opposite answers.

For clarity the expectation argument alone treats binary thresholds with either fixed tie convention. Even three-way comparisons cannot distinguish the pair here. Disjoint sign sets with equal means would require one table to give an exact tie on all its legal words and the other to omit ties. On the tying table each variable test bit can be made gray independently in the sense that two legal words can differ in just that bit. Start with $v_0=2a\varepsilon$ having every test below $1/8$ in magnitude by the same tail bound. For a depth with $r=2^j\tau<1$ we have $r\le1/2$. Move along the corresponding normalized signed row to make that test $3r/2$. This costs at most $7/(8b)$ in Euclidean distance, so every test stays in the box. Input and residual peaks change by $O(d^{-1/2})$, and length still suffices. Toggling just that bit forces its affine coefficient to vanish. Deeper bits are clear. Taking $v_0$ on both layouts gives identical public bits, clears the tiny internals and gives a common tie.

With the extra error budget, replace the sign draw by the [formal Gaussian experiment](marginals.md#a-common-transcript-of-counts) with variance $2a^2$ per coordinate. This works for **all** tables on this bank. The input, residual and length estimates still hold and the union bound for test overflow gains only the factor $m$. The public dependencies stay polylogarithmic. In each of the $m$ test blocks the row normals are independent by orthogonality, and each is used only polylogarithmically many times. Between blocks use $\operatorname{Var}(\sum_{i=0}^m X_i)\le(m+1)\sum_i\operatorname{Var}(X_i)$. This verifies the common means, covariance and feasibility hypotheses of [the integer proof](counts.md#a-reference-experiment). Use [joint compression](joint.md#matching-a-whole-path) at $\zeta=1/4$ directly with that proof. This gives the common path for real affine comparisons.

Thus degree two is minimal for a single forced distinction in this example. With these errors it also separates two adaptive models, even though the degree-two query has disjoint pairs. The [single-input obstruction](changing.md) uses a product reference for the output symbols. Across the linked bank different test entries can be exact duplicates. An independent product reference on those entries would fail even locally.
