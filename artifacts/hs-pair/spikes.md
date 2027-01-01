# Removing large weights by working inside a known kernel

Assume the [indicator premise](mean.md#necessary-for-dense-weights) in the deterministic scalar-probe model. For sufficiently large dyadic $n$, consider the same fixed number $m$ of arbitrary raw order-$n$ sign Hadamards on full support and any known nonnegative weights of joint mean $\mu>0$. Fix $C\ge1$ and $0<\eta<1$. Let $H$ be the tests with weights above $C\mu$. For
$$
                       |H|\le c(C,\eta)n/\ln(2n)
$$
with a sufficiently small positive constant there is a sign with $Q(z)\le(1+\eta)\mu n$ and exact product reports at cost
$$
                       \widetilde O(n)+n|H|
$$
probes. The second term is **only** to read the heavy rows. If these rows or their weighted quadratic form are already known, omit it. In particular the indicator premise gives near-linear probes for arbitrary polylogarithmically many spikes above a background bounded by $C\mu$. The intermediate case of $\sqrt n$ unknown heavy rows still costs too much by this proof.

Split the energy $Q$ of that note into $Q_c+Q_H$ on the remaining and heavy tests respectively, with means $\mu_c,\mu_H$ adding to $\mu$. The matrix of $Q_c$ has norm at most $C\mu$. The heavy form is positive semidefinite with constant diagonal $\mu_H$. We annihilate the heavy rows up to the last rounding.

## A support with room for corrections

Fix $0<p<1/8$ and suppose $N\ge L n$ sites are live for a fixed $L>0$. Let $W$ be the span of the heavy rows restricted to these sites. This is the range of the live principal submatrix of the heavy form, since every heavy weight is positive. For any known subspace of dimension $h\le c n/\ln(2n)$ with $c$ small depending on $L,p$, there is a subset $J$ of at least $pN/4$ live sites such that
$$
                     \|w_J\|_1\le 2p\|w\|_1\quad(w\in W).              \tag{1}
$$
Hence **any signs on any subset** $S$ of $J$ extend to a vector supported on live sites orthogonal to $W$, with absolute values at most $3p$ outside $S$. Indeed $|\langle s,w_S\rangle|\le 2p\|w_{S^c}\|_1/(1-2p)$ for all $w$, so the required correction lies in the image of the complementary box by convex separation. Complements are within the live sites. Free search finds a support by testing finitely many orthants in (1), and then finds an extension by linear inequalities.

Here is a proof of (1). It is immediate at $h=0$. Otherwise represent $W$ by rows $a_j^\top$ of a full column rank $N$ by $h$ matrix. We may change basis so the rows have the form $b_j^\top=\ell_j u_j^\top$, with $\ell_j\ge0$, unit $u_j$ on nonzero rows and
$$
                         \sum_j \ell_j u_j u_j^\top=I_h .
$$
Indeed maximize $|\det T|\exp(-\sum_j\|T a_j\|)$ over real $h$ by $h$ matrices. The sum of norms is a norm, so a maximizer exists and is invertible. Set $b_j=Ta_j$. Differentiating in arbitrary left multiplicative directions gives the identity, ignoring zero rows. In particular $\sum\ell_j=h$.

Keep just the sites with $\ell_j\le \xi=p^2/(512\ln(2n))$. At least $3N/4$ remain by the rank assumption. Select each remaining site independently with probability $p$. For $\mathcal X=\{x:\sum_j|b_j^\top x|\le1\}$, the expected supremum over $\mathcal X$ of
$$
                 \sum_{j\ {\rm kept}}(\delta_j-p)|b_j^\top x|
$$
is at most twice the expected supremum of $\sum_{j\ {\rm kept}}\epsilon_j b_j^\top x$ for independent fair signs $\epsilon_j$. Subtract an independent copy in place of the mean by convexity. Insert independent signs on the symmetric differences, split the two suprema and remove the contractions $\delta_j|\cdot|$ one at a time. Indeed averaging the two maxima for one sign amounts to maximizing over $x,x'$ with the difference of the contracted values added to the two background terms. That difference is at most $|b_j^\top (x-x')|$ and interchanging $x,x'$ gives exactly the uncontracted maximum.

For $Y=\sum_{j\ {\rm kept}}\epsilon_j b_j$, the basis identity gives $|x^\top Y|\le\max_{i:\ell_i>0}|u_i^\top Y|$ on $\mathcal X$. Each such sum has variance at most $\xi$ by the same identity. The exponential sign bound and optimization give expected maximum at most $\sqrt{2\xi\ln(2n)}$. Thus the original expectation is at most $p/8$. The supremum is nonnegative. With positive probability it is at most $p$ and at least $pN/4$ sites are selected, by Markov and concentration of the count for large $n$. This proves (1).

## The walk and the final rounding

Choose $\gamma=(\eta/(100C))^2$, $L=\gamma$, then $p$ so small that for a fixed dyadic $pL/8\le a\le pL/4$ one has $\tau=3p/\sqrt a\le\eta/(100C)$. For example $p\le\gamma^2/72$ and $c\le Lp^2/2048$ suffice. At large dyadic orders $an$ is integral. Set
$$
          \beta=\mu_c+\eta\mu/2,\qquad P(x)=\beta\|x\|^2-Q_c(x).
$$
Start at zero. While $N\ge Ln$ sites have $|x_j|\le1-\gamma$, these are the live sites. Take $S$ of size $an$ as above. Apply [the dense result](mean.md#necessary-for-dense-weights) on $S$ to the core weights padded by adding $\mu$ to every test, then divided by $(C+1)\mu$. The joint mean is at least $1/(C+1)$. With tolerance $\eta/32$, subtracting the uniform part gives a signed indicator $s$ with
$$
                   Q_c(s)\le(\mu_c+\eta\mu/16)an.
$$
Extend it to $u$ annihilating the heavy rows, with $\|u-s\|\le\tau\sqrt{an}$. Then $\|u\|^2\ge an$, $\|u\|_\infty\le1$ and
$$
 Q_c(u)\le Q_c(s)+C\mu(2+\tau)\tau an\le(\mu_c+\eta\mu/4)an .
$$
Of $x\pm\gamma u$ the average potential increases by at least $\gamma^2\eta\mu an/4$. Both choices respect the cube. We can choose one gaining at least half this much using only bounded products. Indeed compute $P$ for each trial rounded coordinatewise to within $\rho=\gamma^2\eta a/(1000 C)$ on a fixed dyadic grid. Its error is at most $3C\mu(2+\rho)\rho n$ since $\|\beta I-K_c\|\le3C\mu$ for the matrix $K_c$ of $Q_c$. Pick the larger estimate and keep the **unrounded** trial. Exact products of the grid vectors follow by scaling and binary expansion from the row-sum consequence of the premise. All parameters are fixed independently of the weight magnitudes and $n$. The number of steps is bounded by a constant since $P\le\beta n$.

At exit $Q_H(x)=0$, $P(x)\ge0$ and $\sum(1-x_j^2)\le(2\gamma+L)n$. Choose a sign $z$ minimizing the known quantity
$$
                   Q_H(z)+\mu\|z-x\|^2 .
$$
Independent rounding with mean $x$ gives expectation at most $2\mu(2\gamma+L)n$ by the diagonal and the kernel condition. Consequently
$$
     Q(z)\le\beta n+2C\mu n\sqrt{6\gamma}+6\gamma\mu n
                         \le(1+\eta)\mu n .
$$
The final sign products are available at the same probe scale. All enumeration and real arithmetic are free here. This proof isolates the expense of obtaining enough information about the heavy rows to enforce (1), compute the correction and round in their joint metric.
