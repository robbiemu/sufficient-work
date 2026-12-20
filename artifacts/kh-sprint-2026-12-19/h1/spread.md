# Sparse row recovery with unrestricted real coefficients

There are sign Hadamards of every sufficiently large order $d=4^b$ for which **every** [triangular recovery certificate](triangular.md) costs
$$
 \Omega(d^{5/4}/\log d)
$$
observations, with arbitrary real witnesses, arbitrary order and either choice of axis. Even the first constant fraction of pivots costs this much. The table may be known to the designer of the certificate. We count the observations used in its support sets.

A second statement concerns the [H1 peak](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) on one all-ones input. Even an adaptive choice of $o(d/\log d)$ full comparison rows for each target leaves an obstruction to bounding the target by linear constraints and a coordinate box. The [Walsh switching test](robust.md#a-separate-obstruction-for-exact-row-by-row-tests) uses actual sign completions with a different tradeoff between the two budgets. Neither result excludes a general selector using all sign and Gram constraints together.

## A sign table with small four-column sums

Write $q=2^b$, $G=\mathbb F_q^2$, $d=q^2$. There are $q+1$ lines through zero, each of size $q$. Assign signs $a_L$ to the lines with $\sum_L a_L=1$. Set $f(0)=1$ and $f(z)=a_L$ at the other points of $L$. Use the symmetric table $A_{x,y}=f(x+y)$.

This uses [Dillon's partial spread construction as described by Kantor](https://pages.uoregon.edu/kantor/PAPERS/Bent%2BspreadsFinal.pdf). Directly, $f=\sum_L a_L1_L$. For the constant character the Fourier sum of $f$ is $q$. For a nonconstant additive character exactly one line is in its kernel. Indeed the sum over all lines of the character sums is $q$ since zero occurs $q+1$ times and each other point occurs once. Each individual sum is zero or $q$. Therefore every Fourier sum of $f$ has magnitude $q$. The additive characters diagonalize $A$ in characteristic two, so $A^2=dI$.

Some choice of the signs gives, for **all distinct** $y_1,y_2,y_3,y_4$,
$$
 \left|\sum_x\prod_{j=1}^4 f(x+y_j)\right|\le C\sqrt d\log^2 d. \tag{1}
$$
First draw independent fair signs, keeping $f(0)=1$. Remove the at most four points where an argument is zero, and every point where two nonzero arguments lie on the same line. For a given pair this forces $x$ onto one affine line parallel to their difference. This costs at most $4+6q$ summands.

The remaining sum $Z$ is a multilinear polynomial in the independent signs. Each term has degree four. Each set of four labels occurs at most $24$ times. In any ordering of those labels, the first two requirements force $x$ onto two affine lines of distinct directions, giving at most one point. Orthogonality of the sign monomials gives $\mathbb E Z^2\le24d$.

For completeness, for any multilinear polynomial $P=\sum_T c_T \prod_{L\in T} a_L$ in fair signs and even $p\ge2$,
$$
 \|P\|_p^2\le\sum_T (p-1)^{|T|}c_T^2 .
$$
Write $P=U+a_L V$ and average first over $a_L$. In the even binomial expansion the coefficient at $V^{2j}$ is bounded by $\binom{p/2}{j}(p-1)^j$, since $\binom p{2j}/\binom{p/2}j$ is the product of $(p-2i-1)/(2i+1)$ for $0\le i<j$. Thus the conditional moment is at most $(U^2+(p-1)V^2)^{p/2}$. The triangle inequality in $L^{p/2}$ and induction give the assertion.

Take $p=2\lceil4\log_2 d\rceil$. The probability of $|Z|>2(p-1)^2\sqrt{24d}$ is at most $2^{-p}$. Summing over at most $d^4$ quadruples costs at most $d^{-4}$. The desired sign total of one is a most probable value, so its probability is at least $1/(q+2)$. For large $d$ some choice has both properties. Adding back the discarded terms proves (1). This is an existence proof for hard inputs.

## What a sparse vector can do

Write $H=A/\sqrt d$ and let $n$ be a sufficiently small constant times $d^{1/4}/\log d$, rounded down. For every vector $z$ supported on at most $n$ coordinates, expansion gives
$$
 \sum_i |(Hz)_i|^4
 \le {3\over d}\|z\|_2^4+
 {C\log^2 d\over d^{3/2}}\|z\|_1^4
 \le {4\over d}\|z\|_2^4 . \tag{2}
$$
Terms with just two odd multiplicities vanish by orthogonality. The even terms give $(3\|z\|_2^4-2\sum_j z_j^4)/d$, and the remaining terms use (1). Consequently a nonzero such vector has at least $d/4$ nonzero transform entries by Cauchy–Schwarz. More quantitatively any set $R$ of rows captures at most a $2\sqrt{|R|/d}$ fraction of its transform energy.

In a triangular certificate, pivot $i$ requires a vector $z$ supported on that row's observations, with transform zero after $i$ and nonzero at $i$ in the chosen order. Every pivot $i<d/4$ therefore costs more than $n$ observations in its own row. Sum them to obtain the claim. Symmetry gives the column version. More generally if the energy after $i\le d/16$ must be strictly less than half of the total for each nonzero pivot witness, the same asymptotic lower bound holds. This uses neither a coefficient height restriction nor a particular structure for the observed sets.

## A test using one target at a time

Suppose that the proposed mask $s$ passes on $A$, with $\|Hs\|_\infty\le\lambda=\sqrt{2\ln(4d)}$. Choose a row to test. Even with the entire transcript available to make the choices, let $R$ consist of at most $d/(4\lambda^2)$ other rows, and prescribe the true entries on a set $S$ of at most $n$ coordinates in the target. For all sufficiently large $d$ there exists $w\in[-1,1]^d$ with
$$
 H_R w=0,\qquad w_j=A_{\mathrm{target},j}\ \ (j\in S),
 \qquad \langle s,w\rangle=2\lambda\sqrt d . \tag{3}
$$
Thus no per-target box test using that many comparison rows suffices without more than $n$ probes on every target. One can even realize each $w_j$ as the first coordinate of a unit vector and the known row signs along that axis. This realizes the target's norm and all its cross inner products with the panel using Gram inner products of vectors. It imposes no joint constraints with remaining rows or column Gram identities.

To see (3), let $U$ be the span of the panel rows. For every set $T$ of at most $n$ coordinates and every $u\in U$,
$$
 \|u_T\|_2\le \sqrt 2(|R|/d)^{1/4}\|u\|_2
$$
by the operator estimate following (2), transposed. Also $\|\operatorname{proj}_U s\|_2\le\lambda\sqrt{|R|}\le\sqrt d/2$. Thus each $y=u+c s$ has $\|u\|_2^2+d c^2\le 2\|y\|_2^2$ by expansion. In particular
$$
 \|y_T\|_2 \le \delta\|y\|_2,\qquad
 \delta=2(|R|/d)^{1/4}+\sqrt{2n/d}=o(1).
$$
Using the $n$ largest entries in absolute value as $T$, each remaining entry has magnitude at most $\delta\|y\|_2/\sqrt n$. Their squared sum gives $\|y\|_1\ge (1-\delta^2)\sqrt n\,\|y\|_2/\delta$. It follows for every $y$ that
$$
 \left|2c\lambda\sqrt d-\sum_{j\in S} y_j A_{\mathrm{target},j}\right|
 \le (2\sqrt2\lambda+\delta\sqrt n)\|y\|_2
 \le \|y_{S^c}\|_1
$$
for large $d$. These inequalities exactly test membership of the desired right side in the linear image of the remaining coordinate box. Indeed any separating linear functional on the constraint values would be some linear combination of panel equations and the last equation, yielding a strict reverse inequality. This proves (3).

## Small check and boundary

Run `python3 -B spread_check.py` here. It checks the field construction, coincidence and multiplicity counts, and the fourth-power expansion with repeated indices. With one column translated to zero, 455 triples at order 16 and 500 sampled triples at order 64 have maximum absolute correlation 16 and 32 respectively. The script also contrasts Walsh. Let $z$ indicate a subgroup of size $8$. Its Walsh transform is supported on $d/8$ rows, below $d/4$. Four distinct characters adding to zero give a full correlation $d$ there. Thus (2) cannot be inferred from orthogonality alone. The examples test the identities without asserting the asymptotic constants at these orders.
