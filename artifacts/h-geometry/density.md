# How much nonuniformity suffices for the adaptive lower bound?

Use [the scalar-access HS model](half.md) and let $d$ run through powers of two. Fix any $0<\gamma<1/2$. The $\Omega_\gamma(d(\log d)^{3/2})$ deterministic mask-only lower bound holds with one vector in each of these cases.

1. The indicator of **any prescribed support** of size $d^\gamma\le s\le d-d^{1/2+\gamma}$.
2. The positive two-level vector $\mathbf 1+d^{-1/2+\gamma}1_S$ for **any prescribed half** $S$.

The first result extends the [half-support argument](half.md) to polynomially sparse vectors and to vectors with a vanishing proportion of zeros. The second makes the coordinate perturbation tend to zero. Neither includes the all-ones vector. Write $\lambda=\sqrt{2\ln(4d)}$ and use base-two logarithms elsewhere. Only the mask is requested. Computation between scalar sign probes is free and setup probes count.

## An exact product on selected output slices

Let $T,W$ be large powers of two with $W\ge T^3$. Take $T$ independent public first-digit matrices $P_j$ of width $W$ in the following sense. They can be different, with arbitrary prescribed active counts $T\le a_j\le W-T$, and we will choose a permutation of the output rows separately for each. Use the [spreading lemma](spread.md) with $p=T$, $q=W/T$ and $\delta=10^{-6}$ to choose each matrix and its support. Write $\beta>0$ for the constant there.

As in [the half construction](half.md#enough-good-copies-at-once), use independent private order-$T$ stages $A_w$ after the public digit, so the matrix is
$$
 C[(w,i),(v,j)]=A_w[i,j]P_j[\pi_j(w),v].
$$
This is a sign Hadamard by orthogonality of the two stages. For a signing of the union of the supports let $u_w(j)$ be the integer output at $\pi_j(w)$ of the corresponding first-digit product. The output slice $w$ is $A_w u_w$.

Consider the task of returning signs and giving the exact product on **any chosen set** of at least $W/2$ of these slices. Require the slice indices too. We show that some fixed public permutations force $\Omega(WT(\log T)^{3/2})$ deterministic probes even for this weaker output.

Use the [signed tests](signed-lower.md#the-tests-for-a-fixed-pair-of-inputs) with $r,k,n,h,M$ as there and decrease the alphabet rate $\rho$ if necessary so that $2\rho<\beta/10000$. The proof of the alphabet and [the rectangle bound](signed-lower.md#counting-inside-a-rectangle) works unchanged for any such fixed positive rate. For each fixed baseline of the $W$ private pairs and any fixed signing, call a coordinate of $u_w$ heavy if its output value occurs more than $WT^{-\beta}$ times among the $W$ outputs on its own line $j$. There are at most $\delta WT$ heavy positions, regardless of the permutations. Fewer than $W/16$ slices have more than $T/5000$ heavy positions, since $5000\delta<1/16$.

Choose the $\pi_j$ independently uniformly. Reveal any fixed list of $W/8$ slice indices in increasing order. Conditional on all previously revealed images, the next $u_w$ has independent coordinates. The probability of any particular **nonheavy** value at one coordinate is at most $2T^{-\beta}$. Each of at most $r K^{2M}$ tests at this slice has at least $T/2500$ pivot coordinates. If the slice has at most $T/5000$ heavy positions and the test vanishes, at least $T/5000$ of its pivots have nonheavy values. Union over subsets of the pivots. For each such subset, fix the other coordinates. Linear independence of the selected columns permits at most one assignment of the subset. Hence the joint event of few heavy positions and some failed test has conditional probability at most
$$
 r K^{2M} 2^T (2T^{-\beta})^{T/5000}
 \le 2^{-c_1 T\log T}
$$
for large $T$, since $h\le\log T$ and $K\le2^{\rho n h}$. We did not condition the product distribution on the number of heavy positions.

If at least $W/4$ slices fail, a list as above exists with this joint event on every member. Even after a union over all signings and all lists, the probability is at most
$$
 2^{WT+W}2^{-c_1 WT\log T/8}=o(1).
$$
Average over all private baselines and fix public permutations for which at least half of the baselines have fewer than $W/4$ failed slices for **every** signing.

At a protocol leaf both the signing and the reported set of slices are fixed. At least $W/4$ reported slices must be good on each of these baselines. For any fixed choice of that many good reported slices, project both sides of the transcript rectangle onto each such slice. Every pair in each projected rectangle has the stated product there, by lifting the two inputs separately. Their good fractions multiply as upper bounds measured against unrestricted independent baselines. The [rectangle estimate](signed-lower.md#counting-inside-a-rectangle) and a union over at most $2^W$ choices bound the measure at one leaf by $2^W2^{-\Omega(WT(\log T)^{3/2})}$. Two bits simulate one physical probe, so covering half the baselines proves the task bound.

## Making the support have exactly the prescribed size

Let $d_0$ be the largest power of two at most $\min(s,d-s)$. Take $T$ the largest power of two at most $(d_0/(\lambda\sqrt s))^{1/6}$. For $s\le d/2$ the ratio inside the power is at least $\sqrt{s}/(2\lambda)$, and for larger $s$ it is at least $d^\gamma/(2\lambda)$. Thus $\log T=\Theta_\gamma(\log d)$. Set
$$
 B=d_0/T^4,\qquad W=d/(BT).
$$
Here $B$ is an integer power of two for large $d$ since $d_0\ge T^6\lambda\sqrt s$, and $W\ge T^3$.

Take $B$ independent blocks of the preceding width $WT$ and mix the outputs by $W_B$. Give every one of the $BT$ public first-digit lines either $\lfloor s/(BT)\rfloor$ or $\lceil s/(BT)\rceil$ active positions so their sum is $s$. This fits since both $s$ and $d-s$ are at least $d_0=BT^4$. In particular each line has at least $T$ active and at least $T$ inactive entries. The preceding argument can fix different first digits for different blocks and gives the same uniform order of lower bound for each. A public column permutation realizes the target support.

Apply the [remaining-depth adversary](amplification.md#the-direct-sum) independently in the $B$ blocks for the task allowing half of the output slices. At the end fix the returned mask. For one row within one slice, each block where the integer response varies has range at least two by parity. The physical row with outer Walsh index zero bounds the sum of these ranges by $2\lambda\sqrt{s}$. The surviving choices in the different blocks are independent, so the sum of the ranges is attained. Over all $WT$ rows there are at most $WT\lambda\sqrt{s}$ pairs of a block and a slice with **any** varying entry. A block still at positive depth must have more than $W/2$ varying slices, or the fixed ones and the selected signs would solve the weaker problem. Thus at most $2T\lambda\sqrt{s}$ blocks can be at positive depth. This is at most $B/2$ for large $d$ since
$$
 B=d_0/T^4\ge T^2\lambda\sqrt{s}.
$$
Charging the remaining blocks gives $\Omega(BWT(\log T)^{3/2})$, as required. Counting unresolved **slices** is essential to keep the full factor $W$ on sparse inputs.

## A positive vector approaching flat

Write $\epsilon=d^{-1/2+\gamma}$. Set $t=2^{\lfloor c\log d\rfloor}$ for $0<c<\min(\gamma/2,1/2-\gamma)$, and $B=d/t$. In each of $B$ independent order-$t$ blocks use a fixed half $S_0$ and the vector $\mathbf1+\epsilon 1_{S_0}$. As before mix the block outputs by an outer Walsh stage. A public column permutation gives any designated global half.

For a fixed sign choice a raw row response is $z+\epsilon z'$ where $z,z'$ are integers, $z$ is the full signed sum and $z'$ the signed sum on $S_0$. Two possible values with different $z$ differ by at least $2-t\epsilon$ by parity and the size of the half. With equal $z$ and distinct $z'$ they differ by at least $2\epsilon$. Since $t\epsilon=o(1)$, each value determines its exact half sum, and different values are separated by at least $2\epsilon$ for large $d$. Therefore a task giving these exact responses and the signs is at least as hard as the [half-support signed task](half.md#padding-the-support-and-returning-only-a-mask). For order $t$ one may take the construction there at the largest fitting width $2T^4$ and enlarge by a bounded power-of-two factor using independent copies and a final Walsh digit. Equivalently, in the density proof above use $W\ge T^3$ with $WT=t$ and $a_j=W/2$, taking $T$ the largest power of two at most $t^{1/4}$. This gives the bound even for the partial-output task.

The norm of the full vector is at most $2\sqrt d$. Summing the ranges as above at the $t$ inner rows leaves at most $2t\lambda\sqrt d/\epsilon$ blocks at positive depth. This is at most $B/2$ for large $d$ since $4t^2\lambda\le d^\gamma$. This proves the second claim. The perturbation is larger than the uniform error one could ignore using a constant improvement inside the peak logarithm.

For comparison, in a known split into $a$ inner rows and $b$ outer blocks with $ab=d$, if $a=b$ the [representative template](blocks.md) gives exact flatness for the all-ones input in $d$ probes, even with different outer Hadamards for each inner output. An input with all entries equal allows a row-copy signing for a single exact inner product. The lower bounds above use the variation in the input and make no inference for unrestricted flat signing.
