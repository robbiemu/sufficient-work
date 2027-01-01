# More than linear probes on Walsh for one flat input

Let $n=2^m$ and $W_{s,x}=\chi_s(x)=(-1)^{s\cdot x}$ on $G=\mathbb F_2^m$.
The input is $\mathbf1/\sqrt n$. In raw sign units the
[HS requirement](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
on an output word $z\in\{\pm1\}^n$ is
$$
                \|Az\|_\infty\le T,\qquad T=\sqrt{2n\ln(4n)}.
$$
A certificate at $W$ specifies some of its entries and a single word that
passes on **every** allowed table agreeing with those entries. A
deterministic adaptive strategy run on $W$ gives such a certificate.
Allow free search and full knowledge of the intended transcript.

**Even if the alternatives are just column permutations of $W$, every
certificate uses at least**
$$
                 n\left(\tfrac12\log_2\log_2 n-O(1)\right)
$$
**distinct scalar probes.** The argument extends the
[pair test](paircost.md) to directed cycles and uses an elementary density
increment. It needs no transformed outputs from the strategy.
This still allows near-linear cost. At the end we describe a decision
list question equivalent to improving the bound to $\Omega(n\log n)$
against these permutations.

## Disjoint cycles give independent choices

At column $x$ let $Q_x$ be the observed row labels, let $r_x$ be their
binary linear rank, and put
$$
                F_x=\{y:q\cdot(y+x)=0\ \text{for all }q\in Q_x\}.
$$
This is a flat of codimension $r_x$ through $x$. Draw an arc $x\to y$
if $y\in F_x$ and $z_y=-z_x$. The first condition allows column $x$
to take the Walsh column labelled $y$.

On a directed cycle $C$ make all these replacements simultaneously.
In row $s$, the contribution $b_C(s)=\sum_{x\in C}z_x\chi_s(x)$
is now $-b_C(s)$ by reindexing. For disjoint cycles we may choose
independently which cycles to use. In each fixed row, the two extreme
possible sums differ by $2\sum_C|b_C(s)|$, so $\sum_C|b_C(s)|\le T$.
Orthogonality gives $\mathbb E_s b_C(s)^2=|C|$, while
$|b_C(s)|\le |C|$. Thus $\mathbb E_s|b_C(s)|\ge1$ and **there are at
most $T$ disjoint directed cycles**.

Fix $0\le k\le m$ and retain the sites of rank at most $k$. Put
$p_k=\sum_{j=0}^k\binom mj$. The adjacency matrix over $\mathbb F_2$
has rank at most $2p_k$, including after any further vertex deletions.
Indeed write $z_y=(-1)^{e_y}$. Its row at $x$ is the evaluation in $y$
of
$$
                  (e_x+e_y)\prod_{q\in B_x}(1+q\cdot(y+x))
$$
where $B_x$ is a basis of the span of $Q_x$. Expand in squarefree
monomials of degree at most $k$ and those monomials times $e_y$.
A shortest directed cycle has no other arcs among its vertices,
since a chord would close a shorter cycle. Its principal submatrix
is a permutation matrix. Consequently repeatedly deleting a shortest
cycle leaves an acyclic set $D$ after deleting at most $2p_k T$ sites.

## A dense acyclic set gives a density increment

For any flat $P$ of codimension $a$, the normalized mean of $z$ on $P$
has magnitude at most $2^a T/n$. Indeed the indicator of $P$ is the
average of $2^a$ signed characters, and $z$ passes on $W$ itself.

Choose an integer $L\ge1$ with $k+L\le m$ and put
$\beta=2^{k+L}T/(2n)$. We claim
$$
       \frac{|D|}{n}\le
             \frac12+\beta+\frac12(1-2^{-k})^L.                       \tag{1}
$$
Start on $G$. On any current affine space $S$ of codimension less than
$L$ write $\rho=|D\cap S|/|S|$. If $\rho>1/2+\beta$, the acyclic graph
on $D\cap S$ has a sink $x$. On the nonempty flat $P=S\cap F_x$,
of relative codimension $j\le k$, every member of $D$ has sign $z_x$.
The mean estimate therefore bounds the density of $D$ on $P$ by
$1/2+\beta$. This forces $j\ge1$, already a contradiction for $k=0$.

Let $u=\rho-1/2-\beta>0$. In affine coordinates on $S$, the density on
$P$ minus $\rho$ is a sum of $2^j-1$ signed, normalized, nonconstant
Fourier coefficients of $1_{D\cap S}$. This follows by the same indicator
expansion within $S$. One coefficient has magnitude at least
$u/(2^k-1)$. Pass to the halfspace of its character on which the
density increases by this magnitude. This costs one dimension and
multiplies the excess $u$ by at least $(1-2^{-k})^{-1}$. After $L$
steps the excess is at most $1/2$, proving (1).

In particular
$$
 \frac{|\{x:r_x\le k\}|}{n}
   \le \frac12+\beta+\frac12(1-2^{-k})^L+\frac{2p_k T}{n}.            \tag{2}
$$
Use $L=\lfloor m/3\rfloor$ for all $0\le k\le K=\lfloor\log_2 m\rfloor$
at large orders. Both $\beta$ and $2p_k T/n$ are exponentially small in
$m$, since $p_K\le (m+1)^{K+1}=2^{o(m)}$. The remaining correction
terms sum to $O(1)$ over these $k$, by
$(1-2^{-k})^L\le\exp(-2^{K-k}/4)$ for large $m$. Sum the lower
bounds on the fractions with $r_x>k$ to get
$$
                  \sum_x |Q_x|\ \ge\ \sum_x r_x\
                       \ge n\big(\tfrac12\log_2 m-O(1)\big).
$$
The bound concerns the number of probes even when read locations can
depend on all earlier replies. The density argument also works for a
looser fixed-power raw peak $T=n^{1-\delta}$ with $0<\delta<1/2$,
taking $L=\lfloor\delta m/2\rfloor$.

## When there are very few expensive columns

If at most $n^{1-\delta}$ columns have rank greater than $k$, for
some fixed $\delta>0$, the estimate on just one sink already helps.
For $k=\lfloor c m\rfloor$ with $0<c<\min(\delta,1/2)$ and
$c+H_2(c)<1/2$, the acyclic remainder misses at most
$n^{1-\delta}+2p_kT=o(n2^{-k})$ sites, using
$p_k\le 2^{m H_2(c)}$ with $H_2$ the binary entropy. Every $F_x$ for
$x$ in the remainder contains at least $n2^{-k}$ sites and each sign
occupies $(1/2+o(1))|F_x|$ of them. This precludes a sink.
In particular such a certificate must have more than $n^{1-\delta}$
columns of rank greater than $\lfloor cm\rfloor$. The fraction may
still tend to zero.

For the [three reads per site](paircost.md#why-a-single-flat-input-can-defeat-this-test),
there is also an explicit four-site switch. For even $m$ write
$x=(u,v)$ and take $z_x=(-1)^{u\cdot v}$. Read the frequencies
$0,(v,0),(0,u)$ at each site. Every read avoids the rows whose two
low bits, one in each half, are both one. Multiply all these latter
rows by $(-1)^{u'\cdot v'}$, where primes delete the low bit. The
multiplier is constant on each four-site coset varying the low bits.
The affected rows span the space of functions equal to low-bit parity
sign times an arbitrary function of $(u',v')$, so the switch keeps
the table Hadamard. At frequency $(1,1)$ the high bits now cancel
in the product with $z$. The four low-bit summands are $1,-1,-1,-1$,
so the raw sum is $-n/2$, beyond $T$ at $n\ge64$. This example
concerns a larger family than the column permutations alone.

## A criterion for the next logarithm

For just the column-permutation alternatives, a sequence of certificates
with $o(nm)$ probes along growing orders exists **if and only if** on
those orders there are words passing on $W$ and ordered lists of affine
flats of codimension at most $k=o(m)$, each with a sign, predicting
the words on $n-o(n)$ sites by the first containing flat. Count an
uncovered site as an error. The lists may be required to have at most
$p_k$ terms. This is a criterion for a certificate with advice at one
table. It uses the [ordered restriction idea](../hs-structure/certificates.md#a-list-that-is-equivalent-to-a-certificate).

Indeed, if the average column cost is $a=o(m)$, take
$k=\lceil\sqrt{m(a+1)}\rceil$. All but $o(n)$ sites have rank at most
$k$ by counting, and $p_k\le2^{mH_2(k/m)}=2^{o(m)}$. Delete the
$o(n)$ cycle sites as above. Select a sink, record its $F_x$ with
its sign, and delete the remaining sites it covers. Repeat until empty.
Every first assignment in this set is correct. Each new flat has a
point outside all predecessors, so its indicator is independent of
their span over $\mathbb F_2$. The degree bound gives the length claim.

Conversely read all $m$ unit frequencies at every exceptional site,
fixing its column under any consistent permutation. At each other
site query the defining linear forms of its first flat. A consistent
permutation must map that site into the flat. Inducting along the
list, the exceptions and earlier groups have already used all their
own labels, so each new group permutes within itself. The word and
all its outputs are preserved at total cost at most $nk+o(n)m$.
Reading the zero frequency everywhere also handles signed permutations.
The criterion leaves open whether any low-peak word admits this
approximation, and a positive construction would still have to address
more general Hadamard completions for unrestricted HS.
