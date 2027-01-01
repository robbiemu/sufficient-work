# A Walsh obstruction to alternating circuit covers

This is a consequence of the [observation graph question](uncertainty.md), with an independent short proof. It concerns [Bérczi and Schwarcz, Conjecture 2, p. 12](https://arxiv.org/pdf/2302.01445#page=12), property $(P^+)$. The [open-problem page](https://berkri.web.elte.hu/memmorg/index.php/open-problems/covering-the-circuits-of-block-matroids-by-paths/) lists the **all-circuits** statement as Conjecture 1. We give a counterexample. We make no claim about priority.

Let $a\ge1$, $n=2^a$, and use the column matroid over the reals of
$$
                    [\,W\mid I_n\,],\qquad W_{yx}=(-1)^{x\cdot y}
$$
indexed by binary $a$-vectors. Use the two indicated disjoint bases $L,R$. A graph covers a circuit if two members of that circuit are joined. An alternating path between these bases would give a bipartite cover with every left degree at most two. In fact even that weaker requirement fails for all sufficiently large $a$.

The dependence with coefficients $(f,-Wf)$ is nonzero for any $f\ne0$. Its support contains a circuit, and every circuit arises as such a support. Hence covering all circuits by cross edges is equivalent to hitting
$\operatorname{supp} f\times\operatorname{supp} Wf$ for every nonzero $f$. Take $f=e_x-e_z$ with $x\ne z$. Its right support is exactly the set of $y$ with $(x+z)\cdot y=1$. This is already a minimal dependence, since vanishing at $y=0$ forces the two possible left coefficients to be opposite. Consequently among the neighbors of $x$ or $z$ there must be at least one such $y$.

Use the binary field **only for the following rank calculation**. For a putative cover put
$$
     B_{xz}=\prod_{y\in\Gamma(x)}(1+(x+z)\cdot y).
$$
The diagonal is one. The condition just proved gives $B\circ B^\top=I_n$ for the entrywise product. Each row is evaluation of a polynomial of degree at most two in $z$. Reducing squares on binary inputs gives rank at most $D=1+a+\binom a2$. For any two matrices the rank of an entrywise product is at most the product of the ranks, by expanding both into rank-one terms. Thus $n\le D^2$. At $a=14$ this says $16384\le106^2=11236$, a contradiction. This argument alone suffices. More generally, restricting to the low-degree vertices gives the [$\Omega(n\log n)$ edge bound](uncertainty.md#one-list-simultaneously) for any bipartite cover along these orders.

## Using both signs

There is also a smaller example. Every left vertex has at least one neighbor by taking $f=e_x$. With the same degree cap define
$$
           C_{xz}=\prod_{y\in\Gamma(x)} (x+z)\cdot y,\qquad E=B+C.
$$
The diagonal of $C$ is zero. Taking $f=e_x+e_z$ gives $C\circ C^\top=0$ because some neighbor must have $(x+z)\cdot y=0$. Now $E$ has row degree at most one in $z$, by cancellation of the quadratic terms. Over the binary field
$$
           I_n=E\circ B^\top+C\circ E^\top,\qquad
           n\le 2(a+1)D.
$$
At $a=11$ this gives $2048\le 2\cdot12\cdot67=1608$, again impossible. No minimality in order is asserted.

## Scope

The same obstruction excludes a union of alternating cycles, property $(R^+)$. It uses alternation. With within-basis edges the two-point argument need not find a cross edge. And for the fundamental circuits of the two indicated bases, each column has every coefficient nonzero in the other basis since $W^{-1}=W^\top/n$. Any alternating spanning path covers those circuits.

In the observation problem this rules out two choices per input index for a universal support test, even when the full reference is known. Polylogarithmically many choices exist. An observation strategy for an unknown sign matrix can have a different objective and may adapt, so this counterexample does not resolve [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).
