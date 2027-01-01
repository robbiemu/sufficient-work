# What a probe reveals about private wiring

Can we improve the [signed product bound](signed-lower.md) by letting
each party privately permute the spectator labels between stages?
There is a ceiling on the communication argument if the simulation
still tells each party which entries of its own stages the path uses,
or if it handles independent sign changes at the cuts below.
For constant-size digits the ceiling is $O(T\log T)$ probes. For
variable digits with the tree alphabets below it is
$O(T(\log T)^{3/2})$. These are limits on deriving a probe lower
bound by dividing a communication lower bound by the simulation cost.
They give no probe algorithm.

## Counting possible edges

Use $T$ wires at each cut. Each stage is scaled orthogonal with $d$
nonzeros in every row and column, each a sign times a public scale.
Degrees can vary by stage, with product $T$.
Every physical column and row pair has
exactly one path for every pair of private inputs. The stages
alternate between Alice and Bob, and each depends only on its owner's
input. We handle optional public stages at the two ends below.
The input domain is a Cartesian product. A permutation before
or after a stage can be part of that stage. We allow correlations
between stages owned by the same party.

Suppose for any requested physical entry a deterministic protocol
using at most $c\ge1$ bits gives the entry and lets each party recover
both endpoints of every edge used in its own stages. It starts with
just the private inputs and the public data including the address.
Logarithms are base two.

Fix a degree-$d$ Alice stage and one Bob input. Bob knows the two
endpoints of Alice's edge from the adjacent Bob stages. At the first
or last stage the missing endpoint is the public column or row.
For each fixed physical address, at most $2^c$ ordered endpoint
pairs occur over all Alice inputs, by counting protocol leaves.

Let $E$ be the union of possible edges at this stage. Each edge in
$E$ occurs in some realization with this fixed Bob input. There it
lies on exactly $T/d$ physical paths. The products of the degrees
before and after the stage count its incoming and outgoing paths,
and all concatenations have distinct physical addresses by uniqueness.
Counting incidences of possible edges with physical addresses gives
$$
 |E|\,T/d\le 2^c T^2,\qquad |E|\le 2^c Td.                 \tag{1}
$$
The same proof works for Bob. Hence the number of possible signed
stages is at most
$$
 \binom{|E|}{Td}2^{Td}\le 2^{O((c+1)Td)}.                \tag{2}
$$
The public family determines the lists used in this count. No
efficient way to construct them is required.

Optional public stages at either end obey the same degree and path
assumptions and count toward the product of degrees. We omit (1)
and (2) for the first private stage if there are public stages before
it, and for the last private stage if there are public stages after
it. Every other required endpoint is still available.

## Entry protocols with independent signs

There is a second sufficient condition for (1). Suppose the protocol
only has to give the entry, but Bob can independently multiply the
output wires of his stage just before Alice's by arbitrary signs $s$
and the input wires of his stage just after hers by arbitrary signs
$t$, fixing everything else. Require the symmetric freedom for Alice.
At a public column or row omit the corresponding mask. Keep the
same exceptions for obscured endpoints as above.

Fix one physical address and the unmodified Bob input. Choose one
Alice input for each distinct possible edge $(x,y)$ there, from wire
$x$ to wire $y$. Varying Bob's signs leaves the path unchanged. The
resulting row of the sign communication matrix over Bob's choices
is a fixed sign times $s_x t_y$. Distinct edges give orthogonal
functions of the masks under uniform averaging. If an endpoint is
public it is fixed, so the remaining mask still separates the edges.
The rank is thus the number of possible edges. It is at most $2^c$,
since each terminal transcript contributes a constant times the
indicator of a rectangle. Here the transcript gives the entry sign,
which costs at most one extra bit if only one party knew it.
This proves the per-address estimate needed for (1).

Adding these masks to a family preserves scaled orthogonality and
the unique path, hence the sign Hadamard promise after rescaling.
It can break regularity. The argument requires cheap simulation on
the family **with** masks. For a block of order $d$ row and column
masks increase the possible letter count by at most $2^{2d}$.

## Rewired blocks

Suppose the stage is a direct sum of $T/d$ order-$d$ Hadamards
with arbitrary permutations of the input and output wires. Suppose
there are at most $K(d)$ possible letters in increasing wire order,
including any local reordering. For each vertex on either side send
the index of its **least actual neighbor** in its list of neighbors
in $E$. On a given side equal least neighbors identify exactly the
vertices of one block, since the support is a disjoint union of
complete bipartite graphs. The least neighbor also identifies the
opposite block. Thus these choices recover the support. On either
side the product of the list lengths is at most $(|E|/T)^T$ by
arithmetic and geometric means. By (1) the log count of stages is
at most
$$
 2T(c+\log d)+(T/d)\log K(d).                            \tag{3}
$$
For the [permutation trees](rank-tail.md) one has
$\log K(d)=O(d(\log d)^2)$ for $d\ge2$. At each depth the widths sum
to $d$, and a node of width $m$ uses $O(m\log m)$ bits. Reordering
both axes costs at most $2\log(d!)$ additional bits.

## Communication ceilings

Let $L=\log T$. Take a public integer input of magnitude at most
$T^{O(1)}$ per coordinate. The parties can use all positive signs
when the signs are free. They keep the intermediate vector public,
omitting the public scales until the end. At each stage the owner
can either send its description or send the new vector. The latter
costs $O(TL)$ bits because the accumulated growth in maximum absolute
value is at most the product of the degrees. Public factors at the
two ends are harmless. If they obscure an endpoint in (1), simply
send the new vector for the affected private stage, at most twice.

Keep the at most two endpoint exceptions above at a total cost of
$O(TL)$ bits. All per-stage estimates below concern only the other
stages. After dividing the communication bound by $c$, (2) charges
at most $O(T\min\{d,L\})$ per stage. For bounded $d\ge2$ the total
is $O(TL)$. For arbitrary $d\ge2$ it is $O(TL^2/\log L)$, since
$$
 \min\{d,L\}=O((L/\log L)\log d),\qquad \sum_i\log d_i\le L.
$$
For (3) with $\log K(d)=O(d(\log d)^2)$, the charge per stage is
at most
$$
 O(T\min\{(\log d)^2,L\})\le O(T\sqrt L\log d).
$$
Thus the total is $O(TL^{3/2})$ even for unequal digits. Separate
degree-one stages add $O(T)$ each by (2), so the bounds also allow
$O(L)$ such stages. The estimates hold even for growing $c$.

## Knowing the sign can be cheaper

Take $T=2m$ with $m$ a power of two. Alice applies $W_2$ on the first
digit and a private permutation $\pi$ on the second. Bob applies
$W_m$ on the second digit and a private sign $b_{a,y}$ on each
output. In raw signs the entry is
$$
 H[(a,y),(j,\ell)]=W_2[a,j]W_m[y,\pi(\ell)]b_{a,y}.
$$
For a fixed address Bob needs at least $\log m$ bits in the worst
case to learn his incident input label $\pi(\ell)$. Yet Alice can
send the product of the two Walsh signs and Bob can send the last
sign. A protocol that only computes the sign can escape (1).
