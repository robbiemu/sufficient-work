# The first dependencies occur on seven rows

Consider only the pair signs and restored counts on triples and fours. Once the low three bits of the triple counts are given, there is **no extra second-bit equation on at most six rows** beyond the individual parity rules. On seven rows there is at most one independent equation. It occurs in exactly two cases up to relabeling and reversal.

1. A source or sink and three pairs forming a directed cycle between pairs. The equation is the [alternating difference](boxes.md#a-test-on-a-panel).
2. The tournament on the residues modulo seven with steps $1,2,4$. The equation is [the sum over sources and sinks of triangles](cycles.md#a-different-seven-row-constraint).

The classification of equations is combinatorial. Its completeness as a statement about possible counts uses [the large-field realization theorem](freedom.md), with the field large compared with the prescribed precision. It makes no assertion that the observed **identifying length** is seven. In particular, these are restrictions on one panel, while identification compares two panels and may use larger subsets.

## Count faces

A binary dependency is a nonempty family of critical finite quartets in which each transitive triple occurs evenly. Adjoin infinity to the cyclic triples occurring oddly, as in the [cycle law](cycles.md#use-as-a-binary-test). The result is a binary 3-cycle on critical four-sets. Conversely any such cycle gives a dependency by keeping its finite terms. A cycle supported only on terms containing infinity is zero, since its finite triangular faces are unique.

Among the five deletions from five marks there are either zero or two critical quartets by the [orientation classification](symmetry.md#two-types-of-orientation-data). For a cycle term $Q$, each of its four triangular faces needs another term sharing that face. Each such term introduces one mark outside $Q$. These four new marks must be different. Otherwise a five-set would have at least three critical deletions. This proves the lower bound of eight marks, hence seven finite labels.

At equality, each of the four faces of each term is shared with exactly one other critical quartet in the *entire* configuration. Indeed only four outside marks exist, each can supply at most one face, and all four are needed. Moreover a cycle contains a term through infinity, since otherwise eight finite labels would be necessary.

## The equality case

Choose that term and write its finite labels as $b_0,b_1,b_2$ with $b_i\to b_{i+1}$, indices modulo three. Let $x_i$ be the new mark replacing $b_i$ across its opposite face. The new term through infinity is critical, so
$$
                       b_{i+2}\to x_i\to b_{i+1}.
$$
Let $a$ be the new mark replacing infinity. This time criticality says that $a$ beats all three $b_i$ or loses to all three. Reverse the tournament and the cyclic indexing if needed so that $a$ beats them all.

Put $s_i=[b_i\to x_i]$, $t_i=[x_{i+1}\to x_i]$ and $u_i=[x_i\to a]$. The faces through infinity corresponding to $x_i\to b_{i+1}$ and $b_{i+2}\to x_i$ must each have exactly two cyclic completions. One completion in each case belongs to the original $b$-triple.

* For $x_i\to b_{i+1}$ the other completion can be $x_{i+2}$ if $t_{i+2}=0$, or $x_{i+1}$ if $s_{i+1}t_i=1$. No other mark works.
* For $b_{i+2}\to x_i$ the possibilities are $x_{i+1}$ if $t_i=0$, $x_{i+2}$ if $(1-s_{i+2})t_{i+2}=1$, or $a$ if $u_i=1$.

Counting as integers gives
$$
             t_{i+2}=s_{i+1}t_i,\qquad
             t_i=(1-s_{i+2})t_{i+2}+u_i.
$$
The first equation forces all three $t_i$ equal. If zero, all $u_i=0$, the pairs $(b_i,x_i)$ form the directed three-cycle of pairs and $a$ beats all six. If one, all $s_i=u_i=1$ and the indexing
$$
                a=0,\qquad (b_i)=(1,2,4),\qquad (x_i)=(5,3,6)
$$
gives exactly the Paley tournament at seven. Its reverse is isomorphic by negation.

## Uniqueness

In the first case the only cyclic triangles choose one mark from each pair. Only $a$ can beat or lose to all three. Thus all critical projective quartets choose one from each of $(\infty,a)$ and the three pairs. These sixteen terms form a cycle. Any two terms can be connected by changing one choice at a time, so the required face partners force all sixteen.

In the second case the out-neighbors and in-neighbors of every vertex form cycles. There are 14 cyclic triangles, since the transitive ones number $7\binom32=21$ by their source. The fourteen neighbor triples are distinct by listing the translates of $\{1,2,4\}$ and $\{-1,-2,-4\}$. They exhaust the cyclic triangles. Thus the 28 terms in [the seven-vertex chain](cycles.md#a-different-seven-row-constraint) are all the critical projective quartets. They form a cycle. The fourteen finite terms are connected across transitive faces. The term under source $i$ and the term over sink $j$ share such a face exactly when $i\to j$, since then there is one intermediate vertex on a directed two-step path from $i$ to $j$. This bipartite incidence graph is connected since any two sources have a common out-neighbor. Both facts follow by subtracting the steps $1,2,4$, which give each nonzero difference once. Each term at infinity is connected to its corresponding finite term by the cyclic face. Hence the support is forced in this case too.

Each displayed equation has an odd coefficient on every finite term in the corresponding binary cycle. Subtracting two evaluations at the same signs and triple residues thus gives precisely its one nontrivial equation on the second bits modulo two. This proves both necessity and the claimed rank.
