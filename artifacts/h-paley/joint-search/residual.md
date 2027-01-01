# How much arithmetic remains after a short panel identifies its labels?

This develops Propositions 3 and 4 in the supplied *Arithmetic rigidity in Paley panels*, Sections 5–6, and tests the suggestion in Section 11. See the [source and verification record](verification.md). We use the [prime Paley promise, histories and cost model](width.md). **Identification remains a hypothesis.** We give a counterexample below to one suggested simplification of the remaining estimate.

## Use the last two positions separately

Suppose **every** ordered $k$-panel is identified by its full histogram up to square-affine symmetry. Fix $k\ge6$ constant with $k\le q$. At any ordered injective prefix of $k-2$ labels, each of the two remaining positions has at most one possible label matching its full marginal. Otherwise the tied pair could be exchanged, contradicting identification by the [swap argument](width.md#the-same-count-measures-swaps-and-branching). This is true even if the prefix will turn out to be wrong.

Try both orientations of the first two rows, reordering to $(0,1)$. Write $I(x)=T(0,1,x)$, $C_t=\{c\ne0,1:I(c)=t\}$ and $L=\max_t |C_t|$. For each later position its extension vector on $(0,1,c)$ is
$$
 v_c(z)=(I(z),T(0,c,z),T(1,c,z),G(0,1,c,z)).
$$
Here $G$ is the signed fourth moment including the diagonal corrections. Set $n_c(v)=|\{z\notin\{0,1,c\}:v_c(z)=v\}|$ and $\rho^+=\max_{c,v}n_c(v)$. In an actual search $t$ and the vectors $v_j$ at positions $4,\ldots,k$ are fixed by the data. Build all lists over $c\in C_t$ using [the two tables](arithmetic.md), trying at most $L^2$ pairs per position. This is $\widetilde O(q)$ since [the first lists](../decoder.md#a-uniform-bound-on-the-first-lists) satisfy $L=\widetilde O(\sqrt q)$.

Skip a third label if any required list is empty. For the others try all choices at positions 4 through $k-2$, rejecting repeats. At each prefix try $k-1$ and $k$ **separately**, checking their full $(k-1)$-marginals in [batches](../batch.md). If both succeed, check distinctness and the full joint histogram. There are only a constant number of batch stages. The work beyond setup is bounded up to logarithms and constants by
$$
 \sum_{c\in C_t}\left(\prod_{j=4}^{k-2} n_c(v_j)\right)
    \left(1+n_c(v_{k-1})+n_c(v_k)\right).
$$
The leading 1 suffices for the final joint test. Nonempty lists pay for intermediate loops. For $h=k-4$, Hölder on each product, padding a shorter one with a constant vector, bounds this by a constant times
$$
 L+\max_{t,v}\sum_{c\in C_t} n_c(v)^h. \tag{1}
$$
At eight rows this uses fourth powers. At seven it uses **third** powers. In particular $\rho^+=\widetilde O(q^{1/8})$ at eight, or $\rho^+=\widetilde O(q^{1/6})$ at seven, would suffice for near-linear search. No uniform list bound is necessary for (1). The [Lean file](../../../lean/WalshSigns/Research/PaleyBranching.lean) proves the finite swap implication and a direct fourth-power inequality with constant 11 for the eight-row sum.

## Keep only separated configurations in one sign class

With $j(x)=256(x^2-x+1)^3/(x^2(x-1)^2)$ attach four slots to each $z$ by applying $j$ to
$$
 z,\quad z/c,\quad (z-1)/(c-1),\quad (1-c)z/(z-c).
$$
These are the four moving four-point invariants of $\{\infty,0,1,c,z\}$. The last argument and $c(z-1)/(z(c-1))$ in the report differ by $x\mapsto1-1/x$, preserving $j$. Each map has degree six. Its poles are exactly three of the four fixed marks, with a different mark missing in each slot.

For $1\le N<q$ call an unordered $h$-subset of a fiber **separated** if no two of its $4h$ slots, including slots at the same label, satisfy a classical modular equation $\Phi_m(X,Y)=0$ at $1\le m\le N$ in the prime field. Level one forbids equality. Count only separated subsets whose labels all have the same vector
$$
        \big(\chi(z),\chi(z-1),\chi(z-c)\big).
$$
Sum over all eight possible vectors to get $b_{h,N}(c,v)$. Equal signs within a comparison fix all the diagonal corrections, so that the four ordinary character sums agree as well. The signs are properties of candidates. Nothing about unknown physical labels needs to be supplied to the algorithm.

Let $\psi(m)=m\prod_{\ell\mid m,\ \ell\ {\rm prime}}(1+1/\ell)$ and $\Psi=\sum_{m\le N}\psi(m)$. Expanding the product over squarefree divisors and summing $\sum_{r\le N/d}r$ gives $\Psi=O(N^2)$ by comparison with $\sum_{d\ge1}1/d^2$. Use $\Phi_1=X-Y$. For $m>1$ the [classical polynomials are monic in each variable with degree $\psi(m)$](https://arxiv.org/pdf/2601.17338#page=1). These integer identities persist after reduction.

* For two distinct slots at one label, the substituted polynomial cannot vanish identically. At a pole unique to the first map the highest power has strictly greater pole order than every other term, since the second map is regular there. Clearing both denominators gives degree at most $12\psi(m)$. There are six pairs, excluding at most $72\Psi$ labels.
* Any one previously chosen label excludes at most $96\Psi$ further labels by its 16 cross comparisons. This time one slot is fixed and monicity leaves a nonzero polynomial, of degree at most $6\psi(m)$ after substitution. Reserve one more exclusion for the label itself.

For a stratum of size $s$, at every step at least $(s-D_h\Psi)_+$ choices remain, where $D_h=72+97(h-1)$. Thus
$$
       (s-D_h\Psi)_+^h\ \le\ h!\, b_{h,N}(c,v).
$$
Use the largest stratum, of size at least $n_c(v)/8$. If $s\ge2D_h\Psi$ then $s^h\le2^h h!\,b_{h,N}$, otherwise $s^h\le(2D_h\Psi)^h$. In particular at $h=4$ the threshold is $726\Psi$ and the large-stratum factor is 384. The threshold at $h=3$ is $532\Psi$. This gives the conditional search bound
$$
 \boxed{\quad\widetilde O\left(q+L N^{2h}
       +\max_{t,v}\sum_{c\in C_t} b_{h,N}(c,v)\right).\quad} \tag{2}
$$
Take $N=\lfloor q^{1/(4h)}\rfloor$. This is $q^{1/16}$ rounded down for eight and $q^{1/12}$ rounded down for seven. **Only the last term still needs an estimate for the search.** There are no modular-polynomial evaluations in the decoder. An upper bound at level one also bounds every higher level. Neither the pole count nor generic independence of elliptic families bounds the remaining finite-field multiplicity.

The Lean theorem `trials_by_separation` assumes the per-list supply inequality just derived with $D=363\Psi$ and a common upper bound $B$ for the final sum. It proves the explicit upper bound
$$
 |C_t|+11\cdot8^4\big(|C_t|(726\Psi)^4+384B\big)
$$
on the eight-row weighted trials. It does not formalize the modular-polynomial argument, the implementation, identification or the residual estimate. The [separate counting module](../../../lean/WalshSigns/Research/PaleyExtension.lean) derives supply from the stepwise exclusions.

## A free action explains multiples of 24

A counted configuration is a normalized pair $(c,Z)$ with an unordered $h$-set $Z$. It carries four marked anchors $(\infty,0,1,c)$. Permute the anchors arbitrarily and use the unique fractional linear map taking the new first three to $(\infty,0,1)$, transporting the last and the set $Z$ too. Composition and uniqueness give an action of the symmetric group on four marks. The action **preserves the signed separated condition and has trivial stabilizers**. Consequently the total number summed over *all* $c,v$ and sign vectors is divisible by 24 for any $N\ge1$. This need not hold at a single observed history.

Here is the detail that permits changes of frame of either determinant sign. With the column vectors from the [projective test](projective.md), for a four-set $U$ write
$$
 A(U)=\sum_{r\in\mathbb P^1}\chi\left(\prod_{u\in U}\det(v_r,v_u)\right).
$$
When $U$ contains infinity this is minus the ordinary cubic sum. Otherwise it is the ordinary quartic sum plus one. Agreement of the four moving $A$ values across $Z$, given common signs, is equivalent to agreement of $v_c(z)$ by restoring the fixed diagonal corrections.

If $M v_x=\lambda_x v_{g(x)}$ for a change of frame $g$, taking determinants and changing the summation variable gives
$$
 A(gU)=\chi\left(\prod_{u\in U}\lambda_u\right) A(U).
$$
The determinant of $M$ and $\lambda_r$ occur to fourth powers. The denominator of $g$ is constant or has its pole at an anchor, so $\chi(\lambda_z)$ is fixed across the labels in $Z$. For a mark $u$ with finite image, the sign of $g(z)-g(u)$ is the character of $\det(M)\det(v_z,v_u)/(\lambda_z\lambda_u)$ and likewise constant within $Z$. Thus the new signs and new full extension histories agree. The four-point invariants are permuted because the cross-ratio is projectively invariant and $j(x)=j(1-x)=j(1/x)$. A slot is uniquely indexed by its moving label and the omitted mark. Since no two slots have the same value, a stabilizer must fix each omitted mark, proving freeness.

One can reduce the maximum to just **three sign patterns** up to a constant. To turn fixed observed histories into fixed ordinary sums across different $c$, split first by both $\chi(c),\chi(c-1)$ as well as the three moving signs. Denote the five signs in this order by $(a,b,d,e,f)$. The three adjacent transpositions act by $1/x,1-x,x/c$ respectively. Direct substitution gives
$$
 (a,-ab,d,-ed,-fda),\qquad
 (-b,-a,-e,-d,-f),\qquad
 (a,-ab,ad,af,ae).
$$
The orbits on the 32 sign strings have representatives `+++++`, `+++-+` and `-++++` of sizes 12, 12 and 8. For each generator all the scalar signs in the determinant formula are determined by the five signs. Each sends a fixed signed history to a fixed signed history and acts bijectively on $c$ by $1/c$ or $1-c$. Thus a uniform bound for the three representatives suffices after summing at most 32 bounds. This symmetry is for counting. It does not grant the original decoder extra equivalences.

## Two levels of the residual count

Write $M_h^+=\sum_{c,v}\binom{n_c(v)}h$ for the raw count. The [direct census](fibers.cpp) uses the smallest of the three possible third labels for each unordered anchor triple under square-affine normalization. For each such representative, it groups possible labels by their three new triple counts and splits repeated groups by $G$. Transform each group back once for each distinct third label in the orbit. With a nontrivial stabilizer one chosen transformation suffices because all the groups of that representative are processed. Each field's summary checks the total number $q-2$ of anchor shapes. The [separation test](separated.py) checks the emitted profiles by direct row intersections and groups the surviving subsets by the observed $(t,v)$. The [frame test](frames.py) checks each orbit and excludes $\Phi_2$ using the [classical formula](https://www.math.mcgill.ca/goren/CourseNotes/UnlikelyIntersections.pdf#page=14).

| Core | $\rho^+$ | $M_3^+$ | $M_4^+$ | Signed separated four-sets, level 1 | Signed separated triples, levels 1 / 2 | Largest triple count at one history, levels 1 / 2 |
|---:|---:|---:|---:|---:|---:|---:|
| 31 | 5 | 80 | 18 | 0 | 0 / 0 | 0 / 0 |
| 127 | 5 | 220 | 30 | 0 | 0 / 0 | 0 / 0 |
| 463 | 5 | 939 | 129 | 0 | 0 / 0 | 0 / 0 |
| 8191 | 4 | 1616 | 69 | 0 | 120 / 96 | 1 / 1 |
| 131071 | 4 | 2134 | 93 | 0 | 120 / 120 | 2 / 2 |
| 524287 | 4 | 2503 | 96 | 0 | 72 / 72 | 1 / 1 |

The last column sums over sign vectors. At level one, keeping each sign vector separate gives maximum **one** on all three large Mersenne cores. Thus even the three-label count can be appreciable in total while very small at any history. Each four-set at 524287 splits into two pairs exchanged by one involution of the Klein group fixing the four marks setwise. The involution can vary with the set. At 8191 the group has six four-sets meeting four different orbits. None of those has common signs. The full symmetric group calculation above instead permits changing the marked frame.

## What the control primes show

At 16447 the signed four-set in the [direct replay](whole.md#the-example-at-16447) passes both levels on the 16 slots, despite $16447\equiv-1\bmod64$. Its free orbit of 24 frames gives only 22 observed histories. The largest multiplicity is two, dropping to one if the sign vector is fixed. This rules out vanishing based just on the residue class. Among all 2580 primes in the matched sweep, six cores still pass level two on 16 slots with common signs. See the [whole-configuration test](whole.md) for the stronger condition. The [two-way test](peeling.md) can further reduce what the search must pay for.
