# Paley checkpoint · what a collision costs

The [next checkpoint](hadamard-parity.md) proves the parity obstruction, tests degree pruning, reduces the decoding target to one ratio and checks seven-row identification at order 524288.

**Seven rows are necessary and sufficient at order 131072.** The [exhaustive computation](../artifacts/h-paley/joint-search/seven.md) even works with intersections through order four. The marked prime Paley case still lacks a uniform theorem. [HS](../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) and [H](../investigation/15d93018-1e73-431d-bac2-851c9bfe3fc3.md) remain open.

The new [70-invariant test](../artifacts/h-paley/joint-search/whole.md) keeps the exponent in the conditional decoding bound. **All 70 can be distinct**, even at a prime congruent to seven modulo eight. What matters for the algorithm is whether many choices can persist in several directions at the same observed data. Across 2580 control primes, even a weaker separation test left no reversed pair for four candidates. That is a finite observation.

## What is being counted?

Use the [same promise as before](hadamard-paley.md). The border is marked and the exact prime Paley core of size $q$ has independently permuted rows and columns. The entry at $r,j$ is positive for a nonzero square $j-r$. Ordered labels are sought up to translation and square scaling. Full patterns record all column counts on the observed rows. Work bounds use the indexed exact-real model of the sign-circuit investigation.

| Core $q$ | Rows needed, full | Rows needed, through degree four | Largest list after two anchors | Three anchors, triples only | Three anchors, full |
|---:|---:|---:|---:|---:|---:|
| 31 | 8 | 8 | 13 | 5 | 5 |
| 127 | 8 | 8 | 30 | 5 | 5 |
| 8191 | 7 | 8 | 318 | 6 | 4 |
| 131071 | 7 | 7 | 1656 | 6 | 4 |
| 524287 | at least 7 | at least 7 | 3876 | 6 | 4 |

The [extension census](../artifacts/h-paley/joint-search/ties.md) concerns a known ordered prefix. The [identification search](../artifacts/h-paley/joint-search/seven.md) must also distinguish different prefixes. At 131071 the labels $0,1$ can be exchanged after $404,24834,25187,90017$ with the entire six-row histogram unchanged. Within every anchor cell the counts of $(+,-)$ and $(-,+)$ agree. Seven positions leave no inequivalent pair in either branch of the search. At 524287 only the lower bound has been checked. The table does not select a growth law.

## The fourth moment and the whole configuration

Normalize two positions to $0,1$ in either order. The first triple count $t$ leaves at most $L=\widetilde O(\sqrt q)$ possible third labels $c$. The next position contributes three further triple counts and a signed fourth moment, together called $v$. For fixed $c,v$ the compatible labels form one list. At 8191 the six candidates at $c=277$ have six different fourth moments. In general the fourth moment need not split every tie.

Assume **every** ordered eight-row panel is identified by its full histogram. With six positions fixed, two candidates for a seventh would give an eight-row swap by the cell argument above. Thus the last two positions can be tried separately. The [weighted search](../artifacts/h-paley/joint-search/residual.md) now charges a fourth moment across third labels at **one** observed history $(t,v)$. It needs no bound of six on every list.

Take four candidates $Z$ in one list with the same three character signs relative to the anchors. For each four-point subset of $\{\infty,0,1,c\}\cup Z$, form the elliptic $j$-invariant of its cross-ratio. There are 70 subsets. At level one require distinct values, and through level $N$ exclude every modular relation of degree at most $N$ between distinct subsets. Write $R_4(N)$ for the maximum over $(t,v)$ of the number of such unordered sets, summed over $c$ and sign classes. The [pole count](../artifacts/h-paley/joint-search/whole.md#strengthened-reduction) gives search work
$$
    \widetilde O\big(q+LN^8+R_4(N)\big).
$$
Each new invariant has three old points as poles. A different triple supplies a different pole set, so the forbidden choices at each stage cost $O(N^2)$. The exclusions are for counting only. The decoder never throws out a potentially correct label on these grounds. Take $N=\lfloor q^{1/16}\rfloor$. A near-linear bound on $R_4$ would suffice under the identification hypothesis. For seven rows the analogous quantities use three candidates, 35 slots, $LN^6$ and $\lfloor q^{1/12}\rfloor$.

## What survives the new test?

* At **16447**, the [five-point involution](../artifacts/h-paley/joint-search/whole.md#the-example-at-16447) accounts for two repeated values. Both proposed degree-three parameters work. A further degree-two relation $\Phi_2(5013,2955)=0$ only becomes visible in the expanded test. The involution need not cause the histogram collision.
* At **34231**, $c=7050$ and $Z=(142,1772,3335,17189)$ have equal histories, common signs $(-,-,+)$ and 70 different values. Two degree-two pairs obstruct level two. This is a control prime, outside the Mersenne sequence.
* At **76679**, [a separate control](../artifacts/h-paley/joint-search/whole.md#two-targeted-controls-above-the-sweep) passes through degree three on all 17 fixed and moving values. Two of the other subsets have the same value 11526. This separates the two tests even at the theoretical cutoff of two.
* In the [matched sweep](../artifacts/h-paley/joint-search/whole.md#check-all-slots-and-keep-the-history) over primes $19\le q<50000$ congruent to three modulo four, 12 primes have a common-sign example with 16 distinct moving invariants. Five pass all 70 at level one. None passes all 70 at level two. The 24 frames per example count across different histories. The largest contribution at any one history after the 70-slot test at level one is three. The higher-level tests here probe a stronger condition than the rounded asymptotic cutoff.

## Why reverse the search?

For each pair of positions put an edge between labels $c,z$ when they give the observed four-row data. A short list at either end lets the search propose the other label cheaply. Remove low-degree vertices, store their proposals and repeat. An expensive edge left over would have to participate in a separated group of alternatives **at both ends**, with those alternatives themselves supported. This [smaller residual problem](../artifacts/h-paley/joint-search/peeling.md) remains meaningful even if more counterexamples to vanishing appear.

The first check simply looks for both $(c,z)$ and $(z,c)$. There were no such pairs among 1152 incidences from all 288 common-sign four-sets passing the 16-slot test at level one in the sweep. There were also none among 1656 incidences from 552 three-sets over seven specified cores. With two candidates at 863 one round of the whole test leaves 18 of 3576 sets and a second leaves none. This is why a positive first check alone would not refute the approach.

If every pair can be directed with at most a constant $B$ proposals per source and target position, [a tournament argument](../artifacts/h-paley/joint-search/peeling.md#logarithmically-many-observed-positions-when-every-edge-is-directed) lists all matching normalized assignments in $\widetilde O(q+L[2(1+e)B]^k)$ for $k=O(\log q)$. This allows logarithmic identifying lengths with a sufficiently small coefficient. Listing itself needs no uniqueness. The [completion procedure](../artifacts/h-paley/completion.md) still needs a way to obtain correct labels.

For fixed lengths we can require support at **all four** choices of the missing row. The [combined estimate](../artifacts/h-paley/joint-search/support.md) even permits charging pairs that extend to supported four-sets. A relation involving the fifth, border position needs a separate argument.

## Routes and stopping tests

| Route | Prior work | Cheapest decisive check | What would fail |
|---|---|---|---|
| Arithmetic | [Supplied fourth moment](../artifacts/h-paley/joint-search/residual.md) and the fourth moving elliptic factor | Check 70 slots before increasing the modular cutoff | 34231 rules out level-one vanishing even at seven modulo eight. A superlinear residual beyond logarithmic factors would defeat this sufficient estimate. |
| Symmetry | [Inversion](../artifacts/h-paley/inversion.md) and [root signs](../artifacts/h-paley/joint-search/projective.md) | Test the product of four signs on each tied set | At 47 a full tie has positive product. The [five-anchor implication](../artifacts/h-paley/joint-search/sign.md) needs its sign hypothesis. |
| Mersenne arithmetic | [Small-order thresholds](hadamard-paley.md) and the tie graph | Compare the nearest tested same-residue control | At 131063 a triple-only list has seven labels. Congruence modulo eight alone cannot force six. |
| Identification | [Aligned and unaligned cases](../artifacts/h-paley/joint-search/seven.md) | Start with the aligned moves and then the rarest triple buckets | A single inequivalent full match refutes identification at that length. An aligned search alone cannot certify it. |
| Adaptive search | [Batch verification](../artifacts/h-paley/batch.md) and [history widths](../artifacts/h-paley/joint-search/width.md) | Reverse the surviving incidences before testing iterative support | A stable family would refute emptiness. Its moment could still be small. |
| Exact listing | [Packed intersections](../artifacts/h-paley/joint-search/packed.md) | Compare child lists with direct intersections, including empty lists | A large intermediate width defeats output-sensitive listing as a near-linear argument. No near-linear bit bound follows. |

## Exact next step

The [balanced history test](../artifacts/h-paley/joint-search/peeling.md#a-smaller-experiment-at-the-balanced-history) already reproduces the hardest unsigned example at 26111. Splitting by signs leaves 264 incidences at minimum degree two and none at three. This last zero holds throughout the matched balanced range. Even one balanced assignment was absent at all 327 primes congruent to 15 modulo 32. A separate balanced-only run from 50000 through 99999 found another 277 primes in this class with no balanced assignment. Equal cell sizes alone explain only the condition modulo 16.

From `artifacts/h-paley/joint-search` reproduce that separate run independently of the full sweep.

~~~sh
work=$(mktemp -d)
c++ -std=c++17 -O3 fibers.cpp -o "$work/fibers"
"$work/fibers" --central 50000 100000 > "$work/central"
python3 -B central.py < "$work/central"
~~~

The expected output has 51 nonempty fields, all congruent to 31 modulo 32, and no third entry in the signed degree sequence. Next, use the surviving signed graph at 26111 as the boundary case and analyze whether the simultaneous trace conditions in the [diagonal correction formula](../artifacts/h-paley/joint-search/arithmetic.md#the-parameters-of-the-curves) force a vertex of degree at most two in every nonempty signed subgraph. This would address the balanced case only. For other histories retain the [four-way moment target](../artifacts/h-paley/joint-search/support.md).

## Evidence and resumption

[Replay commands, external input hashes, independent checks and formal scope](../artifacts/h-paley/joint-search/verification.md) are recorded together. The Lean proofs cover finite counting, parity and swapping. Neither the number theory nor the exhaustive programs have been formalized.

| Topic | Evidence | Independent check |
|---|---|---|
| Listing matching children | [Result](../records/252f171c-2aed-4ed5-bc77-b7345ec28ebb.md) | [Review](../records/49006464-bc84-4e4a-9474-c4d8e30dc5c0.md) |
| Width and simultaneous collisions | [Result](../records/d8274db7-a8af-4e0b-badc-f4f78dfbd480.md) | [Review](../records/e6128cc8-af24-4002-a11c-bbfa639b6fb1.md) |
| Parity and reciprocal symmetry | [Result](../records/361634f7-9284-4fdc-8329-9812d09efeb6.md) | [Review](../records/4822ea9a-027d-441b-ad79-b52fd5d0464f.md) |
| Sharp seven-row threshold | [Result](../records/d7f4dfdc-1cbb-4faf-9272-bd4f5f62dfd3.md) | [Review](../records/a0c63556-2239-49bb-9756-9b627eca2a68.md) |
| History and fourth moment | [Result](../records/db57c4df-f147-45d6-9be9-5b8fa37edb25.md) | [Review](../records/10fe1716-0f0f-4a42-93a5-aa9844ed385e.md) |
| All four-point subsets | [Result](../records/a5da751d-f82d-41ba-8688-c1570a0d827a.md) | [Review](../records/2cea90e2-a4d8-489d-9e49-5ec15821a16e.md) |
| Finite Lean proofs | [Result](../records/e69295e6-28ff-4979-b1da-70ce2e2b947e.md) | [Review](../records/17a56253-57d7-4e77-9135-67dd3a5487a4.md) |
| Directed proposals and support | [Result](../records/a40162e2-b176-4700-90d3-1b4934439cca.md) | [Review](../records/399aca11-ad89-4eb3-b641-8c5266c20434.md) |
