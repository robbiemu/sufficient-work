# Paley checkpoint · where parity stops

[Research questions, contributor roles and credit corrections](../records/f075e6ee-fa09-419b-8feb-cfa1fcc7cc8c.md) · [Next proof targets](#exact-next-step)

**Balance forces the factor of 32. The degree-four implication over prime fields is still open.** At order **524288** exactly seven observed finite rows identify the ordered panel. Two explicit cyclic sign sequences now connect the cost of decoding to the arithmetic of a small surviving configuration. [HS](../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) and [H](../investigation/15d93018-1e73-431d-bac2-851c9bfe3fc3.md) remain open.

This continues [the earlier checkpoint](hadamard-branching.md). The original [circulant route](hadamard-paley.md) supplies the prime Paley family. The new statements about this family do not require the conditional assertion in the AIRR paper. For decoding use the [marked border and access model](hadamard-paley.md#what-we-know-and-what-we-read) throughout. A label is a finite field element. The restored row at $a$ is positive on the common border column and those $x$ for which $x-a$ is a **nonzero** square. The column order is hidden. $N(S)$ counts columns positive on all rows of $S$ and $W(S)$ sums their sign product. Two ordered panels are equivalent under one common translation and one nonzero square multiplier.

## What the extra bit explains

For a quartet $B$ over an odd prime power $q\equiv3\bmod4$, orient $a\to b$ if $b-a$ is square. Let $d_a$ be its outdegree and $c_a$ the number of directed triangles through it. The [arithmetic audit](../artifacts/h-paley/parity/arithmetic.md) of the supplied parity note and an [independent chord proof](../artifacts/h-paley/parity/chords.md) give
$$
 N(B)\equiv\sum_{a\in B}(d_a+c_a)N(B\setminus\{a\})
           +\frac{q+1}{4}[\max d_a=3]\pmod2 .
$$

For $q\equiv7\bmod8$ the last term vanishes. If all 16 patterns occur $m$ times, every triple has $2m$ common pluses. Thus $m$ is even and $32\mid q+1$. The same calculation followed by inclusion-exclusion makes all 16 cells even whenever the four triple counts are even. At **47**, rows $(0,1,36,39)$ hit all four triple targets of six. Three columns per cell would balance the quartet. Instead eight cells have two and eight have four. At **31**, rows $(0,1,12,13)$ do balance.

The [supplied verifier](../artifacts/h-paley/parity/verification.md) reproduced the supplied output on 1,280,674 panels. [Lean](../lean/CheckPaleyParityAxioms.lean) checks the common-word calculation, point-count identities, sign reduction and implication for normalized panels. The geometric realization of the word is a written argument and an explicit [hypothesis](../lean/WalshSigns/PaleyWords.lean#L323) in Lean.

## Where the pattern ends

Fix the number of rows, distinct finite anchors and the signs to one new position. Prescribe the proper common-positive counts to **any fixed binary precision** and assume this prescription is attainable. The freedom results below hold uniformly over the anchors in sufficiently large fields of order $3\bmod4$. They concern the parity of the last common-positive count. They do not fix exact integer counts as the fields grow.

| Rows | What can still force the last parity? | Consequence for balance |
|---|---|---|
| 4 | The tournament and the four triple parities always suffice. | $32\mid q+1$. |
| 5 | Exactly [two tournament types](../artifacts/h-paley/parity/five.md) force it, the transitive order and a directed triangle between two singletons with the closing edge. | $64\mid q+1$ in these types. At 3167 another type has 99 in every cell. |
| 6 | Only the [transitive exceptions](../artifacts/h-paley/parity/sixlaw.md). With a specified moving position one extra class uses the second bits of smaller counts. | $128\mid q+1$ for transitive balance. |
| 7 or more | **Both parities occur** for every tournament and every attainable prescription. | A further factor of two cannot be obtained by forcing this parity from those fixed bits. Exact balance may impose other restrictions. |

For six transitive positions write $t_{ijh}=N(ijh)\bmod2$ in transitive order. If $t_{ijh}=Y_{ih}+Z_j$ for binary functions of the two ends and the middle, then
$$
 N(123456)\equiv (q+1)/4+t_{126}+t_{236}+t_{346}+t_{456}\pmod2 .
$$
Outside this space one can choose a moving position admitting both outcomes. The distinction between parities and second bits is real. At 211, with anchors $(0,1,6,59,65)$, labels 84 and 179 give **5 and 4** common pluses with all proper parities identical. The change is detected by the second bits in [the fixed-position formula](../artifacts/h-paley/parity/sixlaw.md#the-extra-class-for-a-specified-moving-position).

The proof first uses [one iterated commutator](../artifacts/h-paley/parity/higher.md) in the simultaneous action on the curves. For transitive signs, the [remaining profiles](../artifacts/h-paley/parity/anyz.md) have the same end-and-middle form from seven onward. Applying [two changes together](../artifacts/h-paley/parity/all-law.md) detects a contribution invisible to either change in isolation. Its rank exceeds the number of constraints needed to keep the proper counts fixed. The [conditional bias](../artifacts/h-paley/parity/bias.md), the absolute difference of the two parity probabilities, is at most $2^{-5},2^{-11},2^{-37},2^{-126}$ up to $o(1)$ at sizes seven through ten respectively. In particular at seven each outcome has probability at least $31/64-o(1)$.

There is a **different** seven-row fact. With the triple counts fixed, [joint equations on the second bits of quartet counts](../artifacts/h-paley/parity/seven.md) first appear on seven rows. The [cycle relation](../artifacts/h-paley/parity/cycles.md) and [converse](../artifacts/h-paley/parity/freedom.md) classify these restrictions at arbitrary fixed precision. Neither this appearance nor the disappearance of forced last parities proves a seven-row identification theorem.

## What survives degree pruning?

For each exact unsigned four-row histogram draw an edge $(c,z)$ when $(0,1,c,z)$ realizes it. Keep separate copies of the field labels at the two ends. Repeatedly remove vertices below the degree threshold and their incident edges. The conjecture asks whether a nonempty remainder at threshold **four** forces all 16 cell sizes equal over primes.

* The [original complete sweep](../artifacts/h-paley/joint-search/peeling.md) found only balanced survivors at four. The [larger slices](../artifacts/h-paley/parity/searches.md#unsigned-tests-near-balance) cover every history with at most one nonzero restored triple moment at eligible primes from 19 through 249999, as well as other specified ranges. Again all survivors at four balance. There are nonuniform survivors at **three**, including 18 edges in one history at 1307.
* [One projective orbit](../artifacts/h-paley/parity/orbits/README.md) cannot sustain degree three at a nonuniform history. Over primes, if both vectors of four varying moments are nonzero, each orbit is a [pseudoforest](../artifacts/h-paley/parity/orbits/unicycle.md). The [two-orbit analysis](../artifacts/h-paley/parity/orbits/two_orbits.md) and [the remaining case](../artifacts/h-paley/parity/orbits/single_moving.md) show that **every nonuniform prime survivor at four needs at least three orbits**, even when one vector vanishes. At 199 two formal orbits could supply 24 edges of degree four on both sides. They need opposite signs where the new parity law forces a common sign. No actual edge in this example has the proposed key.
* With the **signs fixed**, requiring support at [all five projective deletions](../artifacts/h-paley/parity/border.md), including the old border, gives a different graph. The [complete signed sweep](../artifacts/h-paley/parity/searches.md#the-signed-census) at 2582 primes below 50000 has no minimum-three survivor. With partners separated on all 15 four-subsets of six marks, two deletions leave 108 edges in six-cycles. Four or five leave none. This cannot be used to assert the unsigned implication.

Two generalizations fail. Over primes, [coarsening the five moments separately](../artifacts/h-paley/parity/precision.md) leaves dense nonuniform survivors even with strong separation and cycle tests in the stated range. Over [odd extension fields](../artifacts/h-paley/parity/extension-fields.md), independent Frobenius conjugates give exact nonuniform survivors at arbitrarily high fixed degrees and fixed separation cutoffs. A general proof for primes will need to distinguish actual equality from congruence and to account for the field.

### The smallest remaining configurations

The [two local Klein assumptions](../artifacts/h-paley/parity/orbits/klein.md#statement) restrict each vertex to at most two orbits, and require partners from one orbit there to be exchanged by a double transposition on the four fixed marks. They do **not** follow from the definition of degree pruning.

* With both moving vectors nonzero, [ten-cycles](../artifacts/h-paley/parity/orbits/many.md) need at least six orbits and 60 edges. In the six-cycle branch, existence on at most five orbits reduces to four transitive squares with prescribed triple and quartet sums, twelve distinct ratios and four distinct orbits. Among [9005 primes below 200000](../artifacts/h-paley/parity/faces.md) the equations have 21 nonuniform solutions up to square scaling. Every one repeats a ratio. At 524287 there is no solution even before checking the ratios. At 659 the construction works modulo 32 but splits into 30 exact histories.
* With one moving vector zero, the [incidence classification](../artifacts/h-paley/parity/orbits/zero_local.md) gives at least 36 edges or a 24-edge exception on three orbits. The latter reduces to $t^2+t+2=0$ and [four triple counts](../artifacts/h-paley/parity/roots.md). [The subfield argument](../artifacts/h-paley/parity/descent.md) rules out this 24-edge exception over **all nonprime fields**. The prime sweep below ten million found 20776 eligible root pairs. None passed. At 6124231 the equations hold modulo 256. This explains why a formal pass at that precision would be insufficient.

## What seven observed rows decide

The [finite identification proof](../artifacts/h-paley/parity/identification.md) gives the sharp threshold **seven** at $q=524287$ using only intersections through order four. Six finite rows fail even with full histograms. For example, after $(42961,279905,288816,470739)$ append $(0,1)$ or $(1,0)$. Within each of the 16 anchor cells the two rows have equal plus counts, hence the two opposite-sign cells have equal sizes. Swapping those rows leaves the entire histogram unchanged. Fixed distinct anchors rule out an affine explanation.

Seven rows can still fail with triples only. The proof checks both the case of an aligned triple and the case where no triple aligns. Two implementations agreed on **all 363 groups** in the latter search. This is the next order after [131072](../artifacts/h-paley/joint-search/seven.md). It does not imply seven or eight is universal.

## How the two kinds of growth enter the cost

Here $p$ is a prime congruent to three modulo four. Write $I(x)$ for the number of **finite** columns positive on $0,1,x$. Use the positive lists
$$
  A_t=\{x:\chi(x)=\chi(x-1)=1,\quad 8I(x)+7-p=t\}.
$$
For each ratio $r\ne0,1$ count $d_t(r)=|\{x\in A_t:rx\in A_t\}|$ and put $Q_h=\max_t\sum_{r\ne0,1}d_t(r)^h$. The diagonal $r=1$ is excluded.

**Decoding target.** Assume every ordered panel of $k=7$ or $8$ distinct finite rows is identified up to square-affine change. The [one-ratio argument](../artifacts/h-paley/parity/moments.md) bounds work for the initial labels by
$$
                         \widetilde O(p+Q_{k-4}).
$$
A near-linear moment bound would therefore suffice for the marked prime promise by [deterministic completion](../artifacts/h-paley/completion.md). The model charges indexed exact-real operations including setup. No near-linear bit-cost statement is implied.

The key is to count two disputed extensions **together**. Relative to any transitive triple of common marks they give one oriented pair $x,y$ on a known level. Pick the triple whose normalized pair has least entropy over possible configurations. Each additional common mark is first or last in a transitive triple with two of the chosen three. Those two marks and the disputed labels specify the ratio needed to recover the new mark. The involution $x\mapsto x/(x-1)$ exchanges the two outer ratio choices and reverses the level. Summing conditional entropies gives the third or fourth moment rather than a power of the largest branch.

One may first [assign pairs to three possible ratios](../artifacts/h-paley/parity/ratio-levels.md). Small capacity means few alternatives when those two marks are known. Only unassigned pairs then need the moment bound. The [assignment census](../artifacts/h-paley/parity/assignments.md) shows why minimum-degree pruning alone can be pessimistic.

| $p$ | Largest $A_t$ | Least capacity by peeling | Optimal capacity | Raw $Q_3$ | Raw $Q_4$ |
|---:|---:|---:|---:|---:|---:|
| 31 | 3 | 1 | 1 | 6 | 6 |
| 127 | 8 | 1 | 1 | 176 | 380 |
| 8191 | 84 | 1 | 1 | 60672 | 226644 |
| 131071 | 417 | 2 | 1 | 2748444 | 13701632 |
| 524287 | 1152 | 3 | 2 | 55208484 | 420973516 |

At 131071, peeling at one leaves 202,499 pairs but an assignment exists at one. At 524287 only the two levels $\pm232$ need two. At each of them 649,864 pairs have only 377,605 destinations. No assignment at one can avoid the deficit of 272,259.

There is a rigorous lower bound for the growth. The [class number proof](../artifacts/h-paley/parity/classes.md) gives $|A_t|=H(t^2/4-p)$ on admissible levels. At **every sufficiently large** such prime at least $p^{1/2-o(1)}$ levels have
$$
            |A_t|\ge(e^\gamma/\pi-o(1))\sqrt p\,\log\log p .
$$
This forces the maximum capacity needed, even allowing $o(p)$ unassigned pairs per level, to grow at least as $(2e^{2\gamma}/(3\pi^2)-o(1))(\log\log p)^2$. The raw $Q_h$ must reach order at least $p(\log\log p)^{2h}$. These statements concern the **first lists, ratio assignments and moments**. They imply no such growth of the required number of rows or the maximum extension list after three anchors. Polylogarithmic overhead remains compatible with all these lower bounds.

## A cyclic explanation for the smaller counts

Move the two disputed labels in a signed collision to $\infty,0$ by a square-determinant change of coordinates. The common marks become nonzero squares. On their cyclic group $D$ take $g(u)=\chi(1+u)$ and $h(u)=\chi(u-1)$ with $h(1)=-1$. [These two words](../artifacts/h-paley/parity/cyclic.md) have off-peak autocorrelations adding to $-2$. Their squared Fourier magnitudes add to $p+1$ on each nontrivial character.

The new information for decoding is at **third order**. Put $C_f(S)=\sum_{u\in D}\prod_{a\in S}f(u/a)$.

* A signed tie through four is equivalent to $C_g(S)=-1$ for every triple of common shifts. The small four-square pruning problem instead requires $C_h(S)=-1$ and additional exact equalities.
* A transitive triple passing the first test has a unique normalization $(1,a,b)$ in tournament order. Its three ratios are $a,b,b/a$, with $t=-1-C_h(1,a,b)$.
* Count how many further shifts each make all four triples pass the $g$ test, calling this number $w$. Four finite anchors require two such shifts, five require three. At [31](../artifacts/h-paley/parity/supported.md#what-the-filter-removes) two shifts pass separately and fail together.

Count only oriented pairs with $w\ge j$ at ratio $a$ on level $t$, giving $d_{t,j}(a)$. Write $Q_{h,j}=\max_t\sum_a d_{t,j}(a)^h$. With the same identification hypothesis the [sharper initial work bound](../artifacts/h-paley/parity/supported.md) is
$$
         \widetilde O(p+Q_{3,2}+[k=8]Q_{4,3}).
$$
The decoder need not build the witness table. Here the first four count columns sum over all levels. The two moments maximize over levels.

| $p$ | Oriented pairs | At least one shift | At least two | At least three | $Q_{3,2}$ | $Q_{4,3}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 8191 | 53325 | 16856 | 3040 | 364 | 303 | 46 |
| 131071 | 3622342 | 350421 | 18789 | 735 | 434 | 18 |
| 524287 | 29344715 | 1504943 | 41489 | 812 | 915 | 14 |

At 524287 the raw oriented moments are 27604242 and 210486758, half the two-direction counts. Only ten pairs across all levels have $w=4$ and none have more. These quantities differ from $\rho$ and the number of rows required. The observations do not give a uniform estimate.

## Routes and stopping tests

| Route | Prior work | Cheapest decisive check | Failure or remaining condition |
|---|---|---|---|
| Four-row arithmetic | [Supplied note and verifier](../artifacts/h-paley/parity/verification.md) | Check the point-count lift at 16-torsion and compare 47 with 31. | The uncorrected formula fails outside $7\bmod8$. Both corrected proofs pass. |
| Higher parities | [Four-row chord proof](../artifacts/h-paley/parity/chords.md) and [joint cycles](../artifacts/h-paley/parity/cycles.md) | Vary one label while fixing the proper residues. | A forced next parity at seven or above is ruled out in the fixed-precision regime. |
| Exact unsigned pruning | [Previous degree sweep](../artifacts/h-paley/joint-search/peeling.md) | Seek one nonuniform prime history of minimum degree four on both sides. | One witness disproves the implication. Degree three, coarser data and extension fields already fail. |
| Signed and separated cycles | [Whole marked configuration](../artifacts/h-paley/joint-search/whole.md) | Remove unsupported edges in all five parts and test whole cycles through each edge. | Testing consecutive pairs alone misses the three symmetric six-cycle constructions. A large residual in the [rooted test](../artifacts/h-paley/parity/rooted.md) would defeat the stronger estimate. |
| Identification | [Earlier seven-row split](../artifacts/h-paley/joint-search/seven.md) | Look for a disputed pair tying on five common anchors, then eliminate the no-alignment branch. | One inequivalent pair with the same full histogram suffices to falsify the threshold. The order 524288 passed both branches. |
| Exact higher marginals | [Packed intersections](../artifacts/h-paley/joint-search/packed.md) | Count compatible six-mark assignments, then retain exact six-mark tables. | Large [intermediate widths](../artifacts/h-paley/parity/levels.md) may preclude near-linear work even at small final width. |
| Ratio assignments | [Collision widths](../artifacts/h-paley/joint-search/width.md) and [level sizes](../artifacts/h-paley/parity/classes.md) | At 1031 inspect the 30 pairs with just 27 destinations. | Constant capacity fails asymptotically. Assignment with polylogarithmic capacity may still succeed. |
| One-ratio moments | [Three-projection recovery](../artifacts/h-paley/parity/ratio-levels.md) | Measure the tails on a true level and on the synthetic intersection at 4091. | The synthetic set defeats arguments using only size and signs. A large raw moment still allows a small residual after assignment. |

## Exact next step

For the decoder first try to bound [the cyclic sum](../artifacts/h-paley/parity/cyclic.md#how-to-measure-it) $R_2=\sum w(w-1)$ by $\widetilde O(p)$, using $w=|S_i\cap S_j\cap(i+S_{j-i})|$ for the actual shifts of $g$. At 524287 the sum over all levels is 86286. A bound per level already suffices for the seven-row search. At eight rows add $R_3=\sum w(w-1)(w-2)$, measured at 5052. The estimated work remains conditional on identification.

In parallel try the **filtered ratio tail**. At each actual $A_t$ and dyadic $u=1,2,4,\ldots$ bound
$$
       |\{r\ne0,1:d_{t,h-1}(r)\ge u\}|\ \le\ \widetilde O(p/u^h).
$$
Take $h=3$ first. Summing the dyadic ranges gives exactly the sufficient scale for seven rows. Markov gives the reverse implication up to logarithms. The bound is automatic for polylogarithmic $u$ and is only needed up to $|A_t|$. One can now exploit both the trace equality and the extra shifts. A set with the right cardinality and quadratic signs can fail by a power of $p$. If the unassigned version is used, count the oriented residual at both signs of $t$.

In parallel retain the exact prime pruning question. A nonuniform six-cycle at 4663 already survives a pairwise separation check. Normalize the nine points of this cycle by [the recorded involution](../artifacts/h-paley/parity/searches.md#the-remaining-six-cycles), then check whether *all* cycles through a proposed edge must suffer a whole-configuration coincidence. The [rooted estimate](../artifacts/h-paley/parity/rooted.md) states the separation and earlier-set budget that would let such failures be charged to the search. This is a different sufficient route, independent of a universal degree-four theorem.

## Resume and verify

The default checks use Python and a C++17 compiler. The workflow selects Python 3.12. Run the commands below from the repository root. The large surveys and identification reruns are independent optional passes. The [evidence ledger](../artifacts/h-paley/parity/verification.md) lists the actual runs, input hashes, independent checks and limits.

~~~sh
python3 -B artifacts/h-paley/parity/replay.py --full
ruby scripts/build_map.rb --check
~~~

To repeat the large local computations separately, use `--survey` and `--identification` in place of `--full`. The first repeats the specified field ranges. The second repeats the two large seven-row implementations. The stored [363 groups](../artifacts/h-paley/parity/buckets.txt) and [output digests](../artifacts/h-paley/parity/digests.txt) allow shorter checks. There are no random inputs in these replay commands.

From `lean` with the pinned toolchain run

~~~sh
lake --wfail build WalshSigns.PaleyParity WalshSigns.PaleyWords
lake env lean -DwarningAsError=true CheckPaleyParityAxioms.lean
~~~

## Research records

| Topic | Result | Review |
|---|---|---|
| Four-row parity and Lean | [Result](../records/270d9374-ac40-46a3-87b6-8b599893bc86.md) | [Review](../records/02006a3c-a55e-4cab-a7fa-881a913254b6.md) |
| Cycle relations and converse | [Result](../records/c2a3b6c3-0707-4f40-90c3-e42aad8843c3.md) | [Review](../records/355aa4ed-2c6b-4365-a4dc-585e86ebe25a.md) |
| Five rows | [Result](../records/abbb179c-f442-4f1d-9c90-5aac6eae1b9e.md) | [Review](../records/b0230974-fe9b-4966-b668-a474e59a72f7.md) |
| Six rows | [Result](../records/7da176bc-20a5-423d-9559-4f501b7a7703.md) | [Review](../records/de9b3ee8-eca3-47a6-89d4-db51d5062bd7.md) |
| All higher orders | [Result](../records/b5b5cffa-b1fd-4609-a6ec-0db3e97935d7.md) | [Review](../records/b4b52385-548e-458d-a890-e3a803262092.md) |
| Unsigned projective orbits | [Result](../records/c5463983-1cd1-40cf-b0e3-c2ae2f83c9ee.md) | [Review](../records/92c8835f-c996-431c-a827-3939bb13a300.md) |
| Exact searches and scope | [Result](../records/4b8962a4-31be-4fe6-aa85-9b0cd0285a8c.md) | [Review](../records/7523aaee-4e82-4b10-8f5b-474c4c5c2e52.md) |
| Border and small signed families | [Result](../records/de4ff3f5-f2a1-48d2-95fe-f4d0529cb963.md) | [Review](../records/1ee6da0e-9dd6-4b71-a696-d6d2d5f1269d.md) |
| Separated cycles and incidence | [Result](../records/181486e3-409a-4c2b-b757-6ea1d8aafe8d.md) | [Review](../records/4230bda6-e862-4084-b489-dc361ad7c228.md) |
| Larger marginals and assignments | [Result](../records/8186ea0a-b6ca-4e82-a898-8f8bf821afb9.md) | [Review](../records/21390465-b10a-4f96-a380-63bde841345a.md) |
| Class numbers and growth | [Result](../records/c459ed91-02a9-41f3-92cb-9fe5ee99527a.md) | [Review](../records/2ec4d579-e305-414e-8fad-42baba9369b5.md) |
| One-ratio moments | [Result](../records/828e0c3e-4e9b-4af6-9848-b1c908a8b869.md) | [Review](../records/6647cc00-76d7-42f8-959a-4ee6e28fa888.md) |
| Identification at 524288 | [Result](../records/47434ea0-8122-4ae3-a580-3ce82a18bb3d.md) | [Review](../records/b4d809cb-f507-40a8-b54d-f8f097fc85af.md) |
| Witness counts and cyclic words | [Result](../records/66881a6a-0c57-4b69-b46f-bcde72e70929.md) | [Review](../records/770e1a44-6dc2-42f2-9998-deaec6f39d3d.md) |
| Four squares and five-letter cycles | [Result](../records/c787fc53-4573-4e1f-a3b8-59842a0cb984.md) | [Review](../records/e6855390-5a45-463a-8fb3-dffaeb2dba1f.md) |
| The 24-edge exception | [Result](../records/7c0b519f-77f3-42a9-819f-8915067618cc.md) | [Review](../records/c57feca2-fde6-4f6c-9cab-078b2c3d4819.md) |
