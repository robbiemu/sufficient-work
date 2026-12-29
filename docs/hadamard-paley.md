# Paley checkpoint · when eight rows suffice

**[Next checkpoint](hadamard-branching.md)** covers seven rows at order 131072, exact collision counts through core size 524287, and the strengthened search criterion using all 70 four-point invariants.

**Full patterns need 8, 8 and 7 rows at orders 32, 128 and 8192. Triple counts alone need 8, 8 and 8.** These are sharp worst-case thresholds for identifying the labels of the observed rows. The [order-128 question](hadamard-circulant.md#exact-next-step) is settled. The thresholds do not establish constant or double-logarithmic growth. [HS](../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) and [H](../investigation/15d93018-1e73-431d-bac2-851c9bfe3fc3.md) remain open.

## What we know and what we read

Start with a marked border and an exact Paley core of prime size $q\equiv3\bmod4$ in a Hadamard matrix of order $d=q+1$. After making the border positive, the entry at row $r$, column $j$ is positive exactly when $j-r$ is a nonzero square modulo $q$. The word is known. The physical rows and columns have independent unknown orders. A panel consists of distinct observed core rows read across all $q$ columns. These results use the supplied table and require no assumption about the AIRR theorem.

A full histogram counts occurrences of each column sign pattern. The smaller statistic $T$ counts common pluses on each triple of observed rows. Both ignore the hidden column order. A simultaneous translation and multiplication by a nonzero square on both axes preserves the template. We identify ordered row labels up to this symmetry.

| Sharp worst case | Order 32 | Order 128 | Order 8192 |
| --- | ---: | ---: | ---: |
| [Rows to identify themselves by full patterns](../artifacts/h-paley/joint.md) | 8 | 8 | 7 |
| [Rows to identify themselves by triples alone](../artifacts/h-paley/triples.md) | 8 | 8 | 8 |
| [Already labeled anchors needed to distinguish one more row by full counts](../artifacts/h-paley/local-counts.md) | 5 | 4 | 5 |
| Already labeled anchors needed by triples alone | 5 | 6 | 6 |
| Largest list for a new row given three labels and three triple counts | 5 | 5 | 6 |

## What changed at order 128

**What breaks at seven.** At 127, compare $(0,1,8,19,107,25,94)$ with $(0,1,8,107,19,94,25)$. The pattern counts agree, so the entire seven-row input can be identical. Any affine change fixing 0 and 1 is the identity. The ambiguity exchanges two pairs of labels. In fact the six nonzero labels are two orbits of multiplication by 19. Reflecting the two cycles gives this example. Up to the stated equivalences, all ambiguous sevens come from this reflection or its negative. [Seven signed sums](../artifacts/h-paley/algebra.md#when-two-three-cycles-admit-a-reflection) characterize this mechanism at general primes with an order-three subgroup.

**What resolves it.** The seven rows give 49 unique column patterns in each example. Each such column can be located physically. There are two possible explanations of the seven rows and 120 possible labels left for any designated eighth row. Eight binary answers are necessary to distinguish 240 outputs. [Splitting those possibilities](../artifacts/h-paley/eighth.md) as evenly as possible on individual unique columns achieves eight. This is a sharp bound conditional on seeing one of the ambiguous sevens. If starting with eight complete rows, just counting the common pluses on all 56 triples already identifies their labels.

**Why column counts were a separate question.** The order-32 majority shortcut fails at 128. In the worst example only [43 columns](../artifacts/h-paley/singletons.md) are individually identified and 42 pairs remain tied. Yet every two unseen rows differ on [at least 12](../artifacts/h-paley/centered.md) of those 43 columns. That permits deterministic completion. Even an absence of individual labels can be overcome. On the four correct labels $0,1,2,3$ at 127, every column pattern repeats, but the 123 possible new rows have distinct counts within the pattern classes. [Testing entire classes](../artifacts/h-paley/completion.md) then suffices.

## Why growth could be slow

**One exchange.** Normalize the labels we want to exchange to $0,1$. A fixed pair $i,j$ is compatible with that exchange when $T(0,i,j)=T(1,i,j)$. Five fixed labels must pass ten comparisons for a seven-row ambiguity. Six must pass fifteen for an eight-row ambiguity. The [tie graph calculation](../artifacts/h-paley/growth.md) proves that the fraction of pairs passing is $q^{-1/2}$ up to logarithmic factors. Treating different edges as independent gives $q^{s(5-s)/4+o(1)}$ expected sets of $s$ fixed labels. The change of sign at five gives a reason to look for a constant threshold.

This independence assumption is only a model. At core 131071 it predicts 36.76 five-sets, and the exact count is 36. At 524287 the prediction was 44.45 and the exact count is 45. At 127 it predicts 13.85 and we find five. One exchange also misses matchings that move several pairs or change the row set. Larger graph checks therefore give lower bounds on the triple threshold only.

**An exact change at 8192.** [Neither order-128 reflection survives](../artifacts/h-paley/reflections.md). There are 22 types of ambiguous six-row panels and no ambiguous seven under full counts. For one explanation take zero and the five powers of an element of order five. Every binary pentagon is a rotation of its reversal, so these six rows cannot distinguish reflection. This accounts for two of the 22 types. Altogether only 306 six-sets containing $0,1$ are ambiguous out of 187,238,000,244,751. Randomly sampling rows is poorly suited to finding these examples.

Seven rows can still tie on triples. The five fixed labels $144,3381,6565,7145,7961$ permit exchanging $0,1$ by triples, yet the all-plus block on those anchors contains 135 pluses on one disputed row and 127 on the other. Even **all** four-way counts fail on two other classes. [One adaptively chosen five-way count](../artifacts/h-paley/triples.md#one-adaptive-count-or-seven-fixed-counts) suffices after the triples. Seven fixed five-way counts are optimal if chosen before seeing the data. These are statistics of the same seven rows, without further reads.

**A dimension-independent result.** Let $q=2^p-1$ be prime with $p\ge7$. If both panels are affine copies of the [powers of two](../artifacts/h-paley/mersenne.md), full pattern equality forces the matching to be square-affine. This still holds if both include an unmarked center. Inverting column labels cancels the contribution of off-diagonal columns to a signed difference of counts. What remains reveals the orbit of a diagonal pattern, which constrains the possible permutations. The argument treats one logarithmic-size family. At the non-Mersenne prime 463 even eight rows can be ambiguous.

## From panels to a mask

With a marked border, undoing unknown sign changes costs $2q+1$ reads. [The adaptive algorithm](../artifacts/h-paley/probes.md) recovers the entire signed table at order 128 using at most **2,193 of 16,384** entries, including the border. A binary decision tree needs at least **1,661** for exact table recovery. At 32 the corresponding bounds are 280 and 398. The lower bound does not apply to a mask algorithm that avoids reconstruction. [Lean](../artifacts/h-paley/verification.md#lean-check) checks the split inequalities. The finite search and accounting are separate.

**Why double-logarithmic growth would help.** Let $k$ be a known number of whole rows guaranteed to identify their own labels by full counts. Let $\rho$ be the largest list of possible new labels after the three triple tests with three given labels. [The initial decoder](../artifacts/h-paley/decoder.md) reduces each new position to a list of at most $\widetilde O(\sqrt q)$ labels using the first two positions. The third label shortens these lists. With $k=O(\log\log q)$ and $\rho$ polylogarithmic, the number of survivors is at most $q^{1/2+o(1)}$.

Now there are only $2^k$ possible column words. [One batch comparison](../artifacts/h-paley/batch.md) checks all $M$ proposed labelings in $\widetilde O(q+M2^k)$ arithmetic work. This avoids a complete template scan per candidate. It uses exact large registers and charges for constructing and decoding them. If $\rho$ is bounded, even a small constant times $\log q$ rows can work.

Once the first labels are known, [deterministic completion](../artifacts/h-paley/completion.md) recovers both orders in another $\widetilde O(q)$, even without singleton columns. The [circuit theorem](../drafts/shared-signs-from-a-table-or-circuit-v3.tex) then supplies the deterministic shared mask for this family in $\widetilde O(md)$ operations including setup. The outstanding assumptions are the bound on the identifying size and the bound on branching.

## Which routes survived?

| Starting point | Cheapest check | Limitation or outcome |
| --- | --- | --- |
| [Order-32 extension histograms](../artifacts/h-circulant/permuted-core.md) | Count single-row overlaps first. | At 127 two competing triples can match 85 extra rows separately. Jointly they match at most four. |
| [Triple counts](../artifacts/h-paley/rigidity.md) | Look for a fifth compatible addition to two inequivalent triples. | None survives at any of the three orders. Triple counts can still accept false seven-row matches. |
| [Unique column patterns](../artifacts/h-paley/singletons.md) | Try the 43-singleton witness. | Majority fails. The actual pair distances permit completion. |
| [Block queries and weights](../artifacts/h-paley/completion.md) | Start with zero singleton columns and the four labels above. | Works if extension counts distinguish the unused rows. Three labels can collide. |
| [Quartic correlations](../artifacts/h-paley/algebra.md) | Bound the second moment of colliding pairs. | Gives a square-root sufficient number of **aligned** anchors. It does not align two panels. |
| [Other cyclic words](../artifacts/h-paley/other-cores.md) | Permute one coordinate at order 64 and try to extend the matching to row 42. | In a family of exact cyclic cores a linear number of whole rows can remain ambiguous even when every column pattern is unique. This defeats universal whole-row recovery. |
| [Single-core timings](../artifacts/h-paley/timing.md) | Compare identical outputs on 17,862,020 panels. | The srvmini3 median was 1.345 seconds and the Spark idle-priority CPU median was 2.268 seconds. No GPU implementation was timed. |
| [Powers of two](../artifacts/h-paley/mersenne.md) | Test diagonal signs and the slope of a reversal. | The diagonal alone fails at exponent seven. Triple counts resolve that case. |
| [Cofactor comparison](../artifacts/h-paley/batch.md) | Use both a true tie and one seen only by triples. | Full counts remove the false match. Candidate generation can still dominate. |

## Exact next step

At $q=131071$, any competing labelings on eight rows with identical triples must either be equivalent or have [at most three aligned labels](../artifacts/h-paley/growth.md#four-aligned-positions-at-131071) under **every** square-affine change. With four aligned labels the only possible remaining move is a double swap. All 1,542 normalized candidates fail a triple involving both pairs. At $q=524287$ the current bound is four aligned labels. The [two-cycle exchange](../artifacts/h-paley/inversion.md) that explains two order-8192 exceptions fails at both larger sizes.

Next test **three aligned labels** at $q=131071$. Normalize their unordered triple to $0,1,a$ with $R(a)=a$ using the [minimum-rank rule](../artifacts/h-paley/triples.md#start-at-a-disagreement-of-minimum-rank). For every other label $z$ group the labels by
$$
             (T(0,1,z),\,T(0,a,z),\,T(1,a,z)).
$$
Take every directed pair of distinct labels from a common group as a possible disagreement. Look for five such pairs, with no repeated left or repeated right label, checking each new triple against the existing matching. A survivor refutes eight for triples. Compare full histograms before drawing any conclusion for whole rows. If none survive, at most two positions can align in an inequivalent match. The cases with fewer aligned positions are separate.

## Replay and records

Use `python3 -B artifacts/h-paley/replay.py` for the quick checks or append `--full` for the two large panel enumerations and complete order-128 column sweeps. The [verification guide](../artifacts/h-paley/verification.md) lists the larger separate graph command, Lean scope and what fresh reviewers checked. The working files are based on `f01269e9` and identified by SHA-256 in the records below.

| Question | Evidence | Check |
| --- | --- | --- |
| Full panels and the eighth row | [Result](../records/39e02f56-7094-4cce-ae0a-4003ab87caf1.md) | [Review](../records/f563b30b-f289-4cc2-8dd5-cae988ebff13.md) |
| Singletons and distances | [Result](../records/9670f529-5a27-4e6f-887d-db6bc058382f.md) | [Review](../records/612735c0-c0bd-4d15-ad2d-45535261d878.md) |
| Completion from labeled anchors | [Result](../records/447bb300-ca65-47a0-9e17-8bcebf731b6d.md) | [Review](../records/b2edc005-d590-4fcd-ac6a-3c36234cd08c.md) |
| Batch decoding and growth | [Result](../records/ab0fd666-1267-4b91-83bf-03a8bed289db.md) | [Review](../records/311ebc64-cf4f-4990-be11-4f0445682d64.md) |
| Read bounds and Lean | [Result](../records/2e856b4a-b027-46f9-beaa-8f52db631449.md) | [Review](../records/44592314-80a1-4527-8b1a-9cdec9ddde6b.md) |
| Powers of two and reflection | [Result](../records/cf4ed5b3-50e8-4cc7-9ce0-7f353c5efff5.md) | [Review](../records/715f121c-9a16-4f4c-9984-3962eecb7b93.md) |
| Other cyclic words | [Result](../records/5d63902b-d65b-4ea1-b039-e6bac85ac51d.md) | [Review](../records/83c7ee83-cfec-4481-ae53-452113837f74.md) |
| Triple counts and the tie graph | [Result](../records/a18d2d83-7a64-4bab-a792-b8f25a2cc11f.md) | [Review](../records/bd83bc58-4139-40df-8b89-145787a844b8.md) |
| CPU timings | [Result](../records/08465113-c11f-4c42-9a1c-028a4d1341ae.md) | [Review](../records/479fa81e-e9b0-4136-b9e0-4975192d0d31.md) |
