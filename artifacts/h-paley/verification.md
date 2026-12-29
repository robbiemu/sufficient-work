# Paley replays and independent checks

Base `f01269e9b1b8ebae9712ad309817db0974443ef3` in an isolated worktree on srvmini3. The [checkpoint](../../docs/hadamard-paley.md) links the result and review records. The evidence is identified by SHA-256 in those records. The base alone does not include the new files. [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) retains its original criterion.

The agent catalog offered `gpt-6.3-astra` at the requested efforts. Launches explicitly selected this model, with Medium for orientation, High for implementation and experiments, and Max for difficult proofs and independent review. The status view supplies no separate attestation of the serving backend. The reviews below are AI checks in fresh contexts. They are separate from editorial adoption.

## Reproduce locally

Use Python 3.10 or later and a C++17 compiler. The scripts need no third-party Python modules, downloads, inference services or accelerator. Run from the checkout root.

~~~sh
python3 -B artifacts/h-paley/replay.py
python3 -B artifacts/h-paley/replay.py --full
~~~

The quick run checks the full order-128 rigidity search, both label decoders, small distance examples, the no-singleton fixture, the scalar-read recurrence, the two reflection calculations, the cyclic counterexamples and the timing receipt. It compiles in a temporary directory, samples the eight-row column census, and runs the local list and clique checks through core 8191. It does not rerun a remote benchmark.

The full run also tests the inversion identities and the exchange of two order-three cycles. It compares all shared singleton histograms at orders 32 and 128, repeats the two large panel searches at order 8192, checks every exceptional class and evaluates the one-pair graph through order 131072. For the largest, narrower calculation use the separate command in [the growth note](growth.md#replay). The large searches are sequential in the runner. The integer checks used Python 3.15.2 and 3.12.16 and Apple clang 21.0.0. For the separate Spark sample see [the timing record](timing.md).

## Review boundaries

* [Row labels at 32 and 128](rigidity.md). An independent implementation used Euler's criterion and direct intersections to check every extension count, including all 71 eligible fifth additions at 127. It compared the entire set of normalized seven-row exceptions. The [eighth-row review](eighth.md) followed the decision trees over 2,903,040 paths across all reorderings of the four seeds. Its lower bound asks for both the orientation and a designated new label.
* [Full panels at 8192](joint.md). A separate C++ search used ordered starts without the weighting trick, translation-only triple lookups, eight extension counts per start, a graph of five-row compatibilities and direct full patterns. Its exact depth counts and the expanded set of six-row matches agreed. Independent canonicalization confirmed all 22 classes, including both pentagons. At this order the full threshold is seven.
* [Triple counts at 8192](triples.md). Independent centering at the field mean, all square scalars and all $42\cdot7!$ position assignments reproduced the classes and number of explanations. Every proposed collection of six queries among the 56 relevant four- and five-way counts misses a case even on the restricted family with identical larger counts. The seven intervals succeed. An independent test of the short graph argument compared all 128 subset counts on each of its three witnesses. A second search using a different order of disagreements found the same 41 classes. A count is a statistic taken over all columns.
* [Local multiplicities](local-counts.md). A different search fixed two anchors instead of the two disputed labels. Direct translated intersections confirmed the largest lists $318,6,2,2,1$ and the first unique full profile at five anchors. The [larger graph censuses](growth.md) start with a single exchanged pair. An independent implementation generated the edges in the opposite direction with exact convolution and forward-neighbor intersections. It reproduced all clique counts through core 524287. A separate check of the five-anchor images compared centered sets and direct column counts. There are 360 and 450 distinct images at the two largest cores. At 131071 another reviewer enumerated 5,128,986 groups of four anchors with a single tie and 1,542 with two. Direct bit intersections on every double group excluded the two simultaneous swaps. The independent-edge estimates have no role in the proof of any threshold.
* [Columns](singletons.md). All six output digests reproduced. A separate reviewer checked the [centered search](centered.md) with direct sign masks and an independent count of attainable moments. The two programs count different representatives and agree after normalization. They use no common hidden input or random samples in the full sweeps.
* [Completion](completion.md). Independent no-singleton experiments on 43, 127 and 251 exercised the dyadic scale selection and the weighted tests. The proof review covered exact registers, block costs, the candidate row count and the distinction between learned and given labels.
* [Triple lookup](decoder.md) and [batch comparison](batch.md). The first-list review checked the cited Hasse interval and Lenstra class-count estimate, the diagonal corrections and the affine choices of two roots. Direct evaluation checked 13,744 normalized triples at primes below 401. The batch review checked the cofactor identity and the costs of the comparison-based remainder tree. Independent replays compared 139,032 decisions on small normalized panels and 1,971 binary-template cases, including negative differences. Neither check establishes uniform bounds on panel size or branching.
* [Reads](probes.md). A bottom-up dynamic program matched the two worst-case upper bounds. An earlier replay left one border sign to be read by validation. The corrected [decoder](decode.py) reads the entire marked border before recovery. The reported totals held before checking against the hidden orders, with no further reads during validation. The cost is for exact table recovery, a stronger output than the HS mask.
* [Symmetries](algebra.md). The proof check covered the quartic change of variables, diagonal contributions and collision moments. Direct masks checked the seven signed sums and the cyclic reversal convention. A second implementation tested [all 16,374 choices](reflections.md) at 8191 by histograms and by all 35 triples. The three successive filters leave 206, 3, 0 positive-scale candidates and 190, 1, 0 negative-scale candidates.
* [Exchange of two cycles](inversion.md). Direct intersections for both signs reproduced the passing cosets through 524287. The fourth-moment implication concerns even moments on the nonzero row set only. For the example at 8191, adjoining zero to the distinguishing five rows yields a differing sixth moment, as the center identity predicts.
* [Powers of two](mersenne.md). Separate reviews checked the character reciprocity, diagonal cancellation, normalizer, unmarked-center argument and the order-128 endpoint. Exhaustive triple-compatible permutations at exponents 7, 13, 17 and 19 gave just rotations within each sign and none between signs. At the non-Mersenne prime 463 direct enumeration confirmed the eight-row equality, with 206 distinct column words. The theorem requires both row sets to have the promised form.
* [Other cyclic cores](other-cores.md). An independent reconstruction compared the vector and cyclic descriptions and checked the panel permutations at core sizes 63 and 511. The conclusion about quadratic reads is confined to the deterministic whole-row strategy.
* [Timing](timing.md). An independent enumeration of the two branches gave 9,078,630 and 8,783,390 leaves. The same outputs and the medians in the receipt reproduced. Local recompilation and a second timing cannot independently authenticate the original elapsed times. GPU throughput and service latency were not measured.

## Lean check

The [formal file](../../lean/WalshSigns/Research/PaleySplit.lean) targets `WalshSigns.PaleySplit.greedy_split` with `distance_bound` and `gram_energy`. The checks used Lean 4.36.0 and Mathlib `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. From the checkout root, after the project's dependency setup, run

~~~sh
cd lean
lake --wfail build WalshSigns.Research.PaleySplit
lake env lean -j1 -DwarningAsError=true CheckPaleyAxioms.lean
~~~

**Accuracy.** The used coordinates have size $t+1$ including the marked border. The free ones have size $s-t$. The theorem gives the energy restriction and both inequalities (1) of the [probe recurrence](probes.md#bounding-a-decision-tree-without-listing-permutations) on a maximizing free coordinate. Rows `++++` and `++--` attain equality at $d=4,n=2,s=3,t=1,\delta=2$. The recurrence charges one probe and rejects $t=2$.

**Correctness.** The build and [axiom audit](../../lean/CheckPaleyAxioms.lean) passed. The audit checks six declarations. The public theorems depend only on `propext`, `Classical.choice` and `Quot.sound`. No native evaluation or custom axioms are used.

**Elegance and scope.** Finite integer sums keep rounding separate. The cut and ordered-pair identities are reusable. Existence of a useful test, inheritance of the bounds, the panel searches, the numerical recurrence and the HS implication remain written or computational steps.
