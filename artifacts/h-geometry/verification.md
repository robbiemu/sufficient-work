# Checking the Hadamard geometry results

[Checkpoint and route ledger](../../docs/hadamard-geometry.md) · [First round and source pins](../h-followup/verification.md)

Base revision `f01269e9b1b8ebae9712ad309817db0974443ef3`. The result records give SHA-256 digests of the added evidence. Checks ran on 28 December 2026 on srvmini3 in an isolated worktree. The numerical experiment uses local CPU arrays. No model inference, service operation or training is part of these checks.

## Reproduce

From the root, use Python with its standard library. We ran all 26 scripts with both 3.15.2 and 3.12.16. The scripts include their own inputs or seeds and assertions. Each linked argument explains the substitutions used at small sizes.

```sh
set -e
for test in pairs box blocks sampler offsets coarse noisy amplification \
            stages routes flags chain shuffle adapt adapt_mask suffix \
            field twobatch multicoset dense twins directions scores orbits \
            combined spread
do
  python3 -B "artifacts/h-geometry/$test.py"
done
python3 -B artifacts/kh-sprint-2026-12-19/h1/circuit_check.py
```

The circuit regression used 3.15.2. The following two additional scripts used Python 3.12.16 and NumPy 2.5.4. The existing CI workflow specifies NumPy 2.5.5. That version was not available in the local cache.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B artifacts/h-geometry/layer.py
python3 -B artifacts/h-geometry/bank.py --check
```

All commands passed. The bank check verifies a frozen fit, including the candidate scores and masks. For a separate timed trial use the [fit and replay commands](bank.md#frozen-cpu-comparison) with a new path. The [plan](bank-plan.md) was written before fitting, with no independent timestamp. Preserve the archived [receipt](fit.json) at SHA-256 `9ff314d88055ac24359b8377dd9cc29b31644804f54ec0018bb6479ef9379376`.

## Lean correspondence

From `lean/` use Lean 4.36.0, the pinned manifest including Mathlib `fc4f59e577feb1a4956671bc04ac18aaaf8cd842` and the cached dependencies described in the [first verification](../h-followup/verification.md#lean). We built the new modules from their sources and replayed the three targets together. Lake reported differences in remote URL spelling on cached dependencies. The project manifest and toolchain are unchanged.

```sh
export LEAN_NUM_THREADS=1
lake --wfail build WalshSigns.Research.CoreDistance \
  WalshSigns.Research.FlatTemplates WalshSigns.Research.BlockRanges
lake env lean -j1 -DwarningAsError=true WalshSigns/Research/FlatTemplates.lean
lake env lean -j1 -DwarningAsError=true WalshSigns/Research/BlockRanges.lean
```

The build and direct checks passed. Each file prints its own declaration axioms. Only `propext` and `Quot.sound` occur for `branch_pi`. The seven others also use `Classical.choice`. There is no custom axiom, `sorryAx` or native evaluation premise in those reports.

| Source and namespace | Checked statement | Scope of the written argument |
| --- | --- | --- |
| [CoreDistance](../../lean/WalshSigns/Research/CoreDistance.lean) · `WalshSigns.CoreDistance` | `localized_distance` gives the marked-row comparison. | [The first verification](../h-followup/verification.md#lean) distinguishes this from the external file and the exact edit count. |
| [FlatTemplates](../../lean/WalshSigns/Research/FlatTemplates.lean) · `WalshSigns.FlatTemplates` | `rectangle_response` proves zero response off a saturated rectangle. `orient_sign` and `oriented_response` give the sign and the oriented sum. `representative_flat` gives the peak for the representative assignment. | [Finding the groups](blocks.md), [choosing tensor signs](coarse.md) and costs use written proofs. |
| [BlockRanges](../../lean/WalshSigns/Research/BlockRanges.lean) · `WalshSigns.BlockRanges` | `branch_pi` preserves the product of possible inputs after a read. `leaf_bound` charges the varying blocks. `direct_sum` proves the abstract first inequality of [the reduction](amplification.md#the-direct-sum) with separated responses. | The identification of Hadamard probes, integer parity, numerical choice of block count, digit reduction and subsequent lower bounds are written proofs. |

The separate Lean reviews supported all three criteria in the [project guide](../../docs/lean-formalization.md#local-review). For accuracy the hypotheses match the indicated steps. For correctness the declarations compile and report the above axioms. For readability the arguments factor through rectangle support and orientation, or transcript restriction and the leaf estimate, in the order used in the text.

For a tight direct-sum example take three blocks, one coordinate each, $f(x,u)=xu$ for signs and $q=L=1$. Read $x_1,x_2$ and return $(x_1,-x_2,1)$. The absolute sum is one, meeting $(3-1)q=2$ reads. At one block $f(x,u)=xu/2$ gives a zero-read guarantee at $L=1/2$ despite $q=1$ because separation by two fails. Two blocks constrained to have identical $x$ can also cancel without a read, outside the independence hypothesis.

## Review method

The model catalog listed `gpt-6.3-astra` and the subagent launch requests explicitly selected it. The accepted effort levels were Medium for orientation and triage, High for implementation and experiments, and Max for hard proof work and independent reviews. Status reports do not independently attest the runtime model. The reviewers used fresh contexts from the same model family. No human review is implied.

The reviews checked particular statements, revisions and replay inputs against [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) or [H2](../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md). We incorporated qualifications about assumptions, address generation, the order of reads and accounting. The notes below separate the archived tests from additional independent spot checks. The larger proofs use their cited lemmas, including the [rank maps](../kh-sprint-2026-12-19/h1/dispersers.md) and [charged circuit selector](../kh-sprint-2026-12-19/h1/circuit.md). The replays do not execute their full asymptotic constructions. Finite schedules, explicit enumeration and high-precision comparisons check individual steps. They do not establish the asymptotic bounds.

## Independent checks by result

### Pairing, geometry and rounding

* [Pairs](pairs.md) and [the orthogonal box](box.md). Separate checks of the width-32 Walsh cycles and hidden permutations tested both arbitrary and table-dependent ratios. The Parseval obstruction covers the powers from 8 to 1,024. The same numerical cap no longer fails that test at 2,048. The moment bound, the improved clipping estimate and the width-256 optimum of four further changes survived review.
* [Shared disks](disks.md). Review checked the [Pinelis inequality](https://emis.de/ft/42952#page=3), the circle fraction, the seven-mask obstruction and the distinction between equality and the tail budget. At $t=16$ the sufficient failure bound is about $0.977$. The equality test with $d=4$, base ten, gave counts $0,0,0,48$ at one through four masks.
* [Fourier rounding](rounding.md). Review checked the positive floor, the discrete approximation and starting constants below $0.67$ and $0.58$. A 64-vertex numerical evaluation including zero and large factors had maximum absolute error below $3\cdot10^{-16}$ in the checked identity. The general algorithm is a written exact-real construction. Neither this calculation nor the charged circuit regression is an implementation of the entire walk.

### Flat and weighted blocks

* [Grid masks](blocks.md) and [the sampler](sampler.md). Review enumerated 768 order-four tables and 4,608 starting choices. Additional odd-multiplicity samplings and the order-16 example checked the distinction between 2,144 distinct cells and 8,016 scheduled reads. The halving proof uses the later sampler statement cited there, with its accuracy parameters. The finite replay does not implement that external construction.
* [Exceptional blocks](exceptional.md). At width 256 a separate 120-digit calculation agreed with the weighted orientation decisions on the fixture, reducing peak 160 to 52. A separate check of the removal rule tested 6,651 banks, including different deletion orders. The numerical example uses dense conditional expectations. The stated fast time uses the weighted circuit proof.
* [Unseeded](unseeded.md) and [coarse](coarse.md) recovery. At inner order 16 the two product sets in the independent example had 27 elements each and were disjoint. The reference comparison had 120 distinct products. Additional scrambled grids through inner order 32 and 62,083 multiset comparisons tested the two cut rules. The large, adversarially aligned excess case is open.
* [Local splitting](local.md), [fixed errors](robust.md) and [growing errors](growing.md). A reviewer checked 913 adaptive steps over 75,135 completions. At $t=8,e=1$ two partitions fit the same data. At $t=16$ row exchanges attain peak 24. The four-wise check covers 6,560 nonzero differences. Additional projections and a transposed-pass counterexample confirmed the separate error assumptions.

### What the output forces a selector to learn

* [Ranges](ranges.md), [amplification](amplification.md) and [bounded products](rowwise.md). Review checked the fourth moment and the difference between varying blocks and varying rows. The replay covers 41 transcript cells, 42,025 two-block checks and 9,604 plus 20,736 signed-digit histories. An independent decision-tree calculation over the 768 order-four Hadamards gave depths $0,4,6,7,4$ for freely chosen signs versus $0,4,7,9,9$ for prescribed subset signs at support sizes zero through four. At width 64 the two scores were about $0.767$ and $2.056$ despite matching designated products. The product obstruction is restricted to the specified access models.
* [Rank](rank-tail.md) and [exact products](product-lower.md). Review checked the tail counting, trace ratio $1089/1700$, entropy step, 65,536 splits at order 256 and 576 small crossings. The exact subset argument alone would lose a logarithm when removing the choice of signs.
* [Free sign choices](signed-lower.md), [a prescribed half](half.md) and [matching recovery](routes.md). Separate reviews checked the two-bit simulation, opposite prefix and suffix orders, rank tests, common transcript and the union over every signing. The repeated-digit control can invalidate the unique path. Tests included 262,144 small controls, 6,144 signed trees, 294,912 grids and all 4,096 small two-stage histories. Omitting the intermediate signs failed on 3,840 histories. The upper match is in scalar probes on the stated family with public layout.
* [Spread](spread.md) and [other densities](density.md). One review checked 100,840 joint laws of denominator four modulo 32. Another checked the choice of parameters, projection onto reported slices, heavy coordinates and perturbation separation. The checks included $6^4$ small vectors with 225 rectangles each. The all-zero vector loses the distinguishing tests. The all-ones input is excluded from the claimed extension.
* [Private wiring](wiring.md). Review confirmed the need to recover path endpoints or to allow independent sign decorations. A sign-only protocol can violate the edge count without that condition. This is a bound on the method of proof.

### Finding stages with hidden labels

* [Binary stages](flags.md) and [larger blocks](chain.md). Review included 6,144 three-bit splits, 84 six-bit splits, 42 banks and 726 visited nodes. A separate check found all 15 nontrivial one-dimensional Walsh splits at width 16 and tested incomparable successful splits. Order eight shows a local block with no compatible one-bit split. The recovered chain need not equal the hidden one.
* [Arbitrary column order](shuffle.md) and [adaptive tests](adapt.md). Independent probes included 210 additional signed examples, 7,445 recursive nodes and 18,016 row exchanges. The width-512 swap example has unique directions 7 and 56. The 32,768-wide product fixture checks independent row ranges. The [suffix replay](suffix.py) checks 16 completions and 128 shared probes, with minimum group magnitudes $1,1,1/4$. It does not force a violation at its width.
* [Adaptive lines](lines.md). Separate reviews checked the full suffix permutation, the alternative-presentation width claim and the feedback extension. A ten-bit test moved 19 labels and confirmed the predicted period and difference spaces. In the feedback argument the common replies after the preliminary lines may differ from ordinary Walsh.
* [Sparse changes](twobatch.md). Three fresh checks covered the field ballots, the unknown dimension, dephasing, the second-batch decoder and assembly. The field check independently ruled out all 62 monic divisors of degrees one through five. All 1,024 ballots agreed, including the single false vote. In 143,360 small projection comparisons, all 98,560 maximizing choices recovered the correct spectrum. A separate equality case with $n=9,r=1,s=2,P=4$ used $V=\langle3\rangle$, common periods $\langle3,20\rangle$ and four keys. Its independent circuit reproduced all 512 basis columns and a mixed vector. The [small two-batch replay](twobatch.py) uses substitute samplers outside the sufficient field inequality. A larger polynomial number of first rows than the line adversary permits is available for each fixed sparsity promise.
* [Dense changes](dense.md). Independent tests covered 252 small tables, including 66 with both repeated labels and nontrivial local blocks. Review found a lower guess with invalid unit ratios, leading to explicit rejection and sample checks before the large lookups. The four-bit hand example has a two-dimensional label space and a one-dimensional derivative space inside it. The six archived cases use a given single cut, with third-batch counts $0,0,0,9,8,24$.
* [Twins](twins.md). Separate reviews checked the prescribed support, the projection probability, independence by restriction, the two-batch cost and its exact first-line restriction. One checked 198 signed affine examples including 42 with repeated labels. Another checked 802 complementary pairs in four bits. The order-64 and order-256 examples replayed. The product giving width $2^{23}$ was independently checked from the small factors and the explicit permutation of columns, with threshold about $12{,}056.68$ and $262{,}144$ independently adjustable terms on one row. No large dense table was stored.
* [Common directions](directions.md). Two separate reviews checked the construction and the count of differences needed outside the shared subspace. An independent Walsh calculation on the four width-1,024 tables gave label counts $512,256,192,64$ for empty, occupied with $\lambda(v)=1$, ordinary with $\lambda(v)=0$, and exceptional lists. The sixteen supported frequencies span the predicted space. Direct derivative checks agreed, including the late distinction at row 56. The result concerns a particular sufficient spanning test.

### Scattered first reads

* [Coverage and stability](scattered.md). Two reviewers identified an incorrect unrounded pigeonhole inequality when $C=8,m=16,K=1$. Both generated order-128 examples and checked the 8,128 column pairs. The corrected version uses $\lceil C/m\rceil$. Independent review of the revision checked the simultaneous union over changing assignments and the example. Additional order-512 tests allowed both swaps and changes to the corrections. One found 253 common distinguishing rows across 16 completions. We checked [Definition 1.3 and Theorem 1.4 of Ta-Shma, Umans and Zuckerman](https://www.cs.tau.ac.il/~amnon/Papers/TUZ.C07.pdf#page=6) against the parameter needs. Only a right side of size at least $K/\mathrm{poly}(n+1)$ is used. The asymptotic graph and rank map generators were not executed.
* [Tuple tests](tuples.md). Review checked the two uses of small bias, the hidden cut and the cost of enumerating candidate flats. In a width-128 example every center had coverage but one of the 128 failed to distinguish the two slots. A separate review enumerated 8,192 order-16 tables with all 16 shears and 512 normalized interactions. All decoded correction lists were exact. In 448 cases a wrong earlier guess passed the length test but failed a comparison of joint patterns. For the identity coordinates and $g(w,s)=[w=s=3]$, guess zero misses a correction at label 12, row 3.
* [Local comparisons](scores.md). Review checked the normalization, arbitrary column anchor, signal and Gram bound and 2,048 order-32 controls. The result for the twin family keeps its row origin. At order 128 a reviewer found that translating rows by 54 could remove all nonzero eligible directions at density $1/4$. The [finite substitute](scores.py) agrees with direct scores in 512 positive trials. The 512 extra probes of the shift-seven test alone detect 160 columns, 157 on cells outside the old schedule.
* [Short-list failure](scores.md#replay-and-a-failed-shortcut). An independent reviewer found the 52-swap permutation. Another regenerated it from two greedy passes. The row-56 numerator went from 26,708 to 16,430 to 15,397. The two retained rows distinguish no pair. This preserves the column anchor and unit-row labels but changes four unit columns, so it is a different permutation from the 256 completions preserving those lines. With supplied lists every first mask hits every possible twin difference at least 35 times. Even the complete first mask at column 4 misses two of 32 patterns on the low five row bits. The theorem would require more than 30 of them there. A separate proof check of [the exact-equation obstruction](scores.md#even-a-true-slot-can-share-a-short-pattern-with-the-wrong-label-class) verified the order of choosing the center, the projection, the offsets and the assignment. Even the full tuple scheme can yield a false single equation. This does not test the aggregate score.
* [Period calculation](orbits.md). The [replay](orbits.py) checks the ordered terms with repetitions, one capacity reassignment, 32 transformed scores and the failure without averaging. Direct checks confirmed that $U$ leaves all 32 pairs unresolved. All 30 outside representatives pass the negative control even when changing only the outer averaging. An independent review checked 1,925 assignments on three suffix bits. All were distinguished after refinement whereas $U$ alone failed on 783. Other controls at widths 128, 512 and 1,024 had respectively 4, 8 and 16 copies per label split by common rows into patterns of multiplicity two.
* [Unique patterns](unique.md). The bound gives scores at least $50/64$ on $V$ and at most $11/64$ outside. Independent order-128 controls with $1/64$ collisions tested merged cells on both sides of the size cutoff. Another check with one discard at threshold two and a width-2,048 example with maximum label multiplicity 127 also recovered the correct space. These finite tests used substitute menus and coordinate maps.
* [Combination](combined.md). Independent checks covered changing collision partners, the discarded fraction, the index bound, guessing the cut and passing a smaller period space to the second calculation. At width 256 the basic pairing already separates the copies on the first span. The [width-1,024 variant](combined.py) needs more directions at the prescribed threshold. A reviewer separately regenerated all 1,048,576 raw signs and the scores. The 64 unresolved pairs have low keys 0 through 3. Row 19 resolves all of them. Lowering the global threshold to $1/4$ also suffices on this fixture, so it cannot show necessity. The [uncapped calculation](combined.md#cost-of-an-uncapped-score) uses the existing packed power-sum result. A reviewer compared 90 packed calls with direct sums on small examples including empty cells, repeated labels and overflow into a second batch of cells. The width-four values were $25,5,13,1$. A separate in-memory replay of the bit expansion used the [transpose and decoding primitives](../kh-sprint-2026-12-19/h1/circuit_check.py) with the unsigned, natural-order Walsh outputs. With Python 3.15.2 and `Random(357)`, for each $d=2,4,8,16$ in that order, three cases each drew $2d$ cells in sequence. Each cell drew its length uniformly from $1,\ldots,3d-1$ and then that many independent labels in $0,\ldots,d-1$ via `randrange`. All packed results matched the direct scores. The timing of this small exact-integer calculation does not test the arithmetic complexity model.

The three scripts `scores.py`, `orbits.py` and `combined.py` test particular score calculations. They use short substitute schedules or fixture-specific maps, supply the unordered correction lists, and count actual probes for their own schedules. The first masks in these examples already separate copies once the lists are supplied. The general list recovery cost and the savings in feedback use written arguments.

### Actual layer output

* [Paired masks](layer.md). Review reproduced the 32 ordered optimal active pairs and their failure against plain W4A4 output, including perturbation and width checks. For [direct fitting](bank.md) another review recomputed all 160 candidate scores and 60 verification scores and checked 22 distinct masks, the disjoint triples and the common accounting. A fresh timed fit agreed apart from times. The replay of the frozen run passed all five comparisons. The calibration and held-out examples share the planted parity rule. No inference on a natural workload or new Qwen4 timing is claimed.

The [checkpoint](../../docs/hadamard-geometry.md) compares the restricted positive results with the lower bounds. These checks support partial results only. No decision closing H, HS or H2 follows.
