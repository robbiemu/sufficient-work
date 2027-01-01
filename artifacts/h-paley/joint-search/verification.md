# Reproduce and review the joint Paley search

This round used the isolated worktree at `f01269e9b1b8ebae9712ad309817db0974443ef3` plus the preceding Paley research in this checkout. Result records pin the actual sources. The prime field, marked border, two independently permuted axes and exact template are essential. None of these checks verifies all supplied Hadamards or a uniform identification threshold.

## Commands

Run from the project root with Python 3.12 or later and a C++17 compiler. The recorded primary runs used Python 3.15.2 and Apple Clang 21.0.0 on srvmini3. The tests are deterministic. They use one CPU per executable. They need neither inference nor a GPU.

~~~sh
python3 -B artifacts/h-paley/joint-search/replay.py
python3 -B artifacts/h-paley/joint-search/replay.py --large
python3 -B artifacts/h-paley/joint-search/replay.py --sweep
~~~

The first command compiles six programs in a temporary directory and exercises the small cases, the sign witnesses at every recorded size, the packed operations, four direct witnesses and the modular checks. The second also executes the expensive large searches sequentially. The last repeats the matched control sweep. The large commands are for dedicated replays. The long results were collected as separate runs of the executables below and compared by output, without timing claims for the combined wrapper.

For a specific check use these commands in `artifacts/h-paley/joint-search`. The files named `main` and `sweep` feed the three Python readers in the loop. Sweep output contains no size-three-only fibers, so use the `--sweep` reader option on that input.

~~~sh
work=$(mktemp -d)
for name in aligned3 panels rho ties joint2 fibers
do
  c++ -std=c++17 -O3 -Wall -Wextra -pedantic "$name.cpp" -o "$work/$name"
done
"$work/aligned3" 131071
"$work/panels" 131071 > "$work/panels.log"
"$work/rho" 131063
"$work/rho" 131071
"$work/rho" 524287
"$work/ties" 524287 > "$work/mersenne"
"$work/ties" 131063 > "$work/controls"
cmp collisions.txt "$work/mersenne"
cmp controls.txt "$work/controls"
"$work/joint2" 31 127 463 2039 4091 8191 131071
"$work/fibers" 31 127 463 8191 131071 524287 131063 > "$work/main"
"$work/fibers" --sweep 19 50000 > "$work/sweep"
"$work/fibers" --central 19 50000 > "$work/central"
python3 -B central.py < "$work/central"
"$work/fibers" --central 50000 100000 > "$work/central2"
python3 -B central.py < "$work/central2"
for name in separated frames whole
do
  python3 -B "$name.py" < "$work/main"
  python3 -B "$name.py" --sweep < "$work/sweep"
done
python3 -B reverse.py 3 < "$work/main"
python3 -B reverse.py 4 < "$work/sweep"
python3 -B degrees.py < "$work/main"
python3 -B degrees.py --sweep < "$work/sweep"
python3 -B stable.py
python3 -B tournament.py
python3 -B witness.py
python3 -B verify_ties.py
python3 -B certificate.py --large
python3 -B packed.py
~~~

The `panels` program also accepts a half-open range of root counts for 131071. A summary of the 182 large buckets can be checked independently of the ordering of root representatives.

~~~sh
awk '/^bucket 131071 /{print $2,$3,$4,$5,$7,$8,$9,$10,$11}' "$work/panels.log" | shasum -a 256
~~~

Expected SHA-256 is `3f880b99fa30f1a54c926fbc2175c270f55d230e0be3513b7de28c3de98d7dbf`. The [driver](replay.py) also checks the detailed output hashes, including the omitted column. The short replay includes the balanced history alone over the matched range. Its input to `central.py` has SHA-256 `93295d2ad1495b3f30ec9e4462a04aa793d127f7e05d2625b0aa0041cb822ab0`. The separate `central2` file has SHA-256 `0577ee75239fee292782ca165a2430c9f529fb9e4d931ae6a10fb20d377ffb23`. The two sequences on each nonempty field line count unsigned and signed ordered incidences from threshold one until the first zero, which is omitted. For `fibers` the summary numbers after the core are the triple-only pair count, full pair, triple and four-set counts, and largest full multiplicity. In `separated` the numbers after the subset size are total, level-one separated, also common signs, maximum at a history, and maximum at a history with the sign vector fixed. In `whole` the three total/maximum pairs use levels one to three. Only the total over histories is necessarily a multiple of 24 for signed separated sets.

## Supplied evidence

The user supplied *Arithmetic rigidity in Paley panels* and its companion files, identified as a ChatGPT 6.3 Pro investigation. These inputs are external to the repository. The checks here do not require the archive. SHA-256 identifiers follow.

| Input | SHA-256 |
|---|---|
| Paley-rigidity.pdf | `993e02db5fa9cad1e67c2459fcad1446fad1ffccf349b3be18b34b2c36cb75a2` |
| Paley-rigidity-checks.zip | `990ec8a051d21c04b56e39773e84e4e2c4cb839ab61d12a4f28c76356cec5605` |
| Paley-rigidity.tex | `43ba0d7593a297ff9dcad9d365c5406c4afe214ebcc9e7489a28747e52de138e` |

The source for the [moment argument](residual.md) is Sections 5–6. The sweep tests Section 11. The user supplied the subsequent 70-slot suggestion, Möbius map and two level-three parameters in discussion. The independent [whole-configuration proof and checks](whole.md) include all constants and formulas. The report's claims on joint monodromy, generic rigidity, density and the RH comparison are outside these results and are not used as premises.
With the archive available, run `python3 -B controls.py`, `python3 -B pairs.py` and `python3 -B verify.py` in its `checks` directory. The last stdout matched the supplied `verify.txt`. Sorting the labels of each `fiber` line and comparing multisets with `tri7.txt`, `tri13.txt`, `tri17.txt` and `tri19.txt` gave exactly 148, 1409, 1855 and 2215 normalized fibers of size at least three respectively. No entries were missing, duplicated or extra. The comparison uses a direct label enumeration here and the supplied graph enumeration there.

## Independent checks and limits

Fresh GPT-6.3 Astra Max contexts reviewed the following claims. Assignments used explicit model and effort arguments checked against the available catalog. The task handles confirm dispatch. There is no separate backend attestation. The independent implementations were scratch checks. The primary sources and regression inputs under this directory are the permanent replay.

* **Packed extension.** An independent checker exercised 5898 affine maps, 215946 ordered triples and 8312064 ordered quadruples. It checked 305 prime-power batches with 3773 parents and 4811 children, including negative intermediates. A consumed generator in a repeated pass was fixed before the final review. The checker accepted the bit-length accounting under the indexed exact-real model. It gives no claim about Python timing or near-linear bit complexity.
* **Widths.** Independent character sums, inversion about zero and transposed blocks reproduced all 42 maxima and attaining witnesses, including 17178951692 pairs at 131071. Small fields checked the collision identity in both directions. The incidence exponents were checked with their size hypotheses. The $11/12$ bound relies on the cited preprint in [arithmetic.md](arithmetic.md), with $15/16$ available independently. Neither exponent proves the residual estimate.
* **Ties.** An independent anchor-first enumeration agreed byte for byte on all five Mersenne summaries, 44 four-sets, fifth-count differences and maximizing histories in [collisions.txt](collisions.txt). It checked all control witnesses and differences by blocks and reproduced [controls.txt](controls.txt) using the primary implementation. It did not independently exhaust every control field. A separate review tested the sign proof, the 47 failure and all remaining positions against each initial five-prefix in the examples.
* **Identification.** Independent checks reversed the anchor normalization and recomputed list maxima and aligned moves. The seven-row review changed the choice of representative, cubic table and fourth-moment calculation. The independent no-three-aligned branch matched all 182 large bucket summaries. A separate four-way aligned enumeration found no competing seven. Small examples and ten large buckets were also checked with undefined-behavior instrumentation. No claim about seven-row identification at 524287 follows.
* **Projective test.** The independent review checked 131618 signed frame identities over all eligible subsets at 3, 7, 11 and 19, and 5316 reciprocal identities at 3, 7 and 11. It verified the classes in [projective.md](projective.md). The revised statement for larger invariant sets leaves non-invariant intermediate subsets to check.
* **Search reduction.** The reviewer confirmed the conditional weighted sum, fixed-$k$ restriction, monicity and pole counts, the 726 and 384 constants, and the third-moment specialization. The reviewer also independently found 16447. A separate check used binary quartic invariants and projective point counts and obtained product 9196 modulo 16447 for the 120 moving level-two comparisons. The free action was checked with the common-sign condition. Without it the 8191 example with $c=1068$ splits under inversion.
* **All marks.** The independent check covered 240 configurations in the matched sweep below 35000 and the 552 signed triple configurations in the main run, including the extra control 131063. It rechecked the ten displayed control fibers against every possible extension, evaluated binary quartic invariants, and derived the modular polynomials independently from Laurent expansions. It checked the degree-three resultant identity by bidegree on a $5\times5$ integer grid and the gcd test in 101602 cases. At 19 the pair $(7,18)$ has no rational parameter but a common irreducible quadratic. The short replay includes this regression. This review checks emitted configurations and the counting proof. It does not constitute a second exhaustive generation of the whole control range.
* **Extended controls.** A second review checked all 1,014,301 emitted label incidences in 251,923 fibers at the 2580 primes below 50000 by direct histograms. It recovered 334,006 four-sets, 10,110 with 16 different moving invariants, and 288 of these with common signs. An independent computation of the modular equations agreed on 27,888 distinct-value comparisons across the twelve representative configurations. Separate exhaustive regeneration without anchor symmetries at 191, 2243, 26111, 47951 and 49367 matched 1101, 75, 9237, 186 and 120 four-sets. A fresh review checked the two targeted examples at 62039 and 76679 with binary quartics and modular Sylvester determinants on all 2415 slot pairs at each prime. Only those examples are claimed above the matched range.
* **Reversal and degree tests.** The reviewer found no reversed incidences among the 1152 signed four-set incidences or the 1656 signed three-set incidences on their respective inputs. Pruning grouped by the full 16-cell histogram reproduced every threshold in [the degree tests](peeling.md#how-many-proposals-are-actually-needed). Independent direct construction of the balanced history at all 641 eligible primes congruent to 15 modulo 16 matched all 42 nonempty field and threshold combinations in the sweep. The 347 and 863 examples were checked separately. Another fresh context regenerated all 641 balanced-field rows below 50000 byte for byte using positive intersections and all 16 cell counts. Independent queue deletion matched all 86 nonempty cases including thresholds one through three. For the next interval the reviewer verified the 558-prime list by trial division, all 2610 emitted unordered pairs by counting the 16 individual cells, and all 51 nonempty degree sequences by queue deletion. This second check would not detect omitted pairs.
* **Proposals.** Reviewers checked minimal reachability, the two-end exclusion count and the proposal argument. A separate program exhausted 2,131,019 tournaments of positive size through seven vertices and 5,429,287 maximum-root and order choices. The permanent check uses all six-vertex tournaments, the tight cyclic seven-vertex example and 72 seeded systems with 183 matching assignments.
* **All four projections.** Independent reviewers checked [the combined criterion](support.md), including ownership, normalization, seed closure, both moment estimates and the dependence on the incidence theorems. One tested all 3125 five-position removal patterns and 1750 samples at each of seven and eight positions. Another exhausted triple projections at 7, 11, 19, 23 and 31 and checked the fixed-anchor regression at 34231. The wording was corrected to distinguish a singleton at fixed anchors from uniqueness of the history, and the revised statement passed recheck.

## Lean correspondence

From `lean`, with the pinned Lean 4.36.0 and Mathlib revision `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`, run

~~~sh
lake --wfail build WalshSigns.Research.PaleyBranching WalshSigns.Research.PaleyExtension
lake env lean -DwarningAsError=true CheckPaleyBranchingAxioms.lean
~~~

Both passed. The [audit](../../../lean/CheckPaleyBranchingAxioms.lean) checked 22 declarations and printed axiom dependencies for the following ten names in `WalshSigns.PaleyBranching`. Only `propext`, `Classical.choice` and `Quot.sound` or subsets occurred.

| Names | Scope |
|---|---|
| `swap_histogram`, `unique_extension` | Equal per-cell margins permit swapping. Local separation implies uniqueness. |
| `five_anchors` | Five products equal to minus one are impossible. |
| `trials_le`, `greedy_bound`, `moment_le`, `trials_by_separation` | Finite fourth-moment arithmetic with an arbitrary exclusion budget. |
| `selection_count`, `forget_order`, `supply_from_choices` | Ordered selections from live prefixes and an upper bound by $h!$ times the number of unordered sets. |

The independent review found the statements accurate under these hypotheses, the proofs correct and the separation of counting from arithmetic useful. It also specialized the final bound with $D=14490\Psi+3$. Four available labels without repetition give successive ordered counts $1,4,12,24,24,0$. The `Nodup` hypothesis is essential to the ordering argument. The geometry, the uniform identification implication supplying local separation, the asymptotics and the executable searches remain outside Lean.
