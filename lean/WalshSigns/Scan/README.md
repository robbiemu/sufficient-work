# One shared mask from a sign table or a linear circuit

[Second edition](../../../drafts/shared-signs-from-a-table-or-circuit-v2.pdf) · [TeX](../../../drafts/shared-signs-from-a-table-or-circuit-v2.tex) · [H1 criterion](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) · [Main theorems](../Scan.lean) · [Axiom audit](../../CheckScanAxioms.lean)

For $m,d>0$, the inputs are an arbitrary bank of $m$ real vectors of width $d$ and a representation of a $d\times d$ sign table $A$ or its rescaling $H=A/\sqrt d$. In namespace `WalshSigns.Scan`, [`Meets`](Problem.lean) requires that the output $s$ be a sign vector and that **the same $s$** satisfy

$$
  |(H\operatorname{diag}(s)x_i)_p|
  \le \|x_i\|_2\sqrt{2\log(4md)/d}
  \qquad\text{for every } i,p.
$$

[`Verified`](Access.lean) adds acceptance by a separate check. Neither orthogonality nor a power-of-two width occurs among the hypotheses. The constants in the work bounds are chosen **before** the dimensions, input values and representations.

| Statement | Input and conclusion |
| --- | --- |
| [`table_selection`](../Scan.lean) | `selectTable` reads the supplied entries and returns a verified mask in $\widetilde O(d^2+md)$ work including setup. |
| [`large_bank`](../Scan.lean) | With $d\le m$ the same run costs $\widetilde O(md)$ since $d^2\le md$. This includes every supplied normalized Hadamard of that size. |
| [`product_selection`](Product.lean) | For $M\times K$ and $K\times N$ factors with $0<K\le M+N$, copy the $M$ rows and $N$ columns into a common bank. The one returned mask meets both sets of bounds in $\widetilde O((M+N)K)$ selection work. [`product_entry`](Product.lean) shows that orthonormal columns of the normalized transform suffice to preserve each row–column inner product. Any balancing and applying the rotation are separate. |
| [`circuit_selection`](../Scan.lean) | `selectCircuit` receives the description, scaling flag, bank and acquisition charge $P$. Its work is at most $P+\widetilde O(S+md)$. The table occurs only in the specification and proof. |
| [`circuit_outputs`](Selection.lean) | An additional forward pass per vector returns the exact transforms and an accepting check in at most $96m(S+d)$ further operations. |

When $m=1$ the table method still pays for every entry. The circuit theorem assumes an exact supplied description and charges the stated cost of obtaining it once. It does not find a small circuit from arbitrary entries. H1 remains open in general. Peak control alone makes no assertion about low-bit layer error.

## Reading the proof in order

Start with [`select`](Access.lean) and [`Access.run`](Access/Correct.lean). The computation normalizes the bank, runs the walk and checks its answer. First read the walk with `Outer.Good` as its interface, then follow the construction that discharges that interface.

| Paper | Construction and correspondence |
| --- | --- |
| 1. Scale and bank | [`readSign_spec`](Problem.lean) recovers each matrix sign by comparison. [`unitBank_energy`, `restore` and `transform_eq`](Normalize.lean) include zero rows. |
| 2. Parameters and clipping | [`Parameters.compute_eq`](Parameters/Compute.lean) and [`Parameters.valid`](Parameters/Bounds.lean) supply the walk constants. [`Outer.clip_exp`](Outer/Clip.lean) keeps the entire original coordinate in the exponential, including at the cutoff. |
| 2. Two integer channels | [`Outer.prepare_eq` and `matrix_eq`](Outer/Coefficients.lean) recover the rounded slope for either table sign. [`Outer.propose`](Outer/Direction.lean) asks for a single direction and the two arrays of linear and diagonal terms. |
| 2. Both proposals | [`Taylor.product_le`](Taylor.lean) sums logarithmic remainders before exponentiation. [`Outer.Bounds.score`](Outer/Estimator.lean) pays for rounding. [`State.orient_potential`](Outer/Potential.lean) bounds the smaller potential using [`Grid.gap_pair`](Grid.lean), shared by both walks. [`Outer.run_spec`](Outer.lean) gives signs and the strict margin after the prescribed steps. |
| 3. Merging | [`CappedEnergy.select_spec`](../Research/CappedEnergy.lean) uses the cap and excess bounds. [`Blocks.coefficients_eq` and `reversal_eq`](Blocks/Pair.lean) implement the two choices with pairs of block queries. [`Blocks.run_spec`](Blocks.lean) instantiates rough signing. [`Padding.transport`](Padding/Transport.lean) drops the padded signs. |
| 4. Bins and rough walk | [`Hash.scattered`](Hash.lean) bounds collisions. [`Rough.variance_le`](Rough/Batch.lean) and [`mass_cycle_le`](Rough/Maps.lean) allow adaptive freezing. [`choose_le`](Rough/Greedy.lean) fixes one bin at a time. [`Rough.solve_spec`](Rough.lean) uses the full $8\eta$ squared-sum hypothesis. |
| 5. Integer preparation | [`Primes.emit_eq`](Primes/Flags.lean) identifies the indexed sieve. [`first_spec` and `nextPrime_spec`](Primes.lean) provide its two uses. [`divide_spec`](Packing/Division.lean), [`inverse_spec`](Packing/Inverse.lean) and [`prepare_spec`](Packing/Selectors.lean) construct the codes by doubling, Euclidean division and a product tree. |
| 5. Block replies | [`Packing.power_spec`](Packing/Power.lean) recovers the signed power sums. [`Packing.ask_spec`](Packing/Query.lean) applies the common denominator and [polynomial coefficients](Packing/Polynomial.lean). [`Evaluate.bank_spec` and `matrix_spec`](Evaluate.lean) handle either order of the axes. |
| 5. Circuit | [`Circuit.transpose_spec`](Circuit/Correct.lean) proves the reverse traversal for the supplied linear program. [`encoder_registers` and `encoder_spec`](Circuit/Encode.lean) identify its external registers with the integer columns. |
| 6. Composition | [`Direction.good` and `within`](Direction.lean) apply to the bounded channels of this walk. [`Certificate.run_of_margin` and `meets_of_run`](Certificate.lean) establish completeness at the margin and soundness on the original bank. [`Accounting.selection`](Accounting/Total.lean) and [`uniform`](Accounting.lean) bound the run. |

The formal direction interface uses the actual denominator $R=2dK^2C$ of the outer walk, with $|U|,|V|\le R$. The packed checker also handles its own smaller denominator. The three polynomials are the identity, square and cap, all zero at zero. The proof needs no general polynomial oracle. The broader variants in the supporting lemmas, the introductory randomized argument and the experimental examples remain expository.

## How the work is counted

The machine in Section 1 has exact scalar registers. Arithmetic, comparison, square root, exponential, logarithm and ordinary indexed array access have unit cost. A finite array in the mathematical definitions is materialized once at the indicated pass. An update can write one addressed cell. Trace, work and peak fields annotate the computation. They need not be stored or evaluated by the selector.

* [Setup](Access.lean) includes the norm and normalization passes, [index lists and inverse tables](Padding/Tables.lean), the two sieves and the chosen input load. The [table load](Access/Table.lean) charges every entry. A [circuit description](Circuit/Program.lean) has size $S=1+2d+\#\text{gates}+2\#\text{incidences}$, including duplicate edges and their constants. [Setup, forward and reverse costs](Circuit/Work.lean) each count every incidence.
* [Comparison searches](Outer/Search.lean) implement the integer thresholds used by the walk. [Doubling](Setup/Double.lean) computes the binary heights. The [sieve bill](Primes/Work.lean) includes repeated composite writes. The [bin cache](Hash/Cache.lean) uses Horner evaluation with bounded subtractions. [`parentTable_read`](Padding/Tables.lean) gives the side and next address. [`mask_request`](Blocks/Pair.lean) reduces subset membership to one live test and one bin comparison.
* [`Rough.run_congr`](Rough/Trace.lean) and [`Blocks.run_congr`](Blocks/Trace.lean) show that the answers on the trace determine the run. Each level makes $12Lq^3$ subset calls, two cap queries per subset and two square queries. The final root and singleton queries occur even at $d=1$. [`Outer.Meter.trace`](Outer/Meter.lean) sums the charges of the direction calls on the states actually reached. [`Outer.prepare_cost_le`](Outer/Work.lean) bounds both searches per cell.
* In a packed power, [`scatter_full`](Packing/Scatter.lean) sends each column to one slot, [`Tree.pass_spec`](Packing/Pass.lean) handles both downward passes, and [`recover_spec`](Packing/Recovery.lean) balances the residues. The [inverse loop](Packing/Inverse.lean) charges a fixed number of pairs, even after the second remainder vanishes. Its uniform allowance is $O(k^2L^2)$ per inverse. The circuit variant obtains the second column by one transpose application. The inverse of the integer cast in `Circuit.encoder` expresses a change of type. `encoder_registers` proves equality in the real registers, so this step requires no digit extraction.
* [`table_spec` and `circuit_spec`](Selection.lean) bound the work and maximum packed magnitude. [`Accounting.register_le`](Accounting.lean) gives $O(tk^2\log(4md))$ magnitude bits at positive degree $k$, where $t=\min(m,d)$ for a table and $t=d$ for a circuit. [`table_registers` and `circuit_registers`](Selection.lean) include two extra bits for sign and the inclusive endpoint at the largest degree. The bound concerns integer data in packing, excluding internal real circuit signals.

The formal cost statement bounds the declared pass allowances and nested charges. The comments beside the loops describe the elementary operations covered by each allowance. Mapping a scalar pass to those operations is a paper-level accounting argument. There is no compiler cost model here. The proof gives neither bit time nor a floating-point or elapsed-time guarantee. The exact-real walks are mathematical functions with very large step counts.

## Reproduction

Use [Lean 4.36.0](../../lean-toolchain) and the [pinned Mathlib revision](../../lake-manifest.json). Start from a clean project build directory with the dependency cache available. Run from the repository root in Bash.

```bash
set -eo pipefail
shasum -a 256 -c lean/SCAN-SHA256SUMS
cd lean
lake --wfail build WalshSigns.Scan.Product WalshSigns.Scan.Replay \
  WalshSigns.Scan.Packing.Replay WalshSigns.Research.RectangularTrades KVReads.AxiomAudit
lake env lean -DwarningAsError=true CheckScanAxioms.lean
lake env lean -DwarningAsError=true CheckCappedEnergyAxioms.lean
lake env lean -DwarningAsError=true WalshSigns/Scan/Packing/Replay.lean
lake env lean -DwarningAsError=true --run WalshSigns/Scan/Replay.lean \
  | python3 -B WalshSigns/Scan/Replay/reference.py --check
```

[The audit](../../CheckScanAxioms.lean) checks import coverage under both source directories and inspects transitive dependencies with the [project auditor](../../KVReads/AxiomAudit.lean). The allowlist is `propext`, `Classical.choice` and `Quot.sound`. The separate rectangular-trade example shares the research directory.

### What the small checks exercise

[The two-column example](Packing/Replay.lean) uses $A=((1,1),(-1,1))$. At degree two the limit is 16. Prime powers 64 and 81 give selectors 3969 and 1216. Their transpose product is $(2753,5185)$, so the sum squared gives residues $(4,0)$. Reversing the matrix produces $(0,4)$. At modulus 6, both $-3$ and $3$ decode as $3$. Modulus 7 separates them. This is why the size test is strict. A separate kernel check uses modulus 5 and input 1. Increasing the width from three to seven adds four idle pairs. The inverse stays one and the charge rises from 109 to 141.

[The executable](Replay.lean) uses a nonsymmetric three-column table with a repeated row and an equivalent two-gate circuit. It prints 23 lines. The [Python reference](Replay/reference.py) uses trial division, bit sums and direct dots over the three original coordinates. It compares the two packing orders and the transpose implementation on one block, singletons, paired cubes and an empty request. In one paired row the block values are $-4$ and $-2$, giving $-72$. [Boundary proofs](Replay/Boundaries.lean) cover zero normalization, clipping at $\pm2$, a height-zero tree, ties, a moving grid point and a collision with a frozen column. These are component checks. They do not run the full exact-real selector.
