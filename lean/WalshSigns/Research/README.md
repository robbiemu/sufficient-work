# A capped direction for sign selection

This research target corresponds to [Section 2 of the scan proof](../../../artifacts/kh-sprint-2026-12-19/h1/scan.md#2-an-exactly-capped-polynomial-in-a-merge-tree). It is separate from the [published Walsh construction](../../README.md#walsh-sign-selection-in-lean).

## What Lean checks

In namespace `WalshSigns.CappedEnergy`, `select_spec` proves that `select` returns **one** sign on each input coordinate, shared by all constraint rows $r$. Given $\sum_j a_{rj}^2\le1$, it proves
$$
\left|\sum_j a_{rj}\xi_j\right|\le D,\qquad
\sum_r w_r\left(\sum_j a_{rj}\xi_j\right)^2
\le \sum_r w_r\sum_j a_{rj}^2.
$$
The code compares the two totals and takes the first on a tie. Even arbitrary real weights work for this comparison. The scan proof uses nonnegative weights of sum one.

The hypothesis `Rough choose p δ n` says that at every smaller height the supplied routine chooses shared signs on columns whose rows have absolute sum at most two and squared sum at most $\eta$, with every signed sum of magnitude at most $\delta$. The [written rough-signing lemma](../../../artifacts/kh-sprint-2026-12-19/h1/walk_all.md#2-rough-signing-from-subset-sums) allows squared sum up to $8\eta$. Its hash construction, the two numerical walks, power-sum oracle, operation bounds and overall peak claim remain written proofs. The Lean definitions operate directly on mathematical rows, without an executable running-time claim.

## Correspondence

| Step | Declarations | File |
| --- | --- | --- |
| $F(v)=\eta(1-(1-v/(N\eta))^N)$ on $[0,N\eta]$ | `Cap.bounds`, `Cap.half_le`, `Cap.concave`, `Cap.subadd`, `Cap.pair_mean` | [Cap](Cap.lean) |
| Two possible charges and the excess before evaluating a parent | `Cap.coeff_abs`, `Cap.signed_charge`, `Cap.excess_merge` | [Pair](Pair.lean) |
| Rowwise range and both norm bounds on the coefficients | `Cap.inRange_of_budget`, `Cap.column_bounds`, `Cap.merge_charge` | [Level](Level.lean) |
| One global orientation, remaining allowance, next level | `orient_spec`, `Ready`, `step_spec` | [Direction](Direction.lean) |
| One shared mask and the true weighted inequality | `total_lift`, `initial_ready`, `select`, `select_spec` | [CappedEnergy](CappedEnergy.lean) |

`Slots 0` is a singleton and `Slots (n+1)` pairs `true` and `false` children with the same remaining index. Thus there are $2^n$ positions. To read adjacent siblings in ordinary order, take the least significant bit first with `true` for zero. Pad by zero columns and discard their signs afterwards. Neither operation affects a signed sum or square sum. `total_lift` checks that the lifted signs give the same sum as signing the merged coordinates.

With $L\ge5$, take $n\le 2L$, $\delta=1/(2L)$, $\eta=1/(10^4L^4)$, $D=16L/\eta$, $N=4D^2/\eta$. Then $N$ is a positive integer, $D^2\le N\eta$, $\eta\le1/4$, $n\delta\le1$ and $1+4n/\eta\le D$. These are the inequalities to instantiate the theorem. The range proof uses an allowance of $4/\eta$ in total excess per remaining level. It never assumes a bound on the next value of $F$ to prove that it lies in the interval.

## Checks

From `lean/` use the pinned `lean-toolchain` and `lake-manifest.json`.

```sh
lake --wfail build WalshSigns.Research.CappedEnergy
lake env lean -DwarningAsError=true CheckCappedEnergyAxioms.lean
```

The [audit](../../CheckCappedEnergyAxioms.lean) checks all imported `WalshSigns.Research` declarations and prints the dependencies of the named results. The verified run checked 104 declarations, with only `propext`, `Classical.choice` and `Quot.sound` permitted. [Exact small examples](../../../artifacts/kh-sprint-2026-12-19/h1/cap_check.py) exercise the arithmetic independently of the Lean theorem, including ties and a case in which reversing the proposed signs halves the weighted energy.
