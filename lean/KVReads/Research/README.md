# Score features and finite-dimensional duality

`KVReads.Research.ScoreFeatures` proves the sharp error for mixed polynomial
moments by a finite-sample duality argument. It supplies both the deterministic
and expected-error lower bounds. The reusable finite-dimensional steps are:

- `exists_finite_norming` covers the unit sphere of a finite-dimensional space
  of continuous residuals with finitely many evaluations.
- `finite_dual_witness` gives signed coordinates of a norming functional on the
  quotient by the sampled feature space. They annihilate the sampled feature space.
- `exists_grid_weights` lifts this witness to signed masses for polynomial
  moments on the score interval. The row replication lemma turns these masses
  into indistinguishable attention histories.

The open question is to extend the sharp bound to other finite families of
continuous features and compare them at a fixed summary size.
[K1b3](../../../investigation/d06a6722-40fc-4e3e-95fc-e533001e1ee5.md)
· [Existing mixed-moment result](../../../records/819bd48d-30a9-4dfd-8664-33089660eea4.md)
· [Duality](ScoreFeatures/FiniteDuality.lean)
· [Signed weights](ScoreFeatures/GridWitness.lean)

From `lean/`, use the pinned toolchain and run:

```bash
lake --wfail build KVReads.Research.ScoreFeatures KVReads.AxiomAudit
lake env lean -DwarningAsError=true KVReads/VerifyResearchScoreFeatures.lean
```
