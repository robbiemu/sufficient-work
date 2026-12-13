module

public import KVReads.Li.Reader.Publication

/-!
# One writer tape for each chronological block

The quantity averaged is the sum of the charges of the very builds
appearing in `publish`. The finite uniform law on `Writer B m` supplies
independent tapes. The addition step only needs uniform marginals.
-/

@[expose] public section

namespace KVReads.Li

open scoped BigOperators KVReads.Halfspace.Sampling KVReads.Halfspace.Tree

variable {B m : ℕ}

noncomputable def writerWork (b : ℕ) (K : Keys B m) (x : Writer B m) : ℕ :=
  ∑ j, Index.writerWork b (blockKeys K j) (x j)

noncomputable def expectedConstruction (b : ℕ) (K : Keys B m) : ℝ :=
  𝔼 x : Writer B m, (writerWork b K x : ℝ)

/-- A finite joint experiment can correlate blocks without changing the
answer if each individual build still sees its prescribed uniform law. -/
theorem construction_of_marginals {Ω : Type} [Fintype Ω] (b : ℕ) (K : Keys B m)
    (X : Ω → Writer B m) (uniform : ∀ (j : Fin B) (f : Halfspace.Tree.Tapes m → ℝ),
      (𝔼 ω, f (X ω j)) = 𝔼 t, f t) :
    (𝔼 ω, (writerWork b K (X ω) : ℝ)) = construction b K := by
  simp only [writerWork, Nat.cast_sum, Finset.expect_sum_comm, construction]
  exact Finset.sum_congr rfl fun j _ =>
    uniform j (fun t => (Index.writerWork b (blockKeys K j) t : ℝ))

theorem expectedConstruction_eq (b : ℕ) (K : Keys B m) :
    expectedConstruction b K = construction b K :=
  construction_of_marginals b K id fun j f =>
    Halfspace.Tree.expect_apply (B := fun _ : Fin B => Halfspace.Tree.Tapes m) j f

end KVReads.Li
