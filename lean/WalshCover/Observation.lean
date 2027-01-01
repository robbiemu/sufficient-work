module

public import Mathlib.Data.Matrix.Mul
public import Mathlib.Basic.Real.Basic

/-! # Fixed observations in a real matrix -/

@[expose] public section

namespace WalshCover

/-- A fixed set of observations must see a nonzero input and output together. -/
def Hits {ι : Type} [Fintype ι] (A : Matrix ι ι ℝ) (N : ι → Finset ι) : Prop :=
  ∀ f : ι → ℝ, f ≠ 0 → ∃ x y, y ∈ N x ∧ f x ≠ 0 ∧ A.mulVec f y ≠ 0

/-- The one-column test forces a neighbor at every left vertex. -/
theorem Hits.nonempty {ι : Type} [Fintype ι] [DecidableEq ι] {A : Matrix ι ι ℝ}
    {N : ι → Finset ι} (hit : Hits A N) (x : ι) : (N x).Nonempty := by
  have hx : (Pi.single x 1 : ι → ℝ) ≠ 0 := by
    intro h
    simpa using congrFun h x
  obtain ⟨w, y, hy, hw, _⟩ := hit _ hx
  have : w = x := by
    by_contra h
    exact hw (Pi.single_eq_of_ne h _)
  exact ⟨y, this ▸ hy⟩

/-- In the change `A ↦ A + (Af)fᵀ`, precisely the support rectangle changes. -/
theorem hits_iff_detects {ι : Type} [Fintype ι] (A : Matrix ι ι ℝ) (N : ι → Finset ι) :
    Hits A N ↔ ∀ f : ι → ℝ, f ≠ 0 → ∃ x y, y ∈ N x ∧
      (A + Matrix.vecMulVec (A.mulVec f) f) y x ≠ A y x := by
  simp only [Hits, Matrix.add_apply, Matrix.vecMulVec_apply, add_ne_left, mul_ne_zero_iff]
  simp only [and_comm]

end WalshCover
