module

public import SharedAxes.Realization
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The coordinate-image hypothesis in the lifting lemma supplies all needed
preimages. The active coordinates need not be consecutive. -/

@[expose] public section

noncomputable section

namespace SharedAxes

open Matrix Finset GaugeFloors.Stochastic

variable {m n k : ℕ}

/-- A coordinate subspace is the range of a diagonal selector. Lifting
its columns gives exactly the two equations used by the construction. -/
theorem coordinate_equations (X : Matrix (Fin m) (Fin k) ℝ) (I : Finset (Fin m))
    (hr : ∀ y, y ∈ X.toLin'.range ↔ ∀ i ∉ I, y i = 0) :
    ∃ (d : Fin m → ℝ) (H : Matrix (Fin k) (Fin m) ℝ),
      diagonal d * X = X ∧ X * H = diagonal d := by
  let d (i : Fin m) : ℝ := if i ∈ I then 1 else 0
  have lifts (j : Fin m) : ∃ v, X *ᵥ v = (diagonal d).col j := by
    change (diagonal d).col j ∈ X.toLin'.range
    apply (hr _).mpr
    intro i hi
    simp [col_apply,diagonal_apply,d,hi]
  choose v hv using lifts
  refine ⟨d,Matrix.of fun i j ↦ v j i,?_,?_⟩
  · ext i j
    rw [diagonal_mul]
    by_cases e : i ∈ I
    · simp [d,e]
    have hj : X.col j ∈ X.toLin'.range :=
      ⟨Pi.single j 1, by simp [Matrix.toLin'_apply]⟩
    have hz : X i j = 0 := (hr _).mp hj i e
    rw [hz,mul_zero]
  · ext i j
    exact congrFun (hv j) i

/-- Lemma 3 with the coordinate-image assumption alone. -/
theorem lift_coordinate_image {a b : ℕ}
    (A : Matrix (Fin m) (Fin k) ℝ) (B : Matrix (Fin k) (Fin a) ℝ)
    (D : Matrix (Fin k) (Fin b) ℝ) (hB : Contraction (A * B)) (hD : Contraction (A * D))
    (P : Axes m) (Q : Axes a) (R : Axes b) (I : Finset (Fin m))
    (hr : ∀ y, y ∈ (P.valᵀ * A).toLin'.range ↔ ∀ i ∉ I, y i = 0) :
    ∃ π : Policy A B D, π.output = P ∧ π.rightOne = Q ∧ π.rightTwo = R ∧
      π.lossOne = entrywiseVarianceFloor (inAxes P (A * B) Q) ∧
      π.lossTwo = entrywiseVarianceFloor (inAxes P (A * D) R) := by
  obtain ⟨d,H,fix,lift⟩ := coordinate_equations _ I hr
  exact realize_entry_floors A B D hB hD P Q R d H fix lift

end SharedAxes
