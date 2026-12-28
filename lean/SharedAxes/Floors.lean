module

public import SharedAxes.Nuclear
public import SharedAxes.Rounding

/-! Simultaneous equality for the entrywise lower bounds and necessity for actual joint laws. -/

@[expose] public section

namespace SharedAxes

open Matrix FixedGridQuantization GaugeFloors.Stochastic
open scoped BigOperators

variable {m n k a b : ℕ}

/-- The sum of the singular values less the squared Frobenius norm. -/
noncomputable def nuclearFloor (C : Matrix (Fin m) (Fin n) ℝ) : ℝ :=
  nuclearNorm C - pairing C C

theorem nuclearFloor_formula (C : Matrix (Fin m) (Fin n) ℝ) :
    nuclearFloor C = ∑ i : Fin n, C.toEuclideanLin.singularValues i *
      (1 - C.toEuclideanLin.singularValues i) := by
  rw [nuclearFloor,nuclearNorm,pairing_singular,← Finset.sum_sub_distrib]
  simp only [mul_sub,mul_one,sq]

theorem matrixLoss_inAxes (P : Axes m) (C Z : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n) :
    matrixLoss (inAxes P C Q) (inAxes P Z Q) = matrixLoss C Z := by
  have h (X Y : Matrix (Fin m) (Fin n) ℝ) : matrixLoss X Y = pairing (X - Y) (X - Y) := by
    simp only [matrixLoss, pairing, Matrix.sub_apply, sq]
  have hsub : inAxes P C Q - inAxes P Z Q = inAxes P (C - Z) Q := by
    simp [inAxes, Matrix.mul_sub, Matrix.sub_mul]
  rw [h, h, hsub, pairing_inAxes]

/-- Reversing the outer bases before measuring the error gives the same squared loss. -/
theorem matrixLoss_decode (P : Axes m) (C Z : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n) :
    matrixLoss C (fromAxes P Z Q) = matrixLoss (inAxes P C Q) Z := by
  rw [← matrixLoss_inAxes P C (fromAxes P Z Q) Q, inAxes_fromAxes]

theorem entryFloor_inAxes (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n) :
    entrywiseVarianceFloor (inAxes P C Q) = entrySum (inAxes P C Q) - pairing C C := by
  rw [← pairing_inAxes P C C Q]
  simp only [entrywiseVarianceFloor, entrySum, pairing, Finset.sum_sub_distrib, sq]

theorem nuclearFloor_le_entryFloor (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n) :
    nuclearFloor C ≤ entrywiseVarianceFloor (inAxes P C Q) := by
  rw [entryFloor_inAxes]
  exact sub_le_sub_right (nuclear_le_entrySum_inAxes P C Q) _

theorem entryFloor_eq_nuclear_iff (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n) :
    entrywiseVarianceFloor (inAxes P C Q) = nuclearFloor C ↔ PartialMatching (inAxes P C Q) := by
  rw [entryFloor_inAxes, nuclearFloor, sub_left_inj, entrySum_eq_nuclear_iff]

/-- Both entrywise bounds are individually sharp at the same shared axes exactly at commutation. -/
theorem common_entry_floors_iff (C : Matrix (Fin m) (Fin a) ℝ) (D : Matrix (Fin m) (Fin b) ℝ) :
    (∃ (P : Axes m) (Q : Axes a) (R : Axes b),
      entrywiseVarianceFloor (inAxes P C Q) = nuclearFloor C ∧
      entrywiseVarianceFloor (inAxes P D R) = nuclearFloor D) ↔ Commute (gram C) (gram D) := by
  simp only [entryFloor_eq_nuclear_iff, matching_axes_iff_commuting_grams]

theorem nuclearFloor_le_risk {Ω : Type*} [Fintype Ω] {μ : Law Ω}
    {X : Matrix (Fin m) (Fin k) ℝ} {Y : Matrix (Fin k) (Fin n) ℝ}
    (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n)
    (U : Rounding μ X) (V : Rounding μ Y) (hm : ProductMean (inAxes P C Q) U V) :
    nuclearFloor C ≤ coupledRisk (inAxes P C Q) U V :=
  (nuclearFloor_le_entryFloor P C Q).trans (entryFloor_le_coupledRisk _ U V hm)

theorem matching_of_risk_eq_nuclear {Ω : Type*} [Fintype Ω] {μ : Law Ω}
    {X : Matrix (Fin m) (Fin k) ℝ} {Y : Matrix (Fin k) (Fin n) ℝ}
    (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ) (Q : Axes n)
    (U : Rounding μ X) (V : Rounding μ Y) (hm : ProductMean (inAxes P C Q) U V)
    (he : coupledRisk (inAxes P C Q) U V = nuclearFloor C) : PartialMatching (inAxes P C Q) :=
  (entryFloor_eq_nuclear_iff P C Q).mp
    (le_antisymm ((entryFloor_le_coupledRisk _ U V hm).trans he.le) (nuclearFloor_le_entryFloor P C Q))

end SharedAxes
