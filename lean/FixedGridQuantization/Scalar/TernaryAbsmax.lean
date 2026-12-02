module

public import FixedGridQuantization.Scalar.Copies
public import FixedGridQuantization.Scalar.Diagonal
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! The matched nine-channel example under unrestricted and range-preserving
positive diagonal gauges. The Bool selects the plus or minus column in the paper. -/

@[expose] public section

namespace FixedGridQuantization.Scalar

open Matrix

noncomputable def matchedColumn (ε : ℝ) (plus : Bool) : Vec 9 :=
  let d := (1-ε)/4
  let s : ℝ := if plus then 1 else -1
  ![1, d, d, d, d, s*(3/8), -s*(1/8), -s*(1/8), -s*(1/8)]

noncomputable def matchedScales (plus : Bool) : PositiveScales 9 :=
  ⟨fun i ↦ if plus ∧ i = 5 then 3/5 else 1, fun i ↦ by dsimp only; split <;> norm_num⟩

/-- Both transformed factors keep their original absmax, including attainment
of the extremal magnitude on each side. -/
def KeepsAbsmax {k : ℕ} (a b : Vec k) (L : ℝ) (t : PositiveScales k) : Prop :=
  HasAbsmax (a ᵥ* (diagonalGauge t).val) L ∧ HasAbsmax ((diagonalGauge t)⁻¹.val *ᵥ b) L

theorem matchedColumn_target (ε : ℝ) (plus : Bool) :
    dotProduct (1 : Vec 9) (matchedColumn ε plus) = 2-ε := by
  cases plus <;> simp [dotProduct, matchedColumn, Fin.sum_univ_succ] <;> ring

theorem matchedColumn_magnitudes (ε : ℝ) (i : Fin 9) :
    |matchedColumn ε true i| = |matchedColumn ε false i| := by
  fin_cases i <;> norm_num [matchedColumn]

theorem matched_ternary_geometry {ε : ℝ} (hε : 0 ≤ ε) (hhalf : ε < 1/2) :
    MatchedColumnGeometry (matchedColumn ε true) (matchedColumn ε false) ∧
      HasAbsmax (1 : Vec 9) 1 ∧ ∀ plus, HasAbsmax (matchedColumn ε plus) 1 := by
  refine ⟨matchedColumnGeometry_of_magnitudes _ _ (matchedColumn_magnitudes ε),
    ⟨fun _ ↦ by simp, 0, by simp⟩, ?_⟩
  intro plus
  refine ⟨fun i ↦ ?_, 0, ?_⟩
  · rw [abs_le]
    cases plus <;> fin_cases i <;> norm_num [matchedColumn] <;> constructor <;> linarith
  · cases plus <;> norm_num [matchedColumn]

/-- The complete reachable intervals are [0,2] in the plus case and [−1,1]
in the minus case, with integers embedded in ℝ. -/
theorem matchedDiagonal_outputs {ε : ℝ} (hε : 0 ≤ ε) (hhalf : ε < 1/2) (plus : Bool) :
    Set.range (diagonalDecoded 1 (matchedColumn ε plus)) =
      if plus then intInterval 0 2 else intInterval (-1) 1 := by
  have hpos : positiveIndices 1 (matchedColumn ε plus) =
      if plus then ({0,5} : Finset (Fin 9)) else {0} := by
    ext i
    fin_cases i <;> cases plus <;>
      norm_num [positiveIndices, matchedColumn] <;> linarith
  have hneg : negativeIndices 1 (matchedColumn ε plus) =
      if plus then (∅ : Finset (Fin 9)) else {5} := by
    ext i
    fin_cases i <;> cases plus <;>
      norm_num [negativeIndices, matchedColumn] <;> linarith
  rw [unit_ternary_diagonal, hpos, hneg]
  cases plus <;> norm_num

/-- The sixth coefficient scales by 3/5 in the plus case. The identity suffices
in the minus case. Both witnesses retain a unit entry in each factor. -/
theorem matchedDiagonal_witness {ε : ℝ} (hε : 0 ≤ ε) (hhalf : ε < 1/2) (plus : Bool) :
    KeepsAbsmax 1 (matchedColumn ε plus) 1 (matchedScales plus) ∧
      diagonalDecoded 1 (matchedColumn ε plus) (matchedScales plus) = if plus then 2 else 1 := by
  have hleft (i : Fin 9) : ((1 : Vec 9) ᵥ* (diagonalGauge (matchedScales plus)).val) i =
      (matchedScales plus).val i := by simp [diagonalGauge, vecMul_diagonal]
  have hright (i : Fin 9) : (((diagonalGauge (matchedScales plus))⁻¹.val *ᵥ matchedColumn ε plus) i) =
      matchedColumn ε plus i / (matchedScales plus).val i := by
    simp [diagonalGauge, mulVec_diagonal, div_eq_mul_inv, mul_comm]
  constructor
  · refine ⟨⟨fun i ↦ ?_, 0, ?_⟩, ⟨fun i ↦ ?_, 0, ?_⟩⟩
    · rw [hleft]
      cases plus <;> fin_cases i <;> norm_num [matchedScales]
    · rw [hleft]
      cases plus <;> norm_num [matchedScales]
    · rw [hright, abs_le]
      cases plus <;> fin_cases i <;> norm_num [matchedScales, matchedColumn] <;> constructor <;> linarith
    · rw [hright]
      cases plus <;> norm_num [matchedScales, matchedColumn]
  · have hlo : ¬ (1-ε)/4 < -(1/2 : ℝ) := by linarith
    have hhi : ¬ (1/2 : ℝ) < (1-ε)/4 := by linarith
    rw [diagonalDecoded_eq_sum]
    cases plus <;>
      norm_num [diagonalChannel, Fin.sum_univ_succ, matchedColumn, matchedScales, ternary, hlo, hhi]

/-- The two-column optimized squared loss is 2ε² in the plus case and
2(1−ε)² in the minus case under either domain of positive diagonal gauges. -/
theorem matched_absmax_diagonal {ε : ℝ} (hε : 0 ≤ ε) (hhalf : ε < 1/2) (plus : Bool) :
    let b := matchedColumn ε plus
    let loss (t : PositiveScales 9) := pairedLoss ternary ternary 1 b (diagonalGauge t)
    let optimum := if plus then 2*ε^2 else 2*(1-ε)^2
    IsLeast (Set.range loss) optimum ∧
      IsLeast (loss '' {t | KeepsAbsmax 1 b 1 t}) optimum := by
  let b := matchedColumn ε plus
  let loss (t : PositiveScales 9) := pairedLoss ternary ternary 1 b (diagonalGauge t)
  let optimum := if plus then 2*ε^2 else 2*(1-ε)^2
  change IsLeast (Set.range loss) optimum ∧ IsLeast (loss '' {t | KeepsAbsmax 1 b 1 t}) optimum
  have value (t : PositiveScales 9) : loss t = 2*((2-ε)-diagonalDecoded 1 b t)^2 := by
    rw [show loss t = _ from pairedLoss_eq ternary ternary 1 b (diagonalGauge t) (fun _ ↦ ternary_neg _)]
    rw [show dotProduct (1 : Vec 9) b = _ from matchedColumn_target ε plus]
    rfl
  obtain ⟨hrange,hw⟩ := matchedDiagonal_witness hε hhalf plus
  have attains : loss (matchedScales plus) = optimum := by
    rw [value, show diagonalDecoded 1 b (matchedScales plus) = _ from hw]
    cases plus <;> dsimp [optimum] <;> ring
  have lower (t : PositiveScales 9) : optimum ≤ loss t := by
    have mem := Set.mem_range_self (f := diagonalDecoded 1 b) t
    rw [show Set.range (diagonalDecoded 1 b) = _ from matchedDiagonal_outputs hε hhalf plus] at mem
    rw [value]
    cases plus <;> obtain ⟨z, hz, he⟩ := mem <;>
      change _ ≤ z ∧ z ≤ _ at hz <;> obtain ⟨hl,hu⟩ := hz <;>
      rw [← he] <;> interval_cases z <;> dsimp [optimum] <;> norm_num <;> nlinarith
  exact ⟨⟨⟨_, attains⟩, fun _ ⟨t, ht⟩ ↦ ht ▸ lower t⟩,
    ⟨⟨_, hrange, attains⟩, fun _ ⟨t, _, ht⟩ ↦ ht ▸ lower t⟩⟩

end FixedGridQuantization.Scalar
