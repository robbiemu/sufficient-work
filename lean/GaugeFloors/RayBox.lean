module

public import GaugeFloors.RayBox.Independent
public import GaugeFloors.RayBox.MarginalRepair
public import Mathlib.Topology.Instances.Matrix
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! The full-dimensional fixed-axis neighborhood from the robust separation theorem. -/

@[expose] public section

namespace GaugeFloors.Stochastic

open FixedGridQuantization Matrix RayBoxRepair
open scoped BigOperators

private noncomputable def rightFactor (K : Plane ℝ) : Plane ℝ :=
  !![(3*K 0 0-K 1 0)/2, (3*K 0 1-K 1 1)/2;
     (3*K 1 0-K 0 0)/2, (3*K 1 1-K 0 1)/2]

private theorem rightFactor_exact (K : Plane ℝ) : ray (1/4) * rightFactor K = K := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num [ray, rightFactor, Matrix.mul_apply, Fin.sum_univ_two] <;> ring

private theorem rightFactor_change {K : Plane ℝ} (hK : RayBox (3/8) (1/128) K) (i j : Fin 2) :
    |rightFactor K i j - ray (1/4) i j| ≤ 1/64 := by
  obtain ⟨⟨h₀,h₁⟩,⟨h₂,h₃⟩,⟨h₄,h₅⟩,⟨h₆,h₇⟩⟩ := rayBox_constraints hK
  apply abs_le.mpr
  fin_cases i <;> fin_cases j <;> norm_num [rightFactor, ray] <;> constructor <;> linarith

private theorem mode_cost (K : Plane ℝ) (b : Bool) :
    cost K (modeCode b) (modeCode b) = matrixLoss K 1 := by
  have he : modeCode b * modeCode b = 1 := by
    cases b
    · exact permutationSwapCode_sq
    · exact one_mul _
  have hcast : (1 : Plane ℤ).map (Int.cast : ℤ → ℝ) = 1 := by
    ext i j
    by_cases hij : i = j <;> simp [Matrix.one_apply, hij]
  simp only [cost, he, hcast]

/-- A single bit change in the right permutation changes one product entry. -/
private theorem flip_cost {K : Plane ℝ} (hK : RayBox (3/8) (1/128) K) (b : Bool) (c : Cell) :
    cost K (modeCode b) (flip (modeCode b) c) ≤ matrixLoss K 1 + 17/64 := by
  obtain ⟨⟨h₀,h₁⟩,⟨h₂,h₃⟩,⟨h₄,h₅⟩,⟨h₆,h₇⟩⟩ := rayBox_constraints hK
  simp only [cost, matrixLoss, Matrix.map_apply, Matrix.mul_apply, Fin.sum_univ_two]
  rcases c with ⟨i,j⟩
  cases b <;> fin_cases i <;> fin_cases j <;>
    norm_num [modeCode, RayBoxRepair.flip, permutationSwapCode] <;> linarith

/-- The box is strictly inside the entrywise unit interval and consists of
invertible targets. Both statements include the boundary of the box. -/
theorem rayBox_inRange_invertible {K : Plane ℝ} (hK : RayBox (3/8) (1/128) K) :
    (∀ i j, 0 < K i j ∧ K i j < 1) ∧ IsUnit K.det := by
  obtain ⟨⟨h₀,h₁⟩,⟨h₂,h₃⟩,⟨h₄,h₅⟩,⟨h₆,h₇⟩⟩ := rayBox_constraints hK
  refine ⟨fun i j ↦ ?_, isUnit_iff_ne_zero.mpr (ne_of_gt ?_)⟩
  · fin_cases i <;> fin_cases j <;> norm_num <;> constructor <;> linarith
  · rw [Matrix.det_fin_two]
    have hdi := mul_le_mul h₀ h₂ (by linarith) (by linarith)
    have hof := mul_le_mul h₅ h₇ (by linarith) (by linarith)
    linarith only [hdi,hof]

/-- For every target in the box the fixed left factor and a six-atom joint
adjacent rounding attain risk at most the identity loss plus (17/1024). -/
theorem rayBox_coupled_upper {K : Plane ℝ} (hK : RayBox (3/8) (1/128) K) :
    ∃ r ∈ CoupledValues K, r ≤ matrixLoss K 1 + 17/1024 := by
  let X := ray (1/4)
  let Y := rightFactor K
  let D := Y-X
  have he (c : Cell) : amount D c ≤ 1/64 := rightFactor_change hK c.1 c.2
  have hsmall : ∑ c, amount D c ≤ 1/16 := by
    calc
      _ ≤ ∑ _ : Cell, (1/64 : ℝ) := Finset.sum_le_sum fun c _ ↦ he c
      _ = _ := by norm_num [Cell, Fintype.card_prod]
  have hD : ∑ c, amount D c ≤ 1/4 := by linarith
  let μ := law D hD
  have hx (i j : Fin 2) : X i j ∈ Set.Icc (1/4) (3/4) := by
    fin_cases i <;> fin_cases j <;> norm_num [X, ray]
  have hy (i j : Fin 2) : 0 < Y i j ∧ Y i j < 1 := by
    obtain ⟨lo,hi⟩ := hx i j
    have hh : |Y i j - X i j| ≤ 1/64 := he (i,j)
    exact ⟨by linarith [(abs_le.mp hh).1], by linarith [(abs_le.mp hh).2]⟩
  have clip_eq {x : ℝ} (h₀ : 0 < x) (h₁ : x < 1) : clip x = x := by
    simp [clip, max_eq_right (by linarith : -1 ≤ x), min_eq_right h₁.le]
  have adj {x : ℝ} (hp : 0 < x) {z : ℤ} (hz : z = 0 ∨ z = 1) : Adjacent x z := by
    rcases hz with rfl | rfl <;> simp [Adjacent, hp]
  let U : Rounding μ X :=
    { code := leftCode D
      adjacent := by
        intro a i j
        have pos : 0 < X i j := by linarith [(hx i j).1]
        rcases a with b | c
        · exact adj pos (mode_binary b i j)
        · exact adj pos (mode_binary (donor D c) i j)
      marginal := by
        intro i j
        rw [clip_eq (by linarith [(hx i j).1]) (by linarith [(hx i j).2])]
        exact left_marginal D hD i j }
  let V : Rounding μ Y :=
    { code := rightCode D
      adjacent := fun a i j ↦ adj (hy i j).1 (repaired_binary D a i j)
      marginal := by
        intro i j
        rw [clip_eq (hy i j).1 (hy i j).2]
        change (law D hD).expect _ = _
        rw [right_marginal]
        change X i j + (Y i j - X i j) = Y i j
        abel }
  refine ⟨coupledRisk K U V, ⟨X,Y,rightFactor_exact K,Atom,inferInstance,μ,U,V,rfl⟩, ?_⟩
  change (law D hD).expect (fun a ↦ cost K (leftCode D a) (rightCode D a)) ≤ _
  rw [law_expect]
  simp only [leftCode, rightCode, Sum.elim_inl, Sum.elim_inr, mode_cost]
  have total : (∑ c, amount D c *
      (cost K (modeCode (donor D c)) (flip (modeCode (donor D c)) c) - matrixLoss K 1)) ≤
        (1/16)*(17/64) := by
    calc
      _ ≤ ∑ c, amount D c * (17/64) := Finset.sum_le_sum fun c _ ↦
        mul_le_mul_of_nonneg_left (by linarith only [flip_cost hK (donor D c) c]) (abs_nonneg _)
      _ ≤ _ := by rw [← Finset.sum_mul]; exact mul_le_mul_of_nonneg_right hsmall (by norm_num)
  linarith only [total]

/-- An actual joint law beats every independent-factor risk by at least
(277/4096), uniformly over all four real target entries and refactorizations. -/
theorem rayBox_robust_separation {K : Plane ℝ} (hK : RayBox (3/8) (1/128) K) :
    ∃ r ∈ CoupledValues K, r ≤ matrixLoss K 1 + 17/1024 ∧
      ∀ s ∈ IndependentValues K false, r + 277/4096 ≤ s := by
  obtain ⟨r,hr,hu⟩ := rayBox_coupled_upper hK
  refine ⟨r,hr,hu,?_⟩
  rintro s ⟨X,Y,hXY,Ω,Λ,_,_,μ,ν,U,V,_,rfl⟩
  linarith only [hu,rayBox_independent_lower hK hXY U V]

/-- The same numerical gap holds between the optimized infima. -/
theorem rayBox_infimum_gap {K : Plane ℝ} (hK : RayBox (3/8) (1/128) K) :
    sInf (CoupledValues K) + 277/4096 ≤ sInf (IndependentValues K false) := by
  obtain ⟨r,hr,_,hs⟩ := rayBox_robust_separation hK
  have lower : BddBelow (CoupledValues K) := by
    refine ⟨0,?_⟩
    rintro s ⟨X,Y,_,Ω,_,μ,U,V,rfl⟩
    rw [← μ.expect_const 0]
    exact μ.expect_mono fun a ↦ matrixLoss_nonneg _ _
  have hn : (IndependentValues K false).Nonempty := by
    obtain ⟨X,Y,hXY,Ω,_,μ,U,V,_⟩ := hr
    exact ⟨_,X,Y,hXY,Ω,Ω,inferInstance,inferInstance,μ,μ,U,V,by simp,rfl⟩
  exact (add_le_add (csInf_le lower hr) (le_refl (277/4096 : ℝ))).trans (le_csInf hn hs)

/-- The strict entrywise box is a nonempty open set in the space of all real
two-by-two matrices. Every target in it has the stated optimized gap. -/
theorem rayBox_open_region :
    let region := {K : Plane ℝ | ∀ i j, |K i j - ray (3/8) i j| < 1/128}
    IsOpen region ∧ region.Nonempty ∧ ∀ K ∈ region,
      sInf (CoupledValues K) + 277/4096 ≤ sInf (IndependentValues K false) := by
  dsimp only
  refine ⟨?_,⟨ray (3/8),fun _ _ ↦ by norm_num⟩,fun K hK ↦ ?_⟩
  · simp only [Set.ofPred_forall]
    apply isOpen_iInter_of_finite
    intro i
    apply isOpen_iInter_of_finite
    intro j
    apply isOpen_lt _ continuous_const
    exact (((continuous_apply_apply i j).sub continuous_const).abs)
  · exact rayBox_infimum_gap fun i j ↦ (hK i j).le

end GaugeFloors.Stochastic
