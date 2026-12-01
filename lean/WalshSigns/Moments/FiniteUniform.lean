module

public import WalshSigns.Definitions
public import Mathlib.Probability.Distributions.Uniform
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! # Finite uniform probabilities and independent coordinates -/

public section

namespace WalshSigns

variable {Ω J : Type*} [Fintype Ω] [Fintype J]

theorem avg_mono {f g : Ω → ℝ} (h : ∀ s, f s ≤ g s) : avg f ≤ avg g :=
  div_le_div_of_nonneg_right (Finset.sum_le_sum fun s _ => h s) (Nat.cast_nonneg _)

theorem avg_add (f g : Ω → ℝ) : avg (fun s => f s + g s) = avg f + avg g := by
  rw [avg, Finset.sum_add_distrib, add_div]
  rfl

theorem avg_const_mul (a : ℝ) (f : Ω → ℝ) : avg (fun s => a * f s) = a * avg f := by
  simp only [avg, ← Finset.mul_sum]
  ring

theorem avg_const [Nonempty Ω] (a : ℝ) : avg (fun _ : Ω => a) = a := by
  have hd : (Fintype.card Ω : ℝ) ≠ 0 := by exact_mod_cast (Fintype.card_pos (α := Ω)).ne'
  simp [avg, mul_div_cancel_left₀ _ hd]

theorem avg_sum (f : J → Ω → ℝ) : avg (fun s => ∑ j, f j s) = ∑ j, avg (f j) := by
  simp only [avg, ← Finset.sum_div, Finset.sum_comm (γ := Ω)]

/-- A uniform draw of a finite function has independent uniform coordinates. -/
theorem avg_prod_coordinates [DecidableEq J] (f : J → Ω → ℝ) :
    avg (fun s : J → Ω => ∏ j, f j (s j)) = ∏ j, avg (f j) := by
  classical
  simp only [avg, ← Fintype.prod_sum, Finset.prod_div_distrib, Finset.prod_const,
    Finset.card_univ, Fintype.card_fun, Nat.cast_pow]

/-- Probability of an event under a uniform draw from a finite type. -/
@[expose] noncomputable def uniformProbability (A : Set Ω) : ℝ := by
  classical exact avg (fun s => if s ∈ A then 1 else 0)

open scoped Classical in
theorem uniformProbability_eq_card (A : Set Ω) :
    uniformProbability A = ((Finset.univ.filter (· ∈ A)).card : ℝ) / Fintype.card Ω := by
  simp [uniformProbability, avg]

/-- The finite average of the event indicator is Mathlib's uniform probability measure. -/
theorem uniformProbability_eq_measure [MeasurableSpace Ω] [MeasurableSingletonClass Ω] (A : Set Ω) :
    uniformProbability A = (MeasureTheory.Measure.uniformOfFinset (Finset.univ : Finset Ω)).real A := by
  classical
  rw [uniformProbability_eq_card, MeasureTheory.measureReal_def,
    MeasureTheory.Measure.uniformOfFinset_apply, ENNReal.toReal_div]
  simp

theorem uniformProbability_nonneg (A : Set Ω) : 0 ≤ uniformProbability A := by
  rw [uniformProbability_eq_card]
  positivity

theorem uniformProbability_le_one [Nonempty Ω] (A : Set Ω) : uniformProbability A ≤ 1 := by
  classical
  rw [uniformProbability_eq_card]
  have hcard : (0 : ℝ) < Fintype.card Ω := by exact_mod_cast (Fintype.card_pos (α := Ω))
  apply (div_le_one hcard).mpr
  exact_mod_cast Finset.card_filter_le (s := (Finset.univ : Finset Ω)) (· ∈ A)

theorem uniformProbability_compl [Nonempty Ω] (A : Set Ω) :
    uniformProbability Aᶜ = 1 - uniformProbability A := by
  classical
  apply eq_sub_iff_add_eq.mpr
  rw [uniformProbability, uniformProbability, ← avg_add]
  calc
    _ = avg (fun _ : Ω => 1) := by
      congr 1
      funext s
      by_cases hs : s ∈ A <;> simp [hs]
    _ = 1 := avg_const _

/-- The union bound on a finite uniform sample space. -/
theorem uniformProbability_exists_le_sum (A : J → Set Ω) :
    uniformProbability {s | ∃ j, s ∈ A j} ≤ ∑ j, uniformProbability (A j) := by
  classical
  unfold uniformProbability
  rw [← avg_sum]
  apply avg_mono
  intro s
  by_cases h : ∃ j, s ∈ A j
  · obtain ⟨j, hj⟩ := h
    simp only [Set.mem_ofPred_eq, ite_eq_left (show ∃ j, s ∈ A j from ⟨j, hj⟩)]
    have ht := Finset.single_le_sum (f := fun i => if s ∈ A i then (1 : ℝ) else 0)
      (fun _ _ => by positivity) (Finset.mem_univ j)
    simpa only [ite_eq_left hj] using ht
  · simp only [Set.mem_ofPred_eq, ite_eq_right h]
    exact Finset.sum_nonneg fun _ _ => by positivity

/-- Probability that every coordinate of an independent tuple satisfies its event. -/
theorem uniformProbability_forall_coordinates [DecidableEq J] (A : J → Set Ω) :
    uniformProbability {s : J → Ω | ∀ j, s j ∈ A j} = ∏ j, uniformProbability (A j) := by
  classical
  unfold uniformProbability
  rw [← avg_prod_coordinates]
  congr 1
  funext s
  by_cases h : ∀ j, s j ∈ A j
  · simp [h]
  · obtain ⟨j, hj⟩ := not_forall.mp h
    simp only [Set.mem_ofPred_eq, ite_eq_right h]
    exact (Finset.prod_eq_zero (Finset.mem_univ j) (by simp [hj])).symm

end WalshSigns
