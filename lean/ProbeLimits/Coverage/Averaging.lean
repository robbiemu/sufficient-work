module

public import ProbeLimits.Coverage.Flip
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.Tactic.Linarith

/-! Integrate the fixed-tape injection using only the original approval events.
There is no measurability assumption on the ID left unread. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Coverage

open Finset Neighbors FullPanels MeasureTheory

variable {Ω Reply : Type*} [MeasurableSpace Ω] (μ : Measure Ω) [IsFiniteMeasure μ]
variable (g : Signs → Oracle Reply) (trees : Ω → Policy Reply)

def event (s : Signs) : Set Ω := {ω | accepts g (trees ω) s}

private theorem total_acceptance (family : Finset Signs)
    (meas : ∀ s ∈ family, MeasurableSet (event g trees s)) :
    Integrable (fun ω ↦ (#{s ∈ family | accepts g (trees ω) s} : ℝ)) μ ∧
    (∫ ω, (#{s ∈ family | accepts g (trees ω) s} : ℝ) ∂μ) =
        ∑ s ∈ family, μ.real (event g trees s) := by
  let f (s : Signs) := (event g trees s).indicator (1 : Ω → ℝ)
  have hi (s) (hs : s ∈ family) : Integrable (f s) μ :=
    (integrable_const (1 : ℝ)).indicator (meas s hs)
  have replace (ω) : (#{s ∈ family | accepts g (trees ω) s} : ℝ) =
      ∑ s ∈ family, f s ω := by
    simp only [f, Set.indicator, Pi.one_apply, event, Set.mem_ofPred_eq]
    rw [sum_boole]
  simp_rw [replace]
  refine ⟨integrable_finsetSum family hi, ?_⟩
  rw [integral_finsetSum family hi]
  exact sum_congr rfl fun s hs ↦ integral_indicator_one (meas s hs)

-- Keep the binomial argument symbolic so conversion never enumerates a layer.
private theorem three_layers (L : ℕ → Finset Signs)
    (size : ∀ n, (L n).card = Nat.choose 64 n)
    (A : Finset Signs) (e : A = L 31 ∪ L 33) :
    33 * A.card ≤ 64 * (L 32).card := by
  have ratio : (L 32).card * 32 = (L 31).card * 33 := by
    simp only [size]
    exact Nat.choose_succ_right_eq 64 31
  have symm : (L 33).card = (L 31).card := by
    simp only [size]
    exact Nat.choose_symm (show 31 ≤ 64 by decide)
  rw [e]
  have h := card_union_le (L 31) (L 33)
  omega

theorem adjacent_size : 33 * adjacent.card ≤ 64 * (layer 32).card :=
  three_layers layer (fun n ↦ by simp [layer]) adjacent rfl

/-- No strategy using fewer than 64 rows can approve more than 16/165 of the
balanced signings on average if each adjacent signing has risk at most 1/20. -/
theorem average_bound
    (locality : ∀ s i j, j ≠ i → g s j = g (flip i s) j)
    (cap : ∀ ω s, s ∈ layer 32 → (queried (trees ω) (g s)).card < 64)
    (meas : ∀ s, s ∈ layer 32 ∨ s ∈ adjacent → MeasurableSet (event g trees s))
    (safe : ∀ s ∈ adjacent, μ.real (event g trees s) ≤ 1/20) :
    ∑ s ∈ layer 32, μ.real (event g trees s) ≤ (layer 32).card * (16/165 : ℝ) := by
  obtain ⟨hb, eb⟩ := total_acceptance μ g trees (layer 32) (fun s h ↦ meas s (.inl h))
  obtain ⟨hn, en⟩ := total_acceptance μ g trees adjacent (fun s h ↦ meas s (.inr h))
  have lower : ∑ s ∈ layer 32, μ.real (event g trees s) ≤
      ∑ s ∈ adjacent, μ.real (event g trees s) := by
    rw [← eb, ← en]
    exact integral_mono hb hn fun ω ↦
      Nat.cast_le.mpr (accepted_injection g (trees ω) locality (cap ω))
  apply lower.trans
  refine (sum_le_sum safe).trans ?_
  rw [sum_const, nsmul_eq_mul]
  have h : 33 * (adjacent.card : ℝ) ≤ 64 * ((layer 32).card : ℝ) := by
    exact_mod_cast adjacent_size
  linarith

theorem one_panel
    (locality : ∀ s i j, j ≠ i → g s j = g (flip i s) j)
    (cap : ∀ ω s, s ∈ layer 32 → (queried (trees ω) (g s)).card < 64)
    (meas : ∀ s, s ∈ layer 32 ∨ s ∈ adjacent → MeasurableSet (event g trees s))
    (safe : ∀ s ∈ adjacent, μ.real (event g trees s) ≤ 1/20) :
    ∃ s ∈ layer 32, μ.real (event g trees s) ≤ 16/165 := by
  by_contra! h
  have pos : (layer 32).Nonempty := by
    rw [← card_pos, layer, card_powersetCard]
    exact Nat.choose_pos (by simp)
  have contra := Finset.sum_lt_sum_of_nonempty pos h
  rw [sum_const, nsmul_eq_mul] at contra
  exact (average_bound μ g trees locality cap meas safe).not_gt contra

end ProbeLimits.Coverage
