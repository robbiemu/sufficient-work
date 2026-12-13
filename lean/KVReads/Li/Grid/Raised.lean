module

public import KVReads.Li.Grid

/-! # Raising thresholds can only decrease the block caps

This is a sufficient regime for a supplied multi-level grid. It does
not transfer the accuracy theorem to larger thresholds. -/

@[expose] public section

namespace KVReads.Li

open Finset
open Halfspace (precision)

variable {B m H : ℕ} {v : Summary B H} {p : ℕ}

private theorem Grid.ratio_eq {l : Level} (hl : l.Valid) (p u : ℕ) :
    ratio u l = ((u:ℚ) / 2^p) / l.threshold p := by
  obtain ⟨hs,hk⟩ := hl
  rw [ratio, Level.threshold]
  field_simp

theorem Grid.cap_antitone {g g' : Grid H} (hg : Valid g) (hg' : Valid g')
    (h : ∀ i, (g i).threshold p ≤ (g' i).threshold p) (j : Fin B) :
    cap v g' p j ≤ cap v g p j := by
  apply div_le_div_of_nonneg_right _ (by positivity)
  apply Nat.cast_le.mpr
  unfold capNum
  apply min_le_min_left
  refine Finset.sup_le fun i hi => le_trans ?_
    (le_sup (f := fun t => ⌈ratio (v.upper j t) (g t) * (2:ℚ)^p⌉₊) hi)
  apply Nat.ceil_mono
  apply mul_le_mul_of_nonneg_right _ (by positivity)
  rw [ratio_eq (hg' i) p, ratio_eq (hg i) p]
  exact div_le_div_of_nonneg_left (by positivity) (Level.positive (hg i) p) (h i)

variable [NeZero B] [NeZero m] {s : Scores B m H}

/-- A simple score-independent example is to use levels at least 3B/k. -/
theorem Sound.raised_example (hv : Sound s v) (h : Fin H) :
    (paidLevel v h).threshold (precision (B*m)) ≤ 3*(B:ℚ)/sampleBudget H := by
  let p := precision (B*m)
  have hk := sampleBudget_pos h
  have hu : v.total h ≤ B * (2^p + 2) := by
    simpa [p, Summary.total] using (sum_le_sum (s := univ) fun j _ => hv.bounded j h)
  have hT : 1 ≤ 2^p := Nat.one_le_pow _ _ (by decide)
  have hs : v.total h ≤ B * (3 * 2^p) := hu.trans (Nat.mul_le_mul_left B (by omega))
  dsimp only [paidLevel, Level.threshold]
  rw [← div_div]
  apply div_le_div_of_nonneg_right _ (by positivity)
  rw [div_le_iff₀ (by positivity), mul_comm 3, mul_assoc]
  exact_mod_cast hs

end KVReads.Li
