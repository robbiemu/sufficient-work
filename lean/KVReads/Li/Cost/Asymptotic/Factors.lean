module

public import KVReads.Li.Cost.Asymptotic.Width
public import KVReads.Li.Cost.Growth

/-!
# Collecting the paid query terms

The paid cap sum depends only on H. The retries have a fixed geometric
moment. With B = m², each contributes one term proportional to m²
before charging the two width factors of degree ten.
-/

@[expose] public section

namespace KVReads.Li.Cost

open SharedMarks.ChargedBits (geometricMoment)

noncomputable section

def sampleFactor (H : ℕ) : ℝ :=
  2048 * (H+1:ℝ) * (widthFactor H:ℝ)^degree *
    ((1 + 2*(H+1:ℝ)*geometricMoment degree) + (1 + H * (sampleBudget H:ℝ)))

def setupFactor (H : ℕ) : ℝ :=
  ((1048576 * (H+1)^2 : ℕ):ℝ) * (widthFactor H:ℝ)^degree

theorem sampleFactor_nonneg (H : ℕ) : 0 ≤ sampleFactor H := by
  have := Marks.geometric_nonneg degree
  unfold sampleFactor
  positivity

theorem setupFactor_nonneg (H : ℕ) : 0 ≤ setupFactor H := by
  unfold setupFactor
  positivity

theorem sample_power (H m b : ℕ) :
    let w := tariffBits (m^2) m H b 0
    let s := sampleLimit (m^2) m H w (1 + H * (sampleBudget H:ℝ))
    0 ≤ s ∧ s ≤ sampleFactor H * (m:ℝ)^2 * (inputWidth m b)^degree := by
  have hg := Marks.geometric_nonneg degree
  simp only [sampleLimit, Nat.cast_pow]
  constructor
  · positivity
  · rw [← mul_add]
    refine (mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left (paid_powers H m b).2 (by positivity))
      (by positivity)).trans_eq ?_
    unfold sampleFactor
    ring

theorem overhead_power (H m b : ℕ) :
    (overhead H (tariffBits (m^2) m H b 0):ℝ) ≤ setupFactor H * (inputWidth m b)^degree := by
  rw [overhead, Nat.cast_mul, Nat.cast_pow, setupFactor, mul_assoc]
  exact mul_le_mul_of_nonneg_left (paid_powers H m b).1 (Nat.cast_nonneg _)

private theorem window_power (W m b : ℕ) (hm : 1 ≤ m) :
    ((m^2:ℕ):ℝ) + W + 1 ≤ (W+2:ℝ) * (m:ℝ)^2 * (inputWidth m b)^degree := by
  have hm' : (1:ℝ) ≤ m := by exact_mod_cast hm
  have h₂ : (1:ℝ) ≤ (m:ℝ)^2 := one_le_pow₀ hm'
  refine le_trans ?_ (le_mul_of_one_le_right (by positivity)
    (one_le_pow₀ (one_le_inputWidth m b)))
  rw [Nat.cast_pow]
  linarith only [h₂, mul_le_mul_of_nonneg_left h₂ (Nat.cast_nonneg (α := ℝ) W)]

/-- A fixed window adds to the coefficient of the m² term. -/
theorem support_power (H W m b : ℕ) (hm : 1 ≤ m) :
    let w := tariffBits (m^2) m H b 0
    let x := ((m^2:ℕ):ℝ) + W + 1 + sampleLimit (m^2) m H w (1 + H * (sampleBudget H:ℝ))
    0 ≤ x ∧ x ≤ (W+2+sampleFactor H) * (m:ℝ)^2 * (inputWidth m b)^degree := by
  obtain ⟨hs, hs'⟩ := sample_power H m b
  exact ⟨add_nonneg (by positivity) hs,
    (add_le_add (window_power W m b hm) hs').trans_eq (by ring)⟩

/-- All work outside the integer search is bounded by the same query
exponent. Its two degree-ten width factors multiply. -/
theorem extra_power (H W m b : ℕ) (hm : 1 ≤ m) :
    let w := tariffBits (m^2) m H b 0
    let s := sampleLimit (m^2) m H w (1 + H * (sampleBudget H:ℝ))
    (overhead H w:ℝ) * (((m^2:ℕ):ℝ) + W + 1 + s) ≤
      setupFactor H * (W+2+sampleFactor H) * (m:ℝ)^(2 + Halfspace.alpha) *
        (inputWidth m b)^20 := by
  have hu : 0 ≤ inputWidth m b := zero_le_one.trans (one_le_inputWidth m b)
  have ha := setupFactor_nonneg H
  have hc := sampleFactor_nonneg H
  obtain ⟨hs, hs'⟩ := support_power H W m b hm
  have hm' := mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_left (square_le_power hm)
      (by positivity : (0:ℝ) ≤ W+2+sampleFactor H))
    (by positivity : 0 ≤ (inputWidth m b)^degree)
  refine (mul_le_mul (overhead_power H m b) (hs'.trans hm') hs (by positivity)).trans_eq ?_
  unfold degree
  ring

theorem index_power (H m b : ℕ) :
    ((m^2:ℕ):ℝ) * Index.queryLimit H m b ≤
      Index.queryConstant H * (m:ℝ)^(2 + Halfspace.alpha) * (inputWidth m b)^20 := by
  have hc := Index.queryConstant_nonneg H
  rw [Index.queryLimit, Nat.cast_pow, ← square_mul_alpha]
  calc
    _ = Index.queryConstant H * ((m:ℝ)^2 * (m:ℝ)^Halfspace.alpha) * (inputWidth m b)^6 := by
      unfold inputWidth
      ring
    _ ≤ _ := mul_le_mul_of_nonneg_left
      (pow_le_pow_right₀ (one_le_inputWidth m b) (by decide)) (by positivity)

end
end KVReads.Li.Cost
