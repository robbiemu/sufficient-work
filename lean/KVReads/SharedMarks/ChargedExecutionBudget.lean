module

public import KVReads.SharedMarks.ChargedWorkMeasure
public import KVReads.SharedMarks.ChargedBitsGrid
public import KVReads.SharedMarks.ChargedBitsFair

/-!
# The charges of the executed precision stages

A retry is reached exactly when all preceding stages are ambiguous. A
length-uniform dominating ambiguity event is used for gap queries whose
remaining count was chosen from the preceding rows.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedWorkMeasure

open ChargedBits ChargedRefinement ChargedGrid ChargedLevelArithmetic

noncomputable section

/-- The first executed stage and the charges of all reached retries.
Stage zero includes prefix initialization. Each following stage can
include the cost of appending one bit. -/
def executedCharge (E : ℕ → Set ℝ) (fee : ℕ → ℝ → ℝ≥0∞) (w : ℝ) : ℝ≥0∞ :=
  fee 0 w + ∑' r, (retryEvent E r).indicator (fee (r+1)) w

theorem executedCharge_le (E F : ℕ → Set ℝ) (fee : ℕ → ℝ → ℝ≥0∞)
    (C : ℝ≥0∞) (a : ℝ) (d : ℕ) (w : ℝ)
    (hEF : ∀ r, E r ⊆ F r)
    (hfirst : fee 0 w ≤ C * ENNReal.ofReal (a^d))
    (hrest : ∀ r : ℕ, fee (r+1) w ≤ C * ENNReal.ofReal ((a+r)^d)) :
    executedCharge E fee w ≤ C * stageBudget F a d w := by
  unfold executedCharge stageBudget retryWork
  rw [mul_add, ← ENNReal.tsum_mul_left]
  refine add_le_add hfirst (tsum_le_tsum fun r => ?_)
  by_cases hr : w ∈ retryEvent E r
  · have hF : w ∈ retryEvent F r := by
      simp only [retryEvent, mem_iInter] at hr ⊢
      exact fun i => hEF _ (hr i)
    simpa only [Set.indicator_of_mem hr, Set.indicator_of_mem hF] using hrest r
  · simp [hr]

/-- The tariff also pays reading and maintaining the binary prefix. The
quadratic schoolbook charge for each of at most b shift/add steps is
majorized by this cubic allowance. -/
def prefixTariff (b : ℕ) : ℕ := 4 * (b+1)^3

def gapStageCost (q : ℚ) (m b : ℕ) (w : ℝ) : ℕ :=
  (packedStage q m b (prefixWord b w)).2 + prefixTariff b

private theorem gapStageCost_le (n K k : ℕ) (j : Fin (k+1)) {m : ℕ} (hm : m ≤ n)
    (w : ℝ) (hw : w ∈ Ioc (0:ℝ) 1) (r : ℕ) :
    let ℓ := addressBits n
    let b := 2*ℓ+5+r
    gapStageCost (survival n K k j) m b w ≤ 644 * (7*ℓ + k + 20 + r)^4 := by
  dsimp only
  let ℓ := addressBits n
  let b := 2*ℓ+5+r
  let S := 7*ℓ+k+20+r
  have h₁ := (grid_stage_bitWork n K k m b j hw).2
  have hℓ : addressBits m ≤ ℓ := Nat.clog_mono_right _ (Nat.succ_le_succ hm)
  have hS : ℓ+k+1+2*b+2*addressBits m+8 ≤ 2*S := by dsimp only [S, b]; omega
  have hp := (Nat.mul_le_mul_left 40 (Nat.pow_le_pow_left hS 4)).trans_eq
    (show 40*(2*S)^4 = 640*S^4 by ring)
  have hsp : 1 ≤ S := by dsimp [S]; omega
  have hpre : prefixTariff b ≤ 4*S^4 := by
    unfold prefixTariff
    have hb : b+1 ≤ S := by dsimp only [b, S]; omega
    exact Nat.mul_le_mul_left 4 ((Nat.pow_le_pow_left hb 3).trans
      (Nat.pow_le_pow_right (by omega : 0 < S) (by decide)))
  exact (Nat.add_le_add (h₁.trans hp) hpre).trans_eq (by ring)

def gapCharge (n K k : ℕ) (j : Fin (k+1)) (m : ℕ) (w : ℝ) : ℝ≥0∞ :=
  let q := survival n K k j
  let b := 2*addressBits n+5
  executedCharge (fun r => {x | gapStage q m (b+r) (prefixWord (b+r) x) = none})
    (fun r x => gapStageCost q m (b+r) x) w

theorem gapCharge_le_budget (n K k : ℕ) (j : Fin (k+1)) {m : ℕ} (hm : m ≤ n)
    (w : ℝ) (hw : w ∈ Ioc (0:ℝ) 1) :
    gapCharge n K k j m w ≤ 644 * stageBudget (gapAmbiguity (survival n K k j) n)
      (7*addressBits n+k+21) 4 w := by
  unfold gapCharge
  apply executedCharge_le
  · intro r x h
    exact ⟨m, hm, h⟩
  · have h := gapStageCost_le n K k j hm w hw 0
    have hf : gapStageCost (survival n K k j) m (2*addressBits n+5+0) w ≤
        644 * (7*addressBits n+k+21)^4 := by
      exact h.trans (Nat.mul_le_mul_left 644 (Nat.pow_le_pow_left (by omega) 4))
    calc
      _ ≤ ENNReal.ofReal (644 * (7*addressBits n+k+21:ℝ)^4) := by
        rw [← ENNReal.ofReal_natCast]
        exact ENNReal.ofReal_le_ofReal (by exact_mod_cast hf)
      _ = _ := by rw [ENNReal.ofReal_mul (by norm_num)]; norm_num
  · intro r
    have hf := gapStageCost_le n K k j hm w hw (r+1)
    dsimp only at hf
    rw [show 7 * addressBits n + k + 20 + (r+1) = 7 * addressBits n + k + 21 + r by omega] at hf
    calc
      _ ≤ ENNReal.ofReal (644 * (7*addressBits n+k+21+r:ℝ)^4) := by
        rw [← ENNReal.ofReal_natCast]
        exact ENNReal.ofReal_le_ofReal (by exact_mod_cast hf)
      _ = _ := by rw [ENNReal.ofReal_mul (by norm_num)]; norm_num

/-- In a funded execution a potential dense pass and every reached stage
are ordinary bit charges, so they can be added before taking expectation. -/
theorem expected_sum {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) {f g : Ω → ℝ≥0∞}
    (hf : Measurable f) {a b : ℝ≥0∞}
    (ha : ∫⁻ x, f x ∂μ ≤ a) (hb : ∫⁻ x, g x ∂μ ≤ b) :
    ∫⁻ x, f x + g x ∂μ ≤ a + b := by
  rw [lintegral_add_left hf]
  exact add_le_add ha hb

end
end KVReads.SharedMarks.ChargedWorkMeasure
