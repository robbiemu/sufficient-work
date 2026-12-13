module

public import KVReads.Li.Cost.Asymptotic.Factors

/-!
# Polynomial bound for the supplied grid

Both the block and row addresses fit in the bit length of the entire
snapshot. Keep the supplied threshold width e and the purchased cap
sum C as parameters. Only H enters the multiplicative constant.
-/

@[expose] public section

namespace KVReads.Li.Cost

open SharedMarks.ChargedBits (addressBits geometricMoment)

noncomputable section

private def fullWidth (B m b e : ℕ) : ℝ := ((b + (B*m).size + e + 1 : ℕ):ℝ)

private theorem width_one (B m b e : ℕ) : 1 ≤ fullWidth B m b e := by
  unfold fullWidth
  exact_mod_cast Nat.succ_pos _

private theorem width_powers (B m H b e : ℕ) (hB : 0 < B) (hm : 0 < m) :
    let w := tariffBits B m H b e
    let u := fullWidth B m b e
    let v := (widthFactor H:ℝ)^degree * u^degree
    (w:ℝ)^degree ≤ v ∧ (Marks.base m H w:ℝ)^degree ≤ v ∧
      ((b + m.size + 1 : ℕ):ℝ)^6 ≤ u^20 := by
  have hc := Nat.size_le_size (Nat.le_mul_of_pos_right B hm)
  have hr := Nat.size_le_size (Nat.le_mul_of_pos_left m hB)
  have ha : addressBits m ≤ m.size := Nat.clog_le_of_le_pow (Nat.lt_size_self m)
  let t := b + (B*m).size + e + 1
  have hh : H ≤ H*t := Nat.le_mul_of_pos_right _ (Nat.succ_pos _)
  have scale {x : ℕ} (hx : x ≤ widthFactor H * t) :
      (x:ℝ)^degree ≤ (widthFactor H:ℝ)^degree * (fullWidth B m b e)^degree := by
    rw [← mul_pow, fullWidth]
    unfold t at hx
    exact pow_le_pow_left₀ (by positivity) (by exact_mod_cast hx) degree
  refine ⟨scale ?_, scale ?_, ?_⟩
  · rw [widthFactor, Nat.mul_assoc 8192, Nat.add_mul H]
    unfold t tariffBits operandBits at *
    omega
  · rw [widthFactor, Nat.mul_assoc 8192, Nat.add_mul H]
    unfold t Marks.base tariffBits operandBits at *
    omega
  · have h : ((b + m.size + 1 : ℕ):ℝ) ≤ fullWidth B m b e := by
      unfold fullWidth
      exact_mod_cast (show b + m.size + 1 ≤ b + (B*m).size + e + 1 by omega)
    exact (pow_le_pow_left₀ (by positivity) h 6).trans
      (pow_le_pow_right₀ (width_one B m b e) (by decide))

private def amount (B m W : ℕ) (C : ℝ) : ℝ :=
  (B:ℝ) * (m:ℝ)^Halfspace.alpha + B + W + (m:ℝ)^2 * C

/-- One fixed factor for the retries and the proposal term. -/
def generalSampleFactor (H : ℕ) : ℝ :=
  2048 * (H+1:ℝ) * (widthFactor H:ℝ)^degree *
    ((1 + 2*(H+1:ℝ)*geometricMoment degree) + 1)

theorem generalSampleFactor_nonneg (H : ℕ) : 0 ≤ generalSampleFactor H := by
  have := Marks.geometric_nonneg degree
  unfold generalSampleFactor
  positivity

private theorem general_support (B m H b e W : ℕ) (C : ℝ)
    (hB : 0 < B) (hm : 0 < m) (hC : 0 ≤ C) :
    let w := tariffBits B m H b e
    let x := (B:ℝ) + W + 1 + sampleLimit B m H w C
    0 ≤ x ∧ x ≤ (2 + generalSampleFactor H) * amount B m W C * (fullWidth B m b e)^degree := by
  let a := amount B m W C
  let t := fullWidth B m b e
  have ht : 1 ≤ t := width_one B m b e
  have hb : (1:ℝ) ≤ B := by exact_mod_cast hB
  have hp : 0 ≤ (B:ℝ) * (m:ℝ)^Halfspace.alpha := by positivity
  have hc : 0 ≤ (m:ℝ)^2 * C := by positivity
  have hw := Nat.cast_nonneg (α := ℝ) W
  have ha : (B:ℝ) + W + 1 ≤ 2*a := by unfold a amount; linarith
  have h₁ : (B:ℝ) ≤ a := by unfold a amount; linarith
  have h₂ : (m:ℝ)^2*C ≤ a := by unfold a amount; linarith
  have hg := Marks.geometric_nonneg degree
  have hs : sampleLimit B m H (tariffBits B m H b e) C ≤
      generalSampleFactor H * a * t^degree := by
    have hx := add_le_add (mul_le_mul_of_nonneg_right h₁
      (by positivity : 0 ≤ 1 + 2*(H+1:ℝ)*geometricMoment degree)) h₂
    have hf := mul_le_mul_of_nonneg_left (width_powers B m H b e hB hm).2.1
      (by positivity : 0 ≤ 2048 * (H+1:ℝ))
    unfold sampleLimit
    refine (mul_le_mul hf hx (by positivity) (by positivity)).trans_eq ?_
    unfold generalSampleFactor t
    ring
  constructor
  · dsimp only [sampleLimit]
    positivity
  · have hb' := ha.trans (le_mul_of_one_le_right (by linarith) (one_le_pow₀ (n := degree) ht))
    exact (add_le_add hb' hs).trans_eq (by unfold a t; ring)

def generalFactor (H : ℕ) : ℝ :=
  Index.queryConstant H + setupFactor H * (2 + generalSampleFactor H)

theorem generalFactor_nonneg (H : ℕ) : 0 ≤ generalFactor H := by
  have := generalSampleFactor_nonneg H
  exact add_nonneg (Index.queryConstant_nonneg H)
    (mul_nonneg (setupFactor_nonneg H) (by positivity))

/-- No restriction on the cap sum or window beyond nonnegativity. -/
theorem general_power_le (B m H b e W : ℕ) (C : ℝ)
    (hB : 0 < B) (hm : 0 < m) (hC : 0 ≤ C) :
    limit B m H b e W C ≤ generalFactor H *
      ((B:ℝ)*(m:ℝ)^Halfspace.alpha + B + W + (m:ℝ)^2*C) *
      ((b + (B*m).size + e + 1 : ℕ):ℝ)^20 := by
  let a := amount B m W C
  let t := fullWidth B m b e
  have ha : (B:ℝ) * (m:ℝ)^Halfspace.alpha ≤ a := by
    unfold a amount
    exact le_add_of_le_of_nonneg (le_add_of_le_of_nonneg (le_add_of_nonneg_right
      (Nat.cast_nonneg B)) (Nat.cast_nonneg W)) (by positivity)
  obtain ⟨hw, _, ht⟩ := width_powers B m H b e hB hm
  have hi : B * Index.queryLimit H m b ≤ Index.queryConstant H * a * t^20 := by
    have hq := Index.queryConstant_nonneg H
    rw [Index.queryLimit]
    refine le_trans ?_ (mul_le_mul (mul_le_mul_of_nonneg_left ha hq) ht (by positivity)
      (mul_nonneg hq (le_trans (by positivity) ha)))
    exact le_of_eq (by ring)
  have he : (overhead H (tariffBits B m H b e):ℝ) ≤ setupFactor H * t^degree := by
    rw [overhead, Nat.cast_mul, Nat.cast_pow, setupFactor, mul_assoc]
    exact mul_le_mul_of_nonneg_left hw (Nat.cast_nonneg _)
  obtain ⟨hn, hs⟩ := general_support B m H b e W C hB hm hC
  have h := mul_le_mul he hs hn (mul_nonneg (setupFactor_nonneg H)
    (pow_nonneg (zero_le_one.trans (width_one B m b e)) _))
  refine (add_le_add hi h).trans_eq ?_
  unfold a t fullWidth amount generalFactor degree
  ring

theorem general_power (H : ℕ) :
    ∃ A : ℝ, 0 ≤ A ∧ ∀ (B m b e W : ℕ) (C : ℝ), 0 < B → 0 < m → 0 ≤ C →
      limit B m H b e W C ≤ A *
        ((B:ℝ)*(m:ℝ)^Halfspace.alpha + B + W + (m:ℝ)^2*C) *
        ((b + (B*m).size + e + 1 : ℕ):ℝ)^20 :=
  ⟨generalFactor H, generalFactor_nonneg H, fun B m b e W => general_power_le B m H b e W⟩

end
end KVReads.Li.Cost
