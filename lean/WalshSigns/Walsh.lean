module

public import WalshSigns.Definitions
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! The recursive Walsh butterfly computes the paper's character sum and preserves energy. -/

@[expose] public section

open scoped BigOperators

namespace WalshSigns

noncomputable section

def normalizedWalsh {k : ℕ} (s : Bits k → ZMod 2) (x : Bits k → ℝ) (t : Bits k) : ℝ :=
  signedWalsh s x t / Real.sqrt (2 ^ k : ℝ)

theorem signedWalsh_zeroWidth (s : Bits 0 → ZMod 2) (x : Bits 0 → ℝ) (t : Bits 0) :
    signedWalsh s x t = bitSign (s 0) * x 0 := by
  rw [signedWalsh, bitsSumZero]
  simp [character, dot]

theorem signedWalsh_cons {k : ℕ} (s : Bits (k + 1) → ZMod 2) (x : Bits (k + 1) → ℝ)
    (a : ZMod 2) (t : Bits k) :
    signedWalsh s x (bitsCons a t) =
      signedWalsh (fun j => s (bitsCons 0 j)) (fun j => x (bitsCons 0 j)) t +
      bitSign a * signedWalsh (fun j => s (bitsCons 1 j)) (fun j => x (bitsCons 1 j)) t := by
  simp only [signedWalsh, bitsSumSucc, character_cons, mul_zero, mul_one, bitSign_zero, one_mul]
  rw [Finset.mul_sum]
  congr 1
  apply Finset.sum_congr rfl
  intro j _
  ring

theorem signedWalsh_translate {k : ℕ} (s : Bits k → ZMod 2) (x : Bits k → ℝ) (b t : Bits k) :
    signedWalsh (fun j => s j + dot b j) x t = signedWalsh s x (t + b) := by
  unfold signedWalsh
  apply Finset.sum_congr rfl
  intro j _
  rw [bitSign_add, character_add_left]
  change character t j * (bitSign (s j) * character b j) * x j =
    character t j * character b j * bitSign (s j) * x j
  ring

theorem signedWalsh_div {k : ℕ} (s : Bits k → ZMod 2) (x : Bits k → ℝ) (c : ℝ) (t : Bits k) :
    signedWalsh s (fun j => x j / c) t = signedWalsh s x t / c := by
  simp only [signedWalsh, div_eq_mul_inv, Finset.sum_mul, mul_assoc]

theorem energy_nonneg {k : ℕ} (x : Bits k → ℝ) : 0 ≤ energy x :=
  Finset.sum_nonneg fun j _ => sq_nonneg (x j)

theorem energy_div {k : ℕ} (x : Bits k → ℝ) (c : ℝ) :
    energy (fun j => x j / c) = energy x / c ^ 2 := by
  simp only [energy, div_eq_mul_inv, mul_pow, inv_pow, Finset.sum_mul]

theorem energy_normalizedRow_le_one {k : ℕ} (x : Bits k → ℝ) :
    energy (normalizedRow x) ≤ 1 := by
  change energy (fun j => x j / Real.sqrt (energy x)) ≤ 1
  rw [energy_div, Real.sq_sqrt (energy_nonneg x)]
  by_cases h : energy x = 0
  · simp [h]
  · simp [div_self h]

theorem energy_eq_zero_iff {k : ℕ} (x : Bits k → ℝ) : energy x = 0 ↔ x = 0 := by
  rw [energy, Finset.sum_eq_zero_iff_of_nonneg (fun j _ => sq_nonneg (x j))]
  simp [funext_iff]

theorem energy_split {k : ℕ} (x : Bits (k + 1) → ℝ) :
    energy x = energy (fun t => x (bitsCons 0 t)) + energy (fun t => x (bitsCons 1 t)) :=
  bitsSumSucc _

/-- Parseval's identity for the unnormalized signed transform. -/
theorem energy_signedWalsh (k : ℕ) (s : Bits k → ZMod 2) (x : Bits k → ℝ) :
    energy (signedWalsh s x) = (2 ^ k : ℝ) * energy x := by
  induction k with
  | zero =>
    rw [energy, bitsSumZero, signedWalsh_zeroWidth, mul_pow, bitSign_sq, one_mul]
    rw [energy, bitsSumZero, pow_zero, one_mul]
  | succ k ih =>
    let l := signedWalsh (fun j => s (bitsCons 0 j)) (fun j => x (bitsCons 0 j))
    let r := signedWalsh (fun j => s (bitsCons 1 j)) (fun j => x (bitsCons 1 j))
    have h : energy (signedWalsh s x) = 2 * (energy l + energy r) := by
      rw [energy, bitsSumSucc]
      simp only [signedWalsh_cons, bitSign_zero, bitSign_one, one_mul, neg_one_mul]
      change (∑ t, (l t + r t) ^ 2) + (∑ t, (l t + -r t) ^ 2) = 2 * (energy l + energy r)
      simp only [energy, ← Finset.sum_add_distrib, Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro j _
      ring
    rw [h, energy_split x, pow_succ]
    dsimp only [l, r]
    rw [ih, ih]
    ring

theorem energy_normalizedWalsh {k : ℕ} (s : Bits k → ZMod 2) (x : Bits k → ℝ) :
    energy (normalizedWalsh s x) = energy x := by
  change energy (fun t => signedWalsh s x t / Real.sqrt (2 ^ k : ℝ)) = energy x
  rw [energy_div, energy_signedWalsh, Real.sq_sqrt (pow_nonneg (by norm_num) _)]
  exact mul_div_cancel_left₀ _ (pow_ne_zero _ (by norm_num))

/-- Restoring the input norm and applying the Walsh normalization sends the
selector's root spectrum to the orthogonally transformed input row. -/
theorem normalizedWalsh_eq_scaled_root {k : ℕ} (s : Bits k → ZMod 2) (x : Bits k → ℝ)
    (t : Bits k) :
    normalizedWalsh s x t = (Real.sqrt (energy x) / Real.sqrt (Fintype.card (Bits k))) *
      signedWalsh s (normalizedRow x) t := by
  change signedWalsh s x t / Real.sqrt (2 ^ k : ℝ) = _ *
    signedWalsh s (fun j => x j / Real.sqrt (energy x)) t
  rw [signedWalsh_div, cardBits, Nat.cast_pow, Nat.cast_ofNat]
  by_cases he : energy x = 0
  · obtain rfl := (energy_eq_zero_iff _).mp he
    simp [signedWalsh]
  · have hnorm : Real.sqrt (energy x) ≠ 0 :=
      (Real.sqrt_pos.mpr (lt_of_le_of_ne (energy_nonneg x) (Ne.symm he))).ne'
    field_simp

end

end WalshSigns
