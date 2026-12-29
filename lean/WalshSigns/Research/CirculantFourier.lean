module

public import Mathlib.LinearAlgebra.Matrix.Circulant
public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.Ring
public import Mathlib.Analysis.SpecialFunctions.Complex.Log

/-! Real Fourier synthesis and the exact Gram identity for circulants. -/

@[expose] public section
noncomputable section
namespace WalshSigns.Circulant

open Finset Matrix ComplexConjugate

variable {d : ℕ} [NeZero d]

/-- A primitive additive character in positive-exponent convention. -/
structure Character (d : ℕ) where
  val : ZMod d → ℂ
  zero : val 0 = 1
  add : ∀ a b, val (a + b) = val a * val b
  neg : ∀ a, val (-a) = conj (val a)
  primitive : ∀ a, val a = 1 → a = 0

open Complex in
/-- The positive-exponent root evaluated at a residue class. -/
def rootValue (a : ZMod d) : ℂ :=
  exp (a.val / (d : ℂ) * (2 * Real.pi * I))

open Complex in
theorem rootValue_add (a b : ZMod d) :
    rootValue (a + b) = rootValue a * rootValue b := by
  unfold rootValue
  rw [← exp_add]
  rcases lt_or_ge (a.val + b.val) d with h | h
  · rw [ZMod.val_add_of_lt h, Nat.cast_add, add_div, add_mul]
  · rw [ZMod.val_add_of_le h, Nat.cast_sub h, Nat.cast_add, sub_div,
      div_self (NeZero.ne (d : ℂ)), sub_mul, one_mul, exp_sub,
      exp_two_pi_mul_I, div_one, add_div, add_mul]

/-- The positive-exponent complex Fourier character, at every nonzero order. -/
def standard (n : ℕ) [NeZero n] : Character n where
  val := rootValue
  zero := by simp [rootValue]
  add := rootValue_add
  neg := by
    intro a
    have h : rootValue (-a) = (rootValue a)⁻¹ := by
      apply eq_inv_of_mul_eq_one_left
      rw [← rootValue_add, neg_add_cancel]
      simp [rootValue]
    rw [h]
    unfold rootValue
    rw [← Complex.exp_neg, ← Complex.exp_conj]
    simp only [map_mul, map_div₀, map_natCast, Complex.conj_ofReal, map_ofNat, Complex.conj_I,
      mul_neg]
  primitive := by
    intro a ha
    obtain ⟨m, hm⟩ := Complex.exp_eq_one_iff.mp ha
    have hc : (2 * Real.pi * Complex.I : ℂ) ≠ 0 :=
      mul_ne_zero (mul_ne_zero two_ne_zero
        (Complex.ofReal_ne_zero.mpr Real.pi_ne_zero)) Complex.I_ne_zero
    have he := (div_eq_iff (NeZero.ne (n : ℂ))).mp (mul_right_cancel₀ hc hm)
    have hz : (a.val : ℤ) = m * n := by exact_mod_cast he
    have hz' := congrArg (fun l : ℤ => (l : ZMod n)) hz
    simpa [ZMod.natCast_self] using hz'

variable (χ : Character d)

/-- Inverse DFT, including its normalization. -/
def synth (u : ZMod d → ℂ) (j : ZMod d) : ℂ :=
  (d : ℂ)⁻¹ * ∑ k, χ.val (k * j) * u k

private theorem char_sum (a : ZMod d) :
    (∑ j, χ.val (j * a)) = if a = 0 then (d : ℂ) else 0 := by
  by_cases h : a = 0
  · simp [h, χ.zero, ZMod.card]
  rw [ite_eq_right h]
  by_contra hs
  apply h
  apply χ.primitive
  apply mul_left_cancel₀ hs
  rw [mul_one, sum_mul]
  refine Fintype.sum_equiv (Equiv.addRight 1) _ _ ?_
  intro j
  change χ.val (j * a) * χ.val a = χ.val ((j + 1)*a)
  rw [add_mul, one_mul, χ.add]

private theorem synth_real {u : ZMod d → ℂ} (hu : ∀ k, u (-k) = conj (u k))
    (j : ZMod d) : ((synth χ u j).re : ℂ) = synth χ u j := by
  apply Complex.conj_eq_iff_re.mp
  rw [synth, map_mul, map_inv₀, map_natCast, map_sum]
  congr 1
  refine Fintype.sum_equiv (Equiv.neg _) _ _ ?_
  intro k
  simp only [map_mul, Equiv.neg_apply, neg_mul, χ.neg, hu]

private theorem analysis_synth (u : ZMod d → ℂ) (k : ZMod d) :
    ∑ j, χ.val (k * j) * synth χ u j = u (-k) := by
  have h (j : ZMod d) : χ.val (k * j) * synth χ u j =
      (d : ℂ)⁻¹ * ∑ l, χ.val ((k + l)*j) * u l := by
    rw [synth, mul_left_comm]
    congr 1
    rw [mul_sum]
    apply sum_congr rfl
    intro l _
    rw [add_mul, χ.add, mul_assoc]
  simp_rw [h]
  rw [← mul_sum, sum_comm]
  have ha (l : ZMod d) :
      ∑ j, χ.val ((k + l)*j) * u l = if l = -k then (d : ℂ) * u l else 0 := by
    rw [← sum_mul]
    simp only [mul_comm (k + l), char_sum, add_eq_zero_iff_neg_eq, eq_comm (a := -k),
      ite_mul, zero_mul]
  simp only [ha, sum_ite_eq', mem_univ, ite_true]
  exact inv_mul_cancel_left₀ (NeZero.ne (d : ℂ)) _

private theorem shifted (u : ZMod d → ℂ) (k i j : ZMod d) :
    ∑ l, χ.val (k * (l - i)) * synth χ u (l - j) = χ.val (k * (j - i)) * u (-k) := by
  rw [← analysis_synth χ u k, mul_sum]
  refine Fintype.sum_equiv (Equiv.subRight j) _ _ ?_
  intro l
  rw [Equiv.subRight_apply, ← mul_assoc, ← χ.add, ← mul_add, show j - i + (l - j) = l - i by ring]

/-- Real first column of the inverse transform. -/
def kernel (u : ZMod d → ℂ) (j : ZMod d) : ℝ := (synth χ u j).re

/-- Pair symmetry removes the imaginary part, and unit multipliers give exact orthogonality. -/
theorem gram {u : ZMod d → ℂ} (hpair : ∀ k, u (-k) = conj (u k))
    (hunit : ∀ k, u k * conj (u k) = 1) :
    (circulant (kernel χ u))ᵀ * circulant (kernel χ u) = 1 := by
  ext i j
  apply Complex.ofReal_injective
  simp only [Matrix.mul_apply, Matrix.transpose_apply, circulant_apply, kernel, Complex.ofReal_sum,
    Complex.ofReal_mul, synth_real χ hpair]
  have splitTerm (l : ZMod d) : synth χ u (l - i) * synth χ u (l - j) =
      (d : ℂ)⁻¹ * ∑ k, u k * (χ.val (k * (l - i)) * synth χ u (l - j)) := by
    rw [synth, mul_assoc, sum_mul]
    congr 1
    exact sum_congr rfl fun k _ => by ring
  simp_rw [splitTerm]
  rw [← mul_sum, sum_comm]
  have collapse (k : ZMod d) :
      ∑ l, u k * (χ.val (k * (l - i)) * synth χ u (l - j)) = χ.val (k * (j - i)) := by
    rw [← mul_sum, shifted, hpair, mul_left_comm, hunit, mul_one]
  simp_rw [collapse]
  rw [char_sum, Matrix.one_apply]
  by_cases h : i = j
  · simp [h, NeZero.ne (d : ℂ)]
  · simp [h, sub_eq_zero, Ne.symm h]

/-- Forward transform of a real first column. -/
def spectrum (a : ZMod d → ℝ) (k : ZMod d) : ℂ :=
  ∑ j, χ.val (-(k * j)) * (a j : ℂ)

theorem spectrum_pair (a : ZMod d → ℝ) (k : ZMod d) :
    spectrum χ a (-k) = conj (spectrum χ a k) := by
  simp only [spectrum, map_sum, map_mul, Complex.conj_ofReal, ← χ.neg, neg_mul]

/-- Fourier inversion in the real first-column convention. -/
theorem kernel_spectrum (a : ZMod d → ℝ) : kernel χ (spectrum χ a) = a := by
  ext j
  have h (k : ZMod d) : χ.val (k * j) * spectrum χ a k =
      ∑ l, χ.val (k * (j - l)) * (a l : ℂ) := by
    rw [spectrum, mul_sum]
    apply sum_congr rfl
    intro l _
    rw [← mul_assoc, ← χ.add, mul_sub, sub_eq_add_neg]
  have h' (l : ZMod d) : (∑ k, χ.val (k * (j - l)) * (a l : ℂ)) =
      if l = j then (d : ℂ) * (a l : ℂ) else 0 := by
    rw [← sum_mul, char_sum]
    simp only [sub_eq_zero, eq_comm (a := j), ite_mul, zero_mul]
  simp only [kernel, synth, h]
  rw [sum_comm]
  simp only [h', sum_ite_eq', mem_univ, ite_true, inv_mul_cancel_left₀ (NeZero.ne (d : ℂ)),
    Complex.ofReal_re]

end WalshSigns.Circulant
