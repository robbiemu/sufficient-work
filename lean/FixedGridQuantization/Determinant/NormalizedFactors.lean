module

public import FixedGridQuantization.Determinant.ChannelInequalities
public import FixedGridQuantization.Determinant.StochasticBound
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Combine the two stochastic factors and channel bounds before returning to real factors. -/

@[expose] public section

open scoped BigOperators Matrix

namespace FixedGridQuantization

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

theorem normalizedFactors_det_bound (P B : Matrix n n ℝ)
    (hP : RowStochastic Pᵀ) (hB : RowStochastic B)
    (d u v : n → ℝ) (hd : ∀ j, 0 < d j)
    (hu : ∀ j, 0 ≤ u j) (hv : ∀ j, 0 ≤ v j)
    (huP : ∀ i j, u j ≤ P i j) (hvB : ∀ j l, v j ≤ B j l)
    {t : ℝ} (ht : 0 ≤ t) (hfloor : ∀ j, t ≤ d j * u j * v j) :
    let k : ℝ := Fintype.card n
    let s := (∑ j, d j) / k
    k * √t ≤ √s ∧
      |(P * Matrix.diagonal d * B).det| ≤ s * (√s - k * √t) ^ (2 * (Fintype.card n - 1)) := by
  let k : ℝ := Fintype.card n
  let s := (∑ j, d j) / k
  let p := Fintype.card n - 1
  let U := ∑ j, u j
  let V := ∑ j, v j
  change k * √t ≤ √s ∧ |(P * Matrix.diagonal d * B).det| ≤ s * (√s - k * √t) ^ (2 * p)
  have hk : 0 < k := by dsimp [k]; exact_mod_cast Fintype.card_pos
  have hs : 0 < s := div_pos (Finset.sum_pos (fun j _ ↦ hd j) Finset.univ_nonempty) hk
  have hsqrt : 0 < √s := Real.sqrt_pos.mpr hs
  have hU : 0 ≤ U := Finset.sum_nonneg fun j _ ↦ hu j
  have hV : 0 ≤ V := Finset.sum_nonneg fun j _ ↦ hv j
  have hU1 : U ≤ 1 := row_minima_sum_le_one Pᵀ hP u (fun i j ↦ huP j i)
  have hV1 : V ≤ 1 := row_minima_sum_le_one B hB v hvB
  have hUP := rowStochastic_det_le_minima Pᵀ hP u hu (fun i j ↦ huP j i)
  rw [Matrix.det_transpose] at hUP
  have hVB := rowStochastic_det_le_minima B hB v hv hvB
  have hmean := product_le_mean_pow_card d (fun j ↦ (hd j).le)
  have hCS : k * √t / √s ≤ √U * √V := sqrt_channel_floor_le d u v hd hu hv ht hfloor
  have hsUV : √U * √V ≤ 1 := by
    have h₁ : √U ≤ 1 := (Real.sqrt_le_sqrt hU1).trans_eq Real.sqrt_one
    have h₂ : √V ≤ 1 := (Real.sqrt_le_sqrt hV1).trans_eq Real.sqrt_one
    simpa using mul_le_mul h₁ h₂ (Real.sqrt_nonneg _) zero_le_one
  have htcap : k * √t ≤ √s := by
    have := (div_le_iff₀ hsqrt).mp (hCS.trans hsUV)
    simpa using this
  refine ⟨htcap, ?_⟩
  have hsimple : (1 - U) * (1 - V) ≤ (1 - √U * √V) ^ 2 := by
    have hU' := Real.sq_sqrt hU
    have hV' := Real.sq_sqrt hV
    conv_lhs => rw [← hU', ← hV']
    nlinarith [sq_nonneg (√U - √V)]
  have hprod : (1 - U) * (1 - V) ≤ (1 - k * √t / √s) ^ 2 :=
    hsimple.trans (pow_le_pow_left₀ (sub_nonneg.mpr hsUV) (by linarith [hCS]) 2)
  have hpow : Fintype.card n = p + 1 := by
    dsimp [p]
    have hkNat : 0 < Fintype.card n := Fintype.card_pos
    omega
  have hsquare : (√s - k * √t) ^ 2 = s * (1 - k * √t / √s) ^ 2 := by
    have hmul : √s - k * √t = √s * (1 - k * √t / √s) := by
      field_simp [hsqrt.ne']
    calc
      _ = (√s * (1 - k * √t / √s)) ^ 2 := congrArg (fun x : ℝ ↦ x ^ 2) hmul
      _ = _ := by rw [mul_pow, Real.sq_sqrt hs.le]
  have hdP : |P.det| ≤ (1 - U) ^ p := hUP
  have hdB : |B.det| ≤ (1 - V) ^ p := hVB
  have htotal : (∏ i, d i) ≤ s ^ Fintype.card n := hmean
  calc
    |(P * Matrix.diagonal d * B).det| = |P.det| * (∏ i, d i) * |B.det| := by
      rw [Matrix.det_mul, Matrix.det_mul, Matrix.det_diagonal, abs_mul, abs_mul,
        abs_of_nonneg (Finset.prod_nonneg fun i _ ↦ (hd i).le)]
    _ ≤ (1 - U) ^ p * s ^ Fintype.card n * (1 - V) ^ p := by
      have hd1 := mul_le_mul hdP htotal (Finset.prod_nonneg fun i _ ↦ (hd i).le)
        (pow_nonneg (sub_nonneg.mpr hU1) _)
      exact mul_le_mul hd1 hdB (abs_nonneg _) (by positivity)
    _ = s ^ Fintype.card n * ((1 - U) * (1 - V)) ^ p := by rw [mul_pow]; ring
    _ ≤ s ^ Fintype.card n * ((1 - k * √t / √s) ^ 2) ^ p :=
      mul_le_mul_of_nonneg_left
        (pow_le_pow_left₀ (mul_nonneg (sub_nonneg.mpr hU1) (sub_nonneg.mpr hV1)) hprod _)
        (pow_nonneg hs.le _)
    _ = s * (s * (1 - k * √t / √s) ^ 2) ^ p := by rw [mul_pow, hpow, pow_succ']; ring
    _ = _ := by rw [← hsquare, pow_mul]

end FixedGridQuantization
