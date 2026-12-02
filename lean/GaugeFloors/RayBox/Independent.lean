module

public import GaugeFloors.RaySeparation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Integer competitors and the risk of independent factor matrices throughout
the closed box of radius (1/128) around the ray target at (t=3/8). -/

@[expose] public section

namespace GaugeFloors.Stochastic

open FixedGridQuantization Matrix

private theorem scalar_integer_penalty {x : ℝ} (hx : |x| ≤ 49/128) {d : ℤ} (hd : d ≠ 0) :
    x^2 + 15/64 ≤ (x-(d : ℝ))^2 := by
  have ha : 1 - |x| ≤ |x-(d : ℝ)| := by
    rcases lt_or_gt_of_ne hd with hn | hp
    · have hd' : (d : ℝ) ≤ -1 := by exact_mod_cast (show d ≤ -1 by omega)
      linarith [neg_le_abs x, le_abs_self (x-(d : ℝ))]
    · have hd' : 1 ≤ (d : ℝ) := by exact_mod_cast (show 1 ≤ d by omega)
      linarith [le_abs_self x, neg_le_abs (x-(d : ℝ))]
  have hs := pow_le_pow_left₀ (show 0 ≤ 1-|x| by linarith) ha 2
  nlinarith only [hs, hx, sq_abs x, sq_abs (x-(d : ℝ))]

private theorem box_distance_entry {K : Plane ℝ} (hK : RayBox (3/8) (1/128) K) (i j : Fin 2) :
    |K i j - (1 : Plane ℝ) i j| ≤ 49/128 := by
  have he := abs_le.mp (hK i j)
  apply abs_le.mpr
  fin_cases i <;> fin_cases j <;> norm_num [ray] at he ⊢ <;> constructor <;> linarith

/-- Every integer product other than the identity costs at least (15/64) extra.
This also certifies uniqueness against the entire integer lattice. -/
theorem rayBox_identity_runnerUp {K : Plane ℝ} (hK : RayBox (3/8) (1/128) K)
    (Z : Plane ℤ) (hZ : Z ≠ 1) :
    matrixLoss K 1 + 15/64 ≤ matrixLoss K (Z.map (Int.cast : ℤ → ℝ)) := by
  classical
  have mismatch : ∃ i j, Z i j ≠ (1 : Plane ℤ) i j := by
    by_contra! hn
    exact hZ (Matrix.ext hn)
  obtain ⟨i₀,j₀,hne⟩ := mismatch
  have hcast (i j : Fin 2) : (((1 : Plane ℤ) i j : ℤ) : ℝ) = (1 : Plane ℝ) i j := by
    by_cases h : i = j <;> simp [Matrix.one_apply, h]
  have pen (i j : Fin 2) (hz : Z i j ≠ (1 : Plane ℤ) i j) :
      (K i j - (1 : Plane ℝ) i j)^2 + 15/64 ≤ (K i j - (Z i j : ℝ))^2 := by
    have h := scalar_integer_penalty (box_distance_entry hK i j) (sub_ne_zero.mpr hz)
    push_cast at h
    simpa [hcast, sub_sub_sub_cancel_right] using h
  have base (i j : Fin 2) :
      (K i j - (1 : Plane ℝ) i j)^2 ≤ (K i j - (Z i j : ℝ))^2 := by
    by_cases h : Z i j = (1 : Plane ℤ) i j
    · simp [h,hcast]
    · linarith only [pen i j h]
  let extra (i j : Fin 2) : ℝ := if i = i₀ then if j = j₀ then 15/64 else 0 else 0
  calc
    _ = ∑ i, ∑ j, ((K i j - (1 : Plane ℝ) i j)^2 + extra i j) := by
      simp [matrixLoss, extra, Finset.sum_add_distrib]
    _ ≤ _ := Finset.sum_le_sum fun i _ ↦ Finset.sum_le_sum fun j _ ↦ by
      change _ ≤ (K i j - (Z i j : ℝ))^2
      by_cases hi : i = i₀
      · by_cases hj : j = j₀
        · subst i j
          simpa [extra] using pen i₀ j₀ hne
        · simpa [extra, hi, hj] using base i j
      · simpa [extra, hi] using base i j

/-- Between-factor independence gives the uniform lower risk throughout the
four-dimensional box, for every exact factorization and all within-factor dependence. -/
theorem rayBox_independent_lower {K X Y : Plane ℝ} (hK : RayBox (3/8) (1/128) K)
    (hXY : X*Y = K) {Ω Λ : Type*} [Fintype Ω] [Fintype Λ]
    {μ : Law Ω} {ν : Law Λ} (U : Rounding μ X) (V : Rounding ν Y) :
    matrixLoss K 1 + 345/4096 ≤ independentRisk K U V := by
  let p := identityProbability (μ := μ) (ν := ν) U.code V.code
  have hp : p ≤ 1-(3/8)+2*(1/128) := identityProbability_rayBox_upper
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (hXY ▸ hK) U V
  have castOne : (1 : Plane ℤ).map (Int.cast : ℤ → ℝ) = 1 := by
    ext i j
    by_cases hij : i = j <;> simp [Matrix.one_apply, hij]
  have hl : matrixLoss K 1 + (15/64)*(1-p) ≤ independentRisk K U V := by
    calc
      _ = μ.expect (fun a ↦ matrixLoss K 1 +
        (15/64)*(1-ν.prob (fun b ↦ U.code a * V.code b = 1))) := by
        rw [μ.expect_add, μ.expect_const, μ.expect_smul, μ.expect_sub, μ.expect_const]
        rfl
      _ ≤ _ := μ.expect_mono fun a ↦ runnerUpPenalty ν (fun b ↦ U.code a * V.code b = 1)
        (fun b ↦ cost K (U.code a) (V.code b)) (matrixLoss K 1) (15/64)
        (fun b he ↦ by simp [cost, he, castOne])
        (fun b he ↦ rayBox_identity_runnerUp hK _ he)
  linarith only [hl, hp]

end GaugeFloors.Stochastic
