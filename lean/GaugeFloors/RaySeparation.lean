module

public import GaugeFloors.IdentityModes.CanonicalForms
public import GaugeFloors.CorrelatedRay
public import GaugeFloors.MarginalDuality
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! The original fixed-axis separation and the identity-event stability estimate. -/

@[expose] public section

namespace GaugeFloors.Stochastic

open FixedGridQuantization EndpointCoupling

variable {Ω Λ : Type*} [Fintype Ω] [Fintype Λ]

theorem Law.prob_le_one (μ : Law Ω) (event : Ω → Prop) [DecidablePred event] :
    μ.prob event ≤ 1 := by
  have h := μ.prob_nonneg (fun a ↦ ¬event a)
  rw [μ.prob_compl] at h
  linarith

/-- The clipped identity-event estimate holds across every exact factorization
throughout the specified full-dimensional entrywise neighborhood. -/
theorem identityProbability_rayBox_upper {t r : ℝ} (ht : t < 1/2) (hr : 0 ≤ r)
    (hr' : r < t/2) (hr'' : r < (1-2*t)/2)
    {X Y : Plane ℝ} (hM : RayBox t r (X*Y))
    {μ : Law Ω} {ν : Law Λ} (U : Rounding μ X) (V : Rounding ν Y) :
    identityProbability (μ := μ) (ν := ν) U.code V.code ≤ 1-t+2*r := by
  obtain ⟨a,b,hg,hh,hm,hn⟩ := identityProbability_modes μ ν U.code V.code
  let w := identityProbability (μ := μ) (ν := ν) U.code V.code
  let g := μ.prob (fun a' ↦ U.code a' = U.code a)
  let h := ν.prob (fun b' ↦ V.code b' = V.code b)
  change w ≤ 1-t+2*r
  change w ≤ g at hg
  change w ≤ h at hh
  by_contra! hw
  have hg0 := hw.trans_le hg
  have hh0 := hw.trans_le hh
  have hg' := μ.prob_le_one (fun a' ↦ U.code a' = U.code a)
  have hh' := ν.prob_le_one (fun b' ↦ V.code b' = V.code b)
  have hsigng : 0 < 2*g-1 := by linarith
  have hsignh : 0 < 2*h-1 := by linarith
  by_cases hinv : U.code a * V.code b = 1
  · have hb := inverse_modal_contrast ht hr hr' hr'' hg0 hh0 hg' hh'
      (roundedCode_ternary U a) (roundedCode_ternary V b) hinv
      (modalBounds_of_rounding U a (by linarith : 0 < g) rfl)
      (modalBounds_of_rounding V b (by linarith : 0 < h) rfl) hM
    have hc : w ≤ g*h+(1-g)*(1-h) := hm hinv
    nlinarith only [hb,hc,hw]
  · have hc : w ≤ g*(1-h)+(1-g)*h := hn hinv
    have hz := mul_pos hsigng hsignh
    nlinarith only [ht,hr,hw,hc,hz]

theorem identityProbability_ray_upper {t : ℝ} (ht : 0 < t) (ht' : t < 1/2)
    {X Y : Plane ℝ} (hXY : X*Y = ray t)
    {μ : Law Ω} {ν : Law Λ} (U : Rounding μ X) (V : Rounding ν Y) :
    identityProbability (μ := μ) (ν := ν) U.code V.code ≤ 1-t := by
  have hb : RayBox t 0 (X*Y) := by rw [hXY]; intro i j; simp
  simpa using identityProbability_rayBox_upper ht' (r := 0) le_rfl
    (by linarith) (by linarith) hb U V

theorem identityProbability_ray_attained {t : ℝ} (ht : 0 < t) (ht' : t < 1/2) :
    ∃ (X : Plane ℝ) (μ : Law (Fin 2)) (U : Rounding μ X),
      X*X = ray t ∧ identityProbability (μ := μ) (ν := μ) U.code U.code = 1-t := by
  obtain ⟨p, X, μ, U, hpt, hXX, h0, h1, hU0, hU1⟩ := ray_permutation_rounding ht ht'
  have hne : permutationSwapCode ≠ 1 := by decide
  refine ⟨X,μ,U,hXX,?_⟩
  simp [identityProbability, Law.prob, Law.expect, Fin.sum_univ_two, h0, h1, hU0, hU1,
    permutationSwapCode_sq, hne]
  nlinarith only [hpt]

private theorem extra_integer_penalty {t : ℝ} (ht : 0 ≤ t) (ht' : t ≤ 1/2)
    {z : ℤ} (hz : z ≠ 0) : t^2+(1-2*t) ≤ (t-(z : ℝ))^2 := by
  have h₀ : 0 ≤ 1-t := by linarith
  have hb : (1-t)^2 ≤ (t-(z : ℝ))^2 := by
    by_cases hp : 0 < z
    · have hz' : (1 : ℝ) ≤ z := by exact_mod_cast (show 1 ≤ z by omega)
      have he := pow_le_pow_left₀ h₀ (show 1-t ≤ (z : ℝ)-t by linarith) 2
      nlinarith only [he]
    · have hz' : (z : ℝ) ≤ -1 := by exact_mod_cast (show z ≤ -1 by omega)
      exact pow_le_pow_left₀ h₀ (show 1-t ≤ t-(z : ℝ) by linarith) 2
  nlinarith only [hb]

theorem ray_identity_runnerUp {t : ℝ} (ht : 0 ≤ t) (ht' : t ≤ 1/2)
    (Z : Plane ℤ) (hZ : Z ≠ 1) :
    4*t^2+(1-2*t) ≤ matrixLoss (ray t) (Z.map (Int.cast : ℤ → ℝ)) := by
  have base (z : ℤ) : t^2 ≤ (t-(z : ℝ))^2 := by
    by_cases h : z = 0
    · simp [h]
    · linarith [extra_integer_penalty ht ht' h]
  have diag (z : ℤ) : t^2 ≤ (1-t-(z : ℝ))^2 := by
    have h := base (1-z)
    push_cast at h
    nlinarith only [h]
  have diag' (z : ℤ) (hz : z ≠ 1) : t^2+(1-2*t) ≤ (1-t-(z : ℝ))^2 := by
    have h := extra_integer_penalty ht ht' (show (1 : ℤ)-z ≠ 0 by omega)
    push_cast at h
    nlinarith only [h]
  have hex : Z 0 0 ≠ 1 ∨ Z 1 1 ≠ 1 ∨ Z 0 1 ≠ 0 ∨ Z 1 0 ≠ 0 := by
    by_contra! hn
    apply hZ
    ext i j
    fin_cases i <;> fin_cases j
    · exact hn.1
    · exact hn.2.2.1
    · exact hn.2.2.2
    · exact hn.2.1
  simp only [matrixLoss, Fin.sum_univ_two, Matrix.map_apply]
  change _ ≤ ((1-t-(Z 0 0 : ℝ))^2 + (t-(Z 0 1 : ℝ))^2) +
    ((t-(Z 1 0 : ℝ))^2+(1-t-(Z 1 1 : ℝ))^2)
  rcases hex with hn | hn | hn | hn
  · linarith only [diag' _ hn, diag (Z 1 1), base (Z 0 1), base (Z 1 0)]
  · linarith only [diag' _ hn, diag (Z 0 0), base (Z 0 1), base (Z 1 0)]
  · linarith only [extra_integer_penalty ht ht' hn, diag (Z 0 0), diag (Z 1 1), base (Z 1 0)]
  · linarith only [extra_integer_penalty ht ht' hn, diag (Z 0 0), diag (Z 1 1), base (Z 0 1)]

/-- This is the factor-independent risk inequality from the robust clipping
theorem. No independence within either factor is required. -/
theorem ray_independent_separation {t : ℝ} (ht : 0 < t) (ht' : t < 1/2)
    {X Y : Plane ℝ} (hXY : X*Y = ray t)
    {μ : Law Ω} {ν : Law Λ} (U : Rounding μ X) (V : Rounding ν Y) :
    4*t^2+t*(1-2*t) ≤ independentRisk (ray t) U V := by
  let p := identityProbability (μ := μ) (ν := ν) U.code V.code
  have hp : p ≤ 1-t := identityProbability_ray_upper ht ht' hXY U V
  have hl : 4*t^2+(1-2*t)*(1-p) ≤ independentRisk (ray t) U V := by
    calc
      _ = μ.expect (fun a ↦ 4*t^2+(1-2*t)*(1-ν.prob (fun b ↦ U.code a * V.code b = 1))) := by
        rw [μ.expect_add, μ.expect_const, μ.expect_smul, μ.expect_sub, μ.expect_const]
        rfl
      _ ≤ _ := μ.expect_mono fun a ↦ runnerUpPenalty ν (fun b ↦ U.code a * V.code b = 1)
        (fun b ↦ cost (ray t) (U.code a) (V.code b)) (4*t^2) (1-2*t)
        (fun b _ ↦ ray_integer_loss_lower_bound ht.le ht'.le (U.code a * V.code b))
        (fun b hx ↦ ray_identity_runnerUp ht.le ht'.le (U.code a * V.code b) hx)
  have hb := mul_le_mul_of_nonneg_left (show t ≤ 1-p by linarith) (show 0 ≤ 1-2*t by linarith)
  nlinarith only [hl, hb]

end GaugeFloors.Stochastic
