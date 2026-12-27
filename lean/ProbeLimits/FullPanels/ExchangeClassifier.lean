module

public import ProbeLimits.Exchange.Geometry
public import ProbeLimits.FullPanels.Classifier
import Mathlib.Tactic.FinCases

/-! Differentiate the separate five-parameter classifier illustrating a single
adjacent inversion. The explicit positive loss derivative multiplies every
candidate and the query, and cancels from the centered direction cosine. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.FullPanels.ExchangeClassifier

open Finset InnerProductSpace
open scoped InnerProductSpace

abbrev Space := Exchange.Space

def beta (plus : Bool) : ℝ := if plus then 1 else -1
def weights (plus : Bool) : Space := WithLp.toLp 2 ![1, 0, 1, beta plus, -beta plus]

def features (u v z y : ℝ) (p : Space) : Fin 2 → ℝ :=
  ![u + p 2 * (v + p 3 * z) + p 4 * z, y]

def logit (u v z y : ℝ) (p : Space) : ℝ :=
  p 0 * features u v z y p 0 + p 1 * features u v z y p 1

def loss (v z y : ℝ) (p : Space) : ℝ := Real.log (1 + Real.exp (logit (1-v) v z y p))

theorem forward (plus : Bool) (u v z y : ℝ) :
    features u v z y (weights plus) = ![u+v,y] ∧ logit u v z y (weights plus) = u+v := by
  simp [features, logit, weights]
  ring

def unscaled (plus : Bool) (v z y : ℝ) : Space :=
  WithLp.toLp 2 ![1,y,v+beta plus*z,z,z]

def factor : ℝ := Real.exp 1 / (1 + Real.exp 1)

theorem factor_pos : 0 < factor := div_pos (Real.exp_pos _) (by positivity)

private theorem logit_deriv (plus : Bool) (v z y : ℝ) :
    HasFDerivAt (logit (1-v) v z y) (toDual ℝ Space (unscaled plus v z y)) (weights plus) := by
  let p := weights plus
  have coord (j : Fin 5) : HasFDerivAt (fun x : Space ↦ x j) (EuclideanSpace.proj (𝕜 := ℝ) j) p :=
    (EuclideanSpace.proj (𝕜 := ℝ) j).hasFDerivAt
  have feature := (((coord 2).fun_mul (((coord 3).mul_const z).const_add v)).const_add (1-v)).fun_add
    ((coord 4).mul_const z)
  have h := ((coord 0).fun_mul feature).fun_add ((coord 1).mul_const y)
  convert h using 1
  · rfl
  ext x
  rw [toDual_apply_apply]
  change ⟪WithLp.toLp 2 ![1,y,v+beta plus*z,z,z], WithLp.toLp 2 (fun j ↦ x j)⟫_ℝ = _
  rw [EuclideanSpace.inner_toLp_toLp]
  simp [dotProduct, Fin.sum_univ_succ, p, weights]
  ring

theorem gradient_at (plus : Bool) (v z y : ℝ) :
    HasGradientAt (loss v z y) (factor • unscaled plus v z y) (weights plus) := by
  have point : logit (1-v) v z y (weights plus) = 1 := by rw [(forward _ _ _ _ _).2]; ring
  have h := ((Real.hasDerivAt_exp (1:ℝ)).const_add 1).log
    (by positivity : 1 + Real.exp 1 ≠ 0)
  have logistic : HasDerivAt (fun t : ℝ ↦ Real.log (1 + Real.exp t)) factor
      (logit (1-v) v z y (weights plus)) := by
    rw [point]
    exact h
  rw [hasGradientAt_iff_hasFDerivAt]
  unfold loss
  simpa [Function.comp_def] using
    logistic.comp_hasFDerivAt (weights plus) (logit_deriv plus v z y)

def v (i : Exchange.Id) : ℝ := if i = 15 then 0 else 1/16
def z (i : Exchange.Id) : ℝ := if i = 15 then 1/8 else 0
def y (i : Exchange.Id) : ℝ := Exchange.yNumerator i / 1024

private theorem unscaled_row (plus : Bool) (i : Exchange.Id) :
    unscaled plus (v i) (z i) (y i) = Exchange.decoded (Exchange.row plus i) := by
  ext j
  fin_cases j <;> cases plus <;> by_cases h : i = 15 <;>
    norm_num [unscaled, beta, v, z, y, Exchange.decoded, Exchange.realVec,
      Exchange.row, Exchange.coords, h, PiLp.smul_apply, smul_eq_mul, div_eq_mul_inv, mul_comm]

private theorem unscaled_query (plus : Bool) :
    unscaled plus (1/2) 0 0 = Exchange.decoded Exchange.query := by
  ext j
  fin_cases j <;> norm_num [unscaled, Exchange.decoded, Exchange.realVec,
    Exchange.query, Exchange.coords, PiLp.smul_apply, smul_eq_mul]

theorem recorded_gradients (plus : Bool) :
    (∀ i, gradient (loss (v i) (z i) (y i)) (weights plus) =
      factor • Exchange.decoded (Exchange.row plus i)) ∧
    gradient (loss (1/2) 0 0) (weights plus) = factor • Exchange.decoded Exchange.query := by
  exact ⟨fun i ↦ (gradient_at plus _ _ _).gradient.trans (congrArg (factor • ·) (unscaled_row plus i)),
    (gradient_at plus _ _ _).gradient.trans (congrArg (factor • ·) (unscaled_query plus))⟩

def centered (plus : Bool) (order : Fin 64 → Exchange.Id) : Space :=
  let g := fun i ↦ gradient (loss (v i) (z i) (y i)) (weights plus)
  (∑ i ∈ Exchange.top order, g i) - (1/4 : ℝ) • ∑ i, g i

theorem centered_eq (plus : Bool) (order : Fin 64 → Exchange.Id) :
    centered plus order = factor • Exchange.direction plus order := by
  simp only [centered, (recorded_gradients plus).1, Exchange.direction_eq_decoded, smul_sub, ← smul_sum,
    smul_smul]
  rw [mul_comm (a := factor) (b := 1/4)]

theorem factor_cosine (x y : Space) : Exchange.cosine (factor • x) (factor • y) = Exchange.cosine x y := by
  rw [Exchange.cosine, Exchange.cosine, real_inner_smul_left, real_inner_smul_right, norm_smul, norm_smul,
    Real.norm_eq_abs, abs_of_pos factor_pos, ← mul_assoc,
    show factor * ‖x‖ * (factor * ‖y‖) = factor * factor * (‖x‖*‖y‖) by ring]
  exact mul_div_mul_left _ _ (mul_ne_zero factor_pos.ne' factor_pos.ne')

/-- Opposite centered updates on the adverse panel for the actual logistic gradients. -/
theorem centered_cosines :
    Exchange.cosine (centered true Exchange.headId) (centered true (Exchange.fullId true)) = 1 ∧
    Exchange.cosine (centered false Exchange.headId) (centered false (Exchange.fullId false)) = -1 := by
  simpa only [centered_eq, factor_cosine] using Exchange.exchange_cosines

end ProbeLimits.FullPanels.ExchangeClassifier
