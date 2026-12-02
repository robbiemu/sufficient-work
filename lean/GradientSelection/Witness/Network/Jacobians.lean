module

public import GradientSelection.Witness.Network

/-! The parameter-Jacobian Gram of the scalar feature and the two logits on each panel input. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Witness.Network

open Real

variable {ι : Type*}

/-- Coefficients of a linear combination of the feature, the class-zero logit
and the class-one logit. The three coordinate choices give the named outputs. -/
structure OutputCombination where
  feature : ℝ
  correct : ℝ
  wrong : ℝ

def OutputCombination.value (a : OutputCombination) (P : Parameters ι) (i : ι) : ℝ :=
  (a.feature + a.correct * P.w₀ + a.wrong * P.w₁) * GradientSelection.Witness.Network.feature P i +
    (a.correct * P.c₀ + a.wrong * P.c₁)

def OutputCombination.slope (a : OutputCombination) : ℝ :=
  a.feature + a.correct * (-log 2/2) + a.wrong * (log 2/2)

variable [DecidableEq ι]

/-- Row of the parameter Jacobian for the chosen scalar output. -/
def jacobianRow (kind : ι → RowKind) (s : Bool) (i : ι) (a : OutputCombination) : Parameters ι :=
  parameterRow kind s i a.correct a.wrong a.slope

/-- The loss gradient is the parameter Jacobian applied to its two logit adjoints. -/
theorem gradient_eq_jacobianRow (kind : ι → RowKind) (s : Bool) (i : ι) :
    let p := wrongProbability (kind i)
    gradient kind s i = jacobianRow kind s i ⟨0, -p, p⟩ := by
  dsimp [gradient, jacobianRow, OutputCombination.slope]
  congr 1
  ring

variable [Fintype ι]

private theorem jacobianRow_dot (kind : ι → RowKind) (s : Bool) (i : ι)
    (a : OutputCombination) (U : Parameters ι) :
    parameterDot (jacobianRow kind s i a) U =
      (a.correct*U.w₀ + a.wrong*U.w₁) * featureValue (kind i) +
      a.slope * featureDifferential kind s i U + (a.correct*U.c₀ + a.wrong*U.c₁) :=
  parameterRow_dot kind s i a.correct a.wrong a.slope U

theorem jacobianRow_represents_derivative (kind : ι → RowKind) (s : Bool) (i : ι)
    (a : OutputCombination) (U : Parameters ι) :
    HasDerivAt (fun t => a.value (perturb (checkpoint kind s) U t) i)
      (parameterDot (jacobianRow kind s i a) U) 0 := by
  let P := checkpoint kind s
  have dw := (((affine_deriv P.w₀ U.w₀).const_mul a.correct).const_add a.feature).add
    ((affine_deriv P.w₁ U.w₁).const_mul a.wrong)
  have dc := ((affine_deriv P.c₀ U.c₀).const_mul a.correct).add
    ((affine_deriv P.c₁ U.c₁).const_mul a.wrong)
  have dh := checkpoint_feature_derivative kind s i U
  have d := (dw.mul dh).add dc
  change HasDerivAt (fun t => a.value (perturb P U t) i) _ 0 at d
  convert d using 1
  rw [jacobianRow_dot]
  have hp : perturb (checkpoint kind s) U 0 = checkpoint kind s := by simp [perturb, checkpoint]
  simp only [Pi.add_apply, zero_mul, add_zero, hp, checkpoint_feature]
  rfl

/-- Every pair of Jacobian rows has the same dot at both checkpoints, at each
fixed input. Taking the same row twice gives the corresponding squared norms. -/
theorem matched_parameter_jacobian_gram (kind : ι → RowKind) (i : ι) (a b : OutputCombination) :
    parameterDot (jacobianRow kind true i a) (jacobianRow kind true i b) =
      parameterDot (jacobianRow kind false i a) (jacobianRow kind false i b) := by
  rw [jacobianRow_dot, jacobianRow_dot]
  cases hi : kind i <;> simp [featureDifferential, jacobianRow, parameterRow, inputRead, hi, offset] <;> ring_nf <;> simp

end GradientSelection.Witness.Network
