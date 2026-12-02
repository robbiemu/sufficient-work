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

private theorem linearPerturbation (p u : ℝ) :
    HasDerivAt (fun t : ℝ => p + t*u) u 0 := by
  simpa using ((hasDerivAt_id (0 : ℝ)).mul_const u).const_add p

variable [DecidableEq ι]

/-- Row of the parameter Jacobian for the chosen scalar output. -/
def jacobianRow (kind : ι → RowKind) (s : Bool) (i : ι) (a : OutputCombination) : Parameters ι :=
  let r := kind i
  let b (j : Option ι) := (if j = none then a.slope / 8 else 0) +
    (if j = some i then a.slope / 8 else 0)
  ⟨a.correct * featureValue r, a.wrong * featureValue r, a.correct, a.wrong,
    a.slope * (center r + offset s r), a.slope * (center r - offset s r), b, b⟩

variable [Fintype ι]

private theorem jacobianRow_dot (kind : ι → RowKind) (s : Bool) (i : ι)
    (a : OutputCombination) (U : Parameters ι) :
    parameterDot (jacobianRow kind s i a) U =
      (a.correct*U.w₀ + a.wrong*U.w₁) * featureValue (kind i) +
      a.slope * featureDifferential kind s i U + (a.correct*U.c₀ + a.wrong*U.c₁) := by
  simp [parameterDot, jacobianRow, featureDifferential, inputRead, add_mul, ite_mul, Finset.sum_add_distrib]
  ring

theorem jacobianRow_represents_derivative (kind : ι → RowKind) (s : Bool) (i : ι)
    (a : OutputCombination) (U : Parameters ι) :
    HasDerivAt (fun t => a.value (perturb (checkpoint kind s) U t) i)
      (parameterDot (jacobianRow kind s i a) U) 0 := by
  let P := checkpoint kind s
  have dw := (((linearPerturbation P.w₀ U.w₀).const_mul a.correct).const_add a.feature).add
    ((linearPerturbation P.w₁ U.w₁).const_mul a.wrong)
  have dc := ((linearPerturbation P.c₀ U.c₀).const_mul a.correct).add
    ((linearPerturbation P.c₁ U.c₁).const_mul a.wrong)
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
  cases hi : kind i <;> simp [featureDifferential, jacobianRow, inputRead, hi, offset] <;> ring_nf <;> simp

end GradientSelection.Witness.Network
