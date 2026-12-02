module

public import GradientSelection.Witness.Network.Jacobians
public import GradientSelection.Pairwise.Angles

/-! Full parameter and head gradients in Euclidean coordinates. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Witness.Network

open scoped InnerProductSpace

variable {ι : Type*} [Fintype ι]

abbrev ParameterSpace (ι : Type*) := EuclideanSpace ℝ (Fin 6 ⊕ (Option ι ⊕ Option ι))

def parameterVector (P : Parameters ι) : ParameterSpace ι := WithLp.toLp 2
  (Sum.elim ![P.w₀, P.w₁, P.c₀, P.c₁, P.a₀, P.a₁] (Sum.elim P.b₀ P.b₁))

theorem parameterVector_inner (P U : Parameters ι) :
    ⟪parameterVector P, parameterVector U⟫_ℝ = parameterDot P U := by
  simp [parameterVector, EuclideanSpace.inner_toLp_toLp, dotProduct, Fintype.sum_sum_type,
    Fin.sum_univ_succ, parameterDot, mul_comm]
  ring

def headVector (P : Parameters ι) : EuclideanSpace ℝ (Fin 4) :=
  WithLp.toLp 2 ![P.w₀, P.w₁, P.c₀, P.c₁]

omit [Fintype ι] in
theorem headVector_inner (P U : Parameters ι) :
    ⟪headVector P, headVector U⟫_ℝ = P.w₀*U.w₀ + P.w₁*U.w₁ + P.c₀*U.c₀ + P.c₁*U.c₁ := by
  simp [headVector, EuclideanSpace.inner_toLp_toLp, dotProduct, Fin.sum_univ_succ]
  ring

omit [Fintype ι] in
theorem headVector_norm_sq (P : Parameters ι) :
    ‖headVector P‖ ^ 2 = P.w₀*P.w₀ + P.w₁*P.w₁ + P.c₀*P.c₀ + P.c₁*P.c₁ :=
  (real_inner_self_eq_norm_sq _).symm.trans (headVector_inner P P)

end GradientSelection.Witness.Network
