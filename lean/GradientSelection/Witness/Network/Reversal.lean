module

public import GradientSelection.Witness.Network.Ranking

/-! The shared-architecture, shared-panel rank reversal and its matched observations. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Witness.Network

open scoped InnerProductSpace

variable {ι : Type*} [Fintype ι]

def inputLogit (P : Parameters ι) (x : Option ι → ℝ) (wrong : Bool) : ℝ :=
  (if wrong then P.w₁ else P.w₀) * inputFeature P x + (if wrong then P.c₁ else P.c₀)

def featureWeight (P : Parameters ι) : Matrix Unit Bool ℝ :=
  fun _ j ↦ if j then P.a₁ else P.a₀

def logitWeight (P : Parameters ι) : Matrix Bool Unit ℝ :=
  fun i _ ↦ if i then P.w₁ else P.w₀

omit [Fintype ι] in
theorem panelInput_injective [DecidableEq ι] : Function.Injective (panelInput (ι := ι)) := by
  intro i j he
  by_contra h
  have := congrFun he (some i)
  simp [panelInput, h] at this

/-- All network measurements in the proposition, on the same named panel
points. Jacobians are tested on every perturbation of the relevant coordinates. -/
structure MatchedPanelObservations (k : ℕ) : Prop where
  features : ∀ i : Panel k, feature (checkpoint panelKind true) i = feature (checkpoint panelKind false) i
  logits : ∀ (i : Panel k) (b : Bool), inputLogit (checkpoint panelKind true) (panelInput i) b =
    inputLogit (checkpoint panelKind false) (panelInput i) b
  headGradients : ∀ i : Panel k, headGradient true i = headGradient false i
  validationGradients : ∀ b, fullGradient (k := k) true (validationRow b) =
    fullGradient false (validationRow b)
  cohortGrams : ∀ i j : Panel k, candidate (panelKind i) = candidate (panelKind j) →
    ⟪fullGradient true i, fullGradient true j⟫_ℝ = ⟪fullGradient false i, fullGradient false j⟫_ℝ
  featureInputJacobian : ∀ (i : Panel k) (v : Option (Panel k) → ℝ),
    deriv (fun t ↦ inputFeature (checkpoint panelKind true) (fun j ↦ panelInput i j + t*v j)) 0 =
    deriv (fun t ↦ inputFeature (checkpoint panelKind false) (fun j ↦ panelInput i j + t*v j)) 0
  logitInputJacobian : ∀ (i : Panel k) (v : Option (Panel k) → ℝ) (b : Bool),
    deriv (fun t ↦ inputLogit (checkpoint panelKind true) (fun j ↦ panelInput i j + t*v j) b) 0 =
    deriv (fun t ↦ inputLogit (checkpoint panelKind false) (fun j ↦ panelInput i j + t*v j) b) 0
  outputJacobianNorms : ∀ (i : Panel k) (a : OutputCombination),
    ‖parameterVector (jacobianRow panelKind true i a)‖ = ‖parameterVector (jacobianRow panelKind false i a)‖
  hiddenSingularValues : (hiddenMatrix (checkpoint (panelKind (k := k)) true)).toEuclideanLin.singularValues =
    (hiddenMatrix (checkpoint (panelKind (k := k)) false)).toEuclideanLin.singularValues
  featureSingularValues : (featureWeight (checkpoint (panelKind (k := k)) true)).toEuclideanLin.singularValues =
    (featureWeight (checkpoint (panelKind (k := k)) false)).toEuclideanLin.singularValues
  logitSingularValues : (logitWeight (checkpoint (panelKind (k := k)) true)).toEuclideanLin.singularValues =
    (logitWeight (checkpoint (panelKind (k := k)) false)).toEuclideanLin.singularValues

theorem panel_matched_observations (k : ℕ) : MatchedPanelObservations k := by
  obtain ⟨hf,_,_,hval,hgram⟩ := matched_gradient_observations (panelKind (k := k))
  refine ⟨hf,?_,fun _ ↦ rfl,?_,?_,?_,?_,?_,hidden_weight_singularValues _ (panel_kind_balance k),
    rfl,rfl⟩
  · intro i b
    simp only [inputLogit, inputFeature_panel, hf]
    rfl
  · intro b
    apply congrArg parameterVector
    exact hval (validationRow b) (by cases b <;> rfl)
  · intro i j h
    exact (parameterVector_inner _ _).trans ((hgram i j h).trans (parameterVector_inner _ _).symm)
  · intro i v
    exact (input_feature_derivative panelKind true i v).deriv.trans
      (input_feature_derivative panelKind false i v).deriv.symm
  · intro i v b
    exact (input_logit_derivative panelKind true i v b).deriv.trans
      (input_logit_derivative panelKind false i v b).deriv.symm
  · intro i a
    apply (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
    rw [← real_inner_self_eq_norm_sq, ← real_inner_self_eq_norm_sq, parameterVector_inner, parameterVector_inner]
    exact matched_parameter_jacobian_gram panelKind i a a

/-- For every positive k, the same 2k+2 distinct labeled inputs give the
matched observations and the opposite full-gradient top-k sets. Every score
uses the equal-weight validation mean of gradients of the class-zero loss. -/
theorem network_rank_reversal (k : ℕ) (hk : 0 < k) :
    Fintype.card (Panel k) = 2*k + 2 ∧ Function.Injective (panelInput (ι := Panel k)) ∧
    MatchedPanelObservations k ∧ Disjoint (groupSet k true) (groupSet k false) ∧
    (groupSet k true)ᶜ = groupSet k false ∧
    ∀ s : Bool,
      (∀ (i : Panel k) (U : Parameters (Panel k)),
        HasDerivAt (fun t ↦ loss (perturb (checkpoint panelKind s) U t) i)
          ⟪fullGradient s i, parameterVector U⟫_ℝ 0) ∧
      (0 < ‖validationMean (headGradient (k := k) s)‖ ∧ 0 < ‖validationMean (fullGradient (k := k) s)‖ ∧
        ∀ i : Candidate k, 0 < ‖headGradient s (candidateRow i)‖ ∧ 0 < ‖fullGradient s (candidateRow i)‖) ∧
      Conditioned.wins (panelDot (headGradient s)) (groupSet k true) k ∧
      Conditioned.wins (panelCosine (headGradient s)) (groupSet k true) k ∧
      Conditioned.wins (panelDot (fullGradient s)) (groupSet k s) k ∧
      Conditioned.wins (panelCosine (fullGradient s)) (groupSet k s) k := by
  refine ⟨panel_card k,panelInput_injective,panel_matched_observations k,groupSet_disjoint k,
    groupSet_compl k,fun s ↦ ⟨?_,panel_norms_positive k hk s,panel_rankings k hk s⟩⟩
  intro i U
  rw [fullGradient, parameterVector_inner]
  exact gradient_represents_derivative panelKind s i U

end GradientSelection.Witness.Network
