module

public import GradientSelection.Witness.Network.Coordinates
public import GradientSelection.Witness.Network.Panel

/-! Signed dot and cosine rankings against the actual two-point validation mean. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Witness.Network

open scoped InnerProductSpace

variable {k : ℕ} {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

def fullGradient (s : Bool) (i : Panel k) : ParameterSpace (Panel k) :=
  parameterVector (gradient panelKind s i)

def headGradient (s : Bool) (i : Panel k) : EuclideanSpace ℝ (Fin 4) :=
  headVector (gradient panelKind s i)

def validationMean (g : Panel k → E) : E :=
  (1/2 : ℝ) • (g (validationRow false) + g (validationRow true))

def panelDot (g : Panel k → E) (i : Candidate k) : ℝ :=
  ⟪g (candidateRow i), validationMean g⟫_ℝ

def panelCosine (g : Panel k → E) (i : Candidate k) : ℝ :=
  Pairwise.normalizedDot (g (candidateRow i)) (validationMean g)

private theorem full_dot_eq (s : Bool) (i : Candidate k) :
    panelDot (fullGradient s) i =
      validationScore panelKind s (candidateRow i) (validationRow false) (validationRow true) := by
  simp [panelDot, validationMean, fullGradient, validationScore, real_inner_smul_right,
    inner_add_right, parameterVector_inner]
  ring

private theorem full_norm_sq_eq (s : Bool) (i : Panel k) :
    ‖fullGradient s i‖ ^ 2 = parameterDot (gradient panelKind s i) (gradient panelKind s i) := by
  rw [← real_inner_self_eq_norm_sq]
  exact parameterVector_inner _ _

/-- The constant columns in the manuscript table are exactly the head dots and
squared head norms. -/
theorem head_gradient_table (s : Bool) (h d : Fin k) :
    panelDot (headGradient s) (groupCandidate true h) = headH ∧
    panelDot (headGradient s) (groupCandidate false d) = headD ∧
    ‖headGradient s (groupRow true h)‖^2 = normH 0 ∧
    ‖headGradient s (groupRow false d)‖^2 = normD 0 := by
  norm_num [panelDot, validationMean, headGradient, real_inner_smul_right, inner_add_right,
    headVector_inner, headVector_norm_sq, gradient, parameterRow, groupRow, groupCandidate, candidateRow,
    validationRow, panelKind, wrongProbability, featureValue, headH, headD, normH, normD]

/-- A strictly positive dot certifies that both vectors used to normalize it are nonzero. -/
theorem norms_pos_of_positive_dot {x m : E} (h : 0 < ⟪x,m⟫_ℝ) : 0 < ‖x‖ ∧ 0 < ‖m‖ := by
  constructor <;> apply norm_pos_iff.mpr <;> rintro rfl <;> simp at h

/-- On the positive sign stratum, comparing squared ratios preserves the
ordering of the original signed cosines, including the common validation norm. -/
theorem signed_cosine_lt_of_sq_ratio {x y m : E} (hx : 0 < ⟪x,m⟫_ℝ) (hy : 0 < ⟪y,m⟫_ℝ)
    (hlt : ⟪x,m⟫_ℝ ^ 2 / ‖x‖ ^ 2 < ⟪y,m⟫_ℝ ^ 2 / ‖y‖ ^ 2) :
    Pairwise.normalizedDot x m < Pairwise.normalizedDot y m := by
  obtain ⟨hnx, hm⟩ := norms_pos_of_positive_dot hx
  have hny := (norms_pos_of_positive_dot hy).1
  rw [← div_pow, ← div_pow] at hlt
  have h := (sq_lt_sq₀ (div_pos hx hnx).le (div_pos hy hny).le).mp hlt
  simpa only [Pairwise.normalizedDot, ← div_div] using (div_lt_div_iff_of_pos_right hm).mpr h

private theorem group_dots_positive (s : Bool) (h d : Fin k) :
    (0 < panelDot (headGradient s) (groupCandidate true h) ∧
      0 < panelDot (headGradient s) (groupCandidate false d)) ∧
    (0 < panelDot (fullGradient s) (groupCandidate true h) ∧
      0 < panelDot (fullGradient s) (groupCandidate false d)) := by
  obtain ⟨hH,hD,_,_⟩ := head_gradient_table s h d
  obtain ⟨fH,fD,_,_⟩ := gradient_table panelKind s (groupRow true h) (groupRow false d)
    (validationRow false) (validationRow true) rfl rfl rfl rfl
  rw [hH, hD, full_dot_eq, full_dot_eq]
  change _ ∧ 0 < validationScore panelKind s (groupRow true h) _ _ ∧
    0 < validationScore panelKind s (groupRow false d) _ _
  rw [fH, fD]
  cases s <;> norm_num [headH, headD, scoreH, scoreD] <;> constructor <;> positivity

/-- The head gradients at either checkpoint rank every H candidate above every D candidate. -/
theorem head_group_comparison (s : Bool) (h d : Fin k) :
    panelDot (headGradient s) (groupCandidate false d) <
      panelDot (headGradient s) (groupCandidate true h) ∧
    panelCosine (headGradient s) (groupCandidate false d) <
      panelCosine (headGradient s) (groupCandidate true h) := by
  obtain ⟨hH,hD,nH,nD⟩ := head_gradient_table s h d
  obtain ⟨⟨pH,pD⟩,_⟩ := group_dots_positive s h d
  refine ⟨hH ▸ hD ▸ headRanking.1, signed_cosine_lt_of_sq_ratio pD pH ?_⟩
  change panelDot (headGradient s) (groupCandidate false d) ^ 2 /
    ‖headGradient s (groupRow false d)‖ ^ 2 < panelDot (headGradient s) (groupCandidate true h) ^ 2 /
    ‖headGradient s (groupRow true h)‖ ^ 2
  rw [hH, hD, nH, nD]
  exact headRanking.2

/-- The full Euclidean gradients rank H first at the positive checkpoint and D
first at the negative checkpoint, for the signed dot and cosine alike. -/
theorem full_group_comparison (s : Bool) (i j : Fin k) :
    panelDot (fullGradient s) (groupCandidate (!s) j) <
      panelDot (fullGradient s) (groupCandidate s i) ∧
    panelCosine (fullGradient s) (groupCandidate (!s) j) <
      panelCosine (fullGradient s) (groupCandidate s i) := by
  have compare (h d : Fin k) := gradient_rank_reversal panelKind (groupRow true h) (groupRow false d)
    (validationRow false) (validationRow true) rfl rfl rfl rfl
  have dot (s g : Bool) (i : Fin k) : panelDot (fullGradient s) (groupCandidate g i) =
      validationScore panelKind s (groupRow g i) (validationRow false) (validationRow true) :=
    full_dot_eq s _
  have ratio (s g : Bool) (i : Fin k) :
      ⟪fullGradient s (groupRow g i), validationMean (fullGradient s)⟫_ℝ ^ 2 /
        ‖fullGradient s (groupRow g i)‖^2 =
      validationScore panelKind s (groupRow g i) (validationRow false) (validationRow true) ^ 2 /
        parameterDot (gradient panelKind s (groupRow g i)) (gradient panelKind s (groupRow g i)) := by
    change panelDot (fullGradient s) (groupCandidate g i) ^ 2 / _ = _
    rw [dot, full_norm_sq_eq]
  cases s
  · obtain ⟨_,dots,_,ratios⟩ := compare j i
    obtain ⟨_,pH,pD⟩ := group_dots_positive false j i
    simp only [Bool.not_false]
    refine ⟨by simpa only [dot] using dots, signed_cosine_lt_of_sq_ratio pH pD ?_⟩
    exact (ratio false true j) ▸ (ratio false false i) ▸ ratios
  · obtain ⟨dots,_,ratios,_⟩ := compare i j
    obtain ⟨_,pH,pD⟩ := group_dots_positive true i j
    simp only [Bool.not_true]
    refine ⟨by simpa only [dot] using dots, signed_cosine_lt_of_sq_ratio pD pH ?_⟩
    exact (ratio true false j) ▸ (ratio true true i) ▸ ratios

theorem wins_groupSet (score : Candidate k → ℝ) (isH : Bool)
    (hgap : ∀ i j : Fin k, score (groupCandidate (!isH) j) < score (groupCandidate isH i)) :
    Conditioned.wins score (groupSet k isH) k := by
  refine ⟨groupSet_card _ _, ?_⟩
  intro i hi j hj
  obtain ⟨v,rfl⟩ := mem_groupSet.mp hi
  obtain ⟨w,rfl⟩ := notMem_groupSet.mp hj
  unfold Conditioned.cutoff
  split <;> first | exact hgap v w | exact (hgap v w).le

/-- Dot and cosine use nonzero validation means and nonzero candidate gradients
for the entire shared panel. -/
theorem panel_norms_positive (k : ℕ) (hk : 0 < k) (s : Bool) :
    0 < ‖validationMean (headGradient (k := k) s)‖ ∧
    0 < ‖validationMean (fullGradient (k := k) s)‖ ∧
    ∀ i : Candidate k, 0 < ‖headGradient s (candidateRow i)‖ ∧
      0 < ‖fullGradient s (candidateRow i)‖ := by
  let v : Fin k := ⟨0, hk⟩
  obtain ⟨⟨h,_⟩,f,_⟩ := group_dots_positive s v v
  refine ⟨(norms_pos_of_positive_dot h).2,(norms_pos_of_positive_dot f).2,?_⟩
  rintro (h | d)
  · obtain ⟨⟨a,_⟩,b,_⟩ := group_dots_positive s h v
    exact ⟨(norms_pos_of_positive_dot a).1,(norms_pos_of_positive_dot b).1⟩
  · obtain ⟨⟨_,a⟩,_,b⟩ := group_dots_positive s v d
    exact ⟨(norms_pos_of_positive_dot a).1,(norms_pos_of_positive_dot b).1⟩

/-- Both head procedures select the same size-k group. The two full procedures
select that group at the positive checkpoint and its complement at the negative one. -/
theorem panel_rankings (k : ℕ) (_hk : 0 < k) (s : Bool) :
    Conditioned.wins (panelDot (headGradient s)) (groupSet k true) k ∧
    Conditioned.wins (panelCosine (headGradient s)) (groupSet k true) k ∧
    Conditioned.wins (panelDot (fullGradient s)) (groupSet k s) k ∧
    Conditioned.wins (panelCosine (fullGradient s)) (groupSet k s) k :=
  ⟨wins_groupSet _ true fun i j ↦ (head_group_comparison s i j).1,
   wins_groupSet _ true fun i j ↦ (head_group_comparison s i j).2,
   wins_groupSet _ s fun i j ↦ (full_group_comparison s i j).1,
   wins_groupSet _ s fun i j ↦ (full_group_comparison s i j).2⟩

end GradientSelection.Witness.Network
