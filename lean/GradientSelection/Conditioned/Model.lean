module

public import GradientSelection.Pairwise.Affine
public import GradientSelection.Conditioned.Gram
public import GradientSelection.Conditioned.Ranking

/-! Signed numerators and a partially observed candidate Gram after absorbing the known
directional components. All residual rows live in one subspace of the actual gradient space. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Conditioned

open scoped InnerProductSpace
open Matrix Module

variable {I H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]

/-- The common read and residual geometry after directional absorption. -/
structure ReadModel (I H : Type*) [NormedAddCommGroup H] [InnerProductSpace ℝ H] where
  residual : Submodule ℝ H
  visible : I → H
  direction : H
  direction_unit : ‖direction‖ = 1
  visible_orthogonal : ∀ i (z : residual), ⟪visible i, (z : H)⟫_ℝ = 0
  direction_orthogonal : ∀ z : residual, ⟪(z : H), direction⟫_ℝ = 0

/-- Prescribed entries may use any index mask. A cap is an ordinary nonnegative radius. -/
structure Observations (I : Type*) where
  cap : I → ℝ
  cap_nonneg : ∀ i, 0 ≤ cap i
  mask : I → I → Prop
  entry : Matrix I I ℝ

namespace ReadModel

variable (D : ReadModel I H)

def affineRow (i : I) : Pairwise.AffineRow D.residual H where
  visible := D.visible i
  embedding := D.residual.subtypeₗᵢ
  orthogonal := D.visible_orthogonal i

def gradient (z : I → D.residual) (i : I) : H := (D.affineRow i).gradient (z i)

def numerator (i : I) : ℝ := ⟪D.visible i, D.direction⟫_ℝ

theorem gradient_numerator (z : I → D.residual) (i : I) :
    ⟪D.gradient z i, D.direction⟫_ℝ = D.numerator i := by
  change ⟪D.visible i + (z i : H), D.direction⟫_ℝ = _
  rw [inner_add_left, D.direction_orthogonal, add_zero]
  rfl

theorem gradient_sqNorm (z : I → D.residual) (i : I) :
    ‖D.gradient z i‖ ^ 2 = ‖D.visible i‖ ^ 2 + gram ℝ z i i := by
  change ‖D.visible i + (z i : H)‖ ^ 2 = _
  rw [norm_add_sq_real, D.visible_orthogonal, mul_zero, add_zero,
    gram_apply, real_inner_self_eq_norm_sq]
  rfl

theorem gradient_score (z : I → D.residual) (i : I) :
    Pairwise.normalizedDot (D.gradient z i) D.direction = D.numerator i / ‖D.gradient z i‖ := by
  rw [Pairwise.normalizedDot, D.gradient_numerator, D.direction_unit, mul_one]

theorem gradient_norm_pos (z : I → D.residual) (i : I) (h : D.numerator i ≠ 0) :
    0 < ‖D.gradient z i‖ := by
  apply norm_pos_iff.mpr
  intro hz
  apply h
  rw [← D.gradient_numerator z i, hz, inner_zero_left]

end ReadModel

variable [LinearOrder I]

/-- Smaller candidate IDs have tie priority. A size-`k` set wins exactly when every
selected key beats every excluded key. -/
def wins (score : I → ℝ) (F : Finset I) (k : ℕ) : Prop :=
  F.card = k ∧ ∀ i ∈ F, ∀ j ∉ F, cutoff (decide (i < j)) (score j) (score i)

/-- The matrix predicates with dimension and order treated separately. -/
def fitsObservations (O : Observations I) (K : Matrix I I ℝ) : Prop :=
  (∀ i, K i i ≤ O.cap i ^ 2) ∧ ∀ i j, O.mask i j → K i j = O.entry i j

def compatible (D : ReadModel I H) (O : Observations I) (z : I → D.residual) : Prop :=
  (∀ i, ‖z i‖ ≤ O.cap i) ∧ ∀ i j, O.mask i j → ⟪z i, z j⟫_ℝ = O.entry i j

omit [LinearOrder I] in
theorem compatible_iff_gram (D : ReadModel I H) (O : Observations I) (z : I → D.residual) :
    compatible D O z ↔ fitsObservations O (gram ℝ z) := by
  simp only [compatible, fitsObservations, gram_apply, real_inner_self_eq_norm_sq,
    sq_le_sq₀ (norm_nonneg _) (O.cap_nonneg _)]

/-- With `relax = false` this imposes all prescribed strict comparisons. The relaxed
version permits equality within a common sign stratum. -/
def gramWins (D : ReadModel I H) (F : Finset I) (k : ℕ) (relax : Bool)
    (K : Matrix I I ℝ) : Prop :=
  F.card = k ∧ ∀ i ∈ F, ∀ j ∉ F,
    signedCut (relax || decide (i < j)) (D.numerator i) (D.numerator j)
      (‖D.visible i‖ ^ 2 + K i i) (‖D.visible j‖ ^ 2 + K j j)

theorem wins_iff_gramWins (D : ReadModel I H) (z : I → D.residual) (F : Finset I) (k : ℕ) :
    wins (fun i ↦ Pairwise.normalizedDot (D.gradient z i) D.direction) F k ↔
      gramWins D F k false (gram ℝ z) := by
  simp only [wins, gramWins, Bool.false_or, D.gradient_score, ← D.gradient_sqNorm]
  exact and_congr_right fun _ ↦ forall_congr' fun i ↦ forall_congr' fun _ ↦
    forall_congr' fun j ↦ forall_congr' fun _ ↦
      score_iff_signedCut _ _ _ _ _ (D.gradient_norm_pos z i) (D.gradient_norm_pos z j)

variable [Fintype I]

/-- `K` is an admissible residual Gram with the exact top-set comparisons. -/
def certificate (D : ReadModel I H) (O : Observations I) (F : Finset I) (k : ℕ)
    (relax : Bool) (K : Matrix I I ℝ) : Prop :=
  K.PosSemidef ∧ K.rank ≤ finrank ℝ D.residual ∧ fitsObservations O K ∧ gramWins D F k relax K

/-- Feasibility for this exact matrix is equivalent to an actual winning panel in the
specified common residual space. -/
theorem certificate_iff_actual (D : ReadModel I H) [FiniteDimensional ℝ D.residual]
    (O : Observations I) (F : Finset I) (k : ℕ) (K : Matrix I I ℝ) :
    certificate D O F k false K ↔ ∃ z : I → D.residual,
      gram ℝ z = K ∧ compatible D O z ∧
      wins (fun i ↦ Pairwise.normalizedDot (D.gradient z i) D.direction) F k := by
  constructor
  · rintro ⟨hp, hr, ho, hf⟩
    obtain ⟨z, rfl⟩ := (exists_gram_iff (W := D.residual) K).mpr ⟨hp, hr⟩
    exact ⟨z, rfl, (compatible_iff_gram ..).mpr ho, (wins_iff_gramWins ..).mpr hf⟩
  · rintro ⟨z, rfl, ho, hf⟩
    exact ⟨posSemidef_gram ℝ z, gram_rank_le z, (compatible_iff_gram ..).mp ho,
      (wins_iff_gramWins ..).mp hf⟩

end GradientSelection.Conditioned
