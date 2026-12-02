module

public import GradientSelection.Witness.RankingBounds
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.InnerProductSpace.SingularValues
public import Mathlib.Tactic

/-!
# Gradients of the explicit two-hidden-unit network

Inputs have one common coordinate and one private coordinate. Evaluating a
weight row at an input therefore adds its common and private entries. The
parameter derivative below permits independent perturbations of every head,
feature and hidden-weight coordinate. The loss is class-zero binary
cross-entropy, written as the logarithm of one plus the exponential logit gap.
-/

@[expose] public section

noncomputable section

namespace GradientSelection.Witness.Network

open Real Filter
open scoped Topology BigOperators

inductive RowKind | H | D | V₁ | V₂ deriving DecidableEq

def featureValue : RowKind → ℝ
  | .H => 4 | .D => 3 | .V₁ => 5 | .V₂ => 6

def center (r : RowKind) : ℝ := 4 * featureValue r

def offset (positive : Bool) : RowKind → ℝ
  | .H => if positive then 33/4 else -33/4
  | .D => if positive then -45/4 else 45/4
  | .V₁ => 35/2 | .V₂ => 21

def wrongProbability : RowKind → ℝ
  | .H => 1/9 | .D => 1/17 | .V₁ => 1/5 | .V₂ => 1/3

private theorem gate_positive (s : Bool) (r : RowKind) :
    0 < center r + offset s r ∧ 0 < center r - offset s r := by
  cases r <;> cases s <;> norm_num [center, featureValue, offset]

/-- `none` is column zero of B; `some i` is the private column of input i. -/
structure Parameters (ι : Type*) where
  w₀ : ℝ
  w₁ : ℝ
  c₀ : ℝ
  c₁ : ℝ
  a₀ : ℝ
  a₁ : ℝ
  b₀ : Option ι → ℝ
  b₁ : Option ι → ℝ

variable {ι : Type*}

def checkpoint (kind : ι → RowKind) (s : Bool) : Parameters ι where
  w₀ := -log 2 / 2
  w₁ := log 2 / 2
  c₀ := 7 * log 2 / 2
  c₁ := -7 * log 2 / 2
  a₀ := 1/8
  a₁ := 1/8
  b₀ := fun | none => 1 | some i => center (kind i) - 1 + offset s (kind i)
  b₁ := fun | none => 1 | some i => center (kind i) - 1 - offset s (kind i)

def perturb (P U : Parameters ι) (t : ℝ) : Parameters ι where
  w₀ := P.w₀ + t * U.w₀
  w₁ := P.w₁ + t * U.w₁
  c₀ := P.c₀ + t * U.c₀
  c₁ := P.c₁ + t * U.c₁
  a₀ := P.a₀ + t * U.a₀
  a₁ := P.a₁ + t * U.a₁
  b₀ := fun j => P.b₀ j + t * U.b₀ j
  b₁ := fun j => P.b₁ j + t * U.b₁ j

def inputRead (b : Option ι → ℝ) (i : ι) : ℝ := b none + b (some i)

def feature (P : Parameters ι) (i : ι) : ℝ :=
  P.a₀ * max 0 (inputRead P.b₀ i) + P.a₁ * max 0 (inputRead P.b₁ i)

/-- The difference of the wrong and correct class logits. -/
def logitGap (P : Parameters ι) (i : ι) : ℝ :=
  (P.w₁ - P.w₀) * feature P i + (P.c₁ - P.c₀)

def loss (P : Parameters ι) (i : ι) : ℝ := log (1 + exp (logitGap P i))

theorem binary_cross_entropy (z₀ z₁ : ℝ) :
    -log (exp z₀ / (exp z₀ + exp z₁)) = log (1 + exp (z₁ - z₀)) := by
  rw [log_div (exp_pos _).ne' (by positivity), log_exp, exp_sub,
    show 1 + exp z₁ / exp z₀ = (exp z₀ + exp z₁) / exp z₀ by field_simp,
    log_div (by positivity) (exp_pos _).ne', log_exp]
  ring

private theorem checkpoint_gate_inputs (kind : ι → RowKind) (s : Bool) (i : ι) :
    inputRead (checkpoint kind s).b₀ i = center (kind i) + offset s (kind i) ∧
    inputRead (checkpoint kind s).b₁ i = center (kind i) - offset s (kind i) := by
  constructor <;> simp [checkpoint, inputRead] <;> ring

theorem checkpoint_feature (kind : ι → RowKind) (s : Bool) (i : ι) :
    feature (checkpoint kind s) i = featureValue (kind i) := by
  obtain ⟨h₀, h₁⟩ := checkpoint_gate_inputs kind s i
  obtain ⟨hp, hm⟩ := gate_positive s (kind i)
  rw [feature, h₀, h₁, max_eq_right hp.le, max_eq_right hm.le]
  simp only [checkpoint, center]
  ring

theorem checkpoint_probability (kind : ι → RowKind) (s : Bool) (i : ι) :
    exp (logitGap (checkpoint kind s) i) / (1 + exp (logitGap (checkpoint kind s) i)) =
      wrongProbability (kind i) := by
  have he (n : ℕ) : exp (-(n * log 2)) = (2 ^ n : ℝ)⁻¹ := by
    rw [exp_neg, exp_nat_mul, exp_log (by norm_num : (0 : ℝ) < 2)]
  have hg : logitGap (checkpoint kind s) i = -((7 - featureValue (kind i)) * log 2) := by
    rw [logitGap, checkpoint_feature]
    simp only [checkpoint]
    ring
  rw [hg]
  cases kind i <;> norm_num [featureValue, wrongProbability,
    show exp (-(3 * log 2)) = (2^3 : ℝ)⁻¹ from he 3,
    show exp (-(4 * log 2)) = (2^4 : ℝ)⁻¹ from he 4,
    show exp (-(2 * log 2)) = (2^2 : ℝ)⁻¹ from he 2, exp_neg, exp_nat_mul, exp_log]

theorem affine_deriv (p u : ℝ) :
    HasDerivAt (fun t : ℝ => p + t*u) u 0 := by
  simpa using ((hasDerivAt_id (0 : ℝ)).mul_const u).const_add p

private theorem active_relu_deriv {f : ℝ → ℝ} {v : ℝ} (hd : HasDerivAt f v 0) (hp : 0 < f 0) :
    HasDerivAt (fun t ↦ max 0 (f t)) v 0 := by
  apply hd.congr_of_eventuallyEq
  have hnear := (continuousAt_const : ContinuousAt (fun _ : ℝ ↦ (0 : ℝ)) 0).eventually_lt
    hd.continuousAt hp
  filter_upwards [hnear] with t ht using max_eq_right ht.le

private theorem active_gate_deriv (P U : Option ι → ℝ) (i : ι) (h : 0 < inputRead P i) :
    HasDerivAt (fun t => max 0 (inputRead (fun j => P j + t * U j) i)) (inputRead U i) 0 := by
  apply active_relu_deriv
  · exact (affine_deriv (P none) (U none)).add (affine_deriv (P (some i)) (U (some i)))
  · simpa using h

def featureDifferential (kind : ι → RowKind) (s : Bool) (i : ι) (U : Parameters ι) : ℝ :=
  let r := kind i
  U.a₀ * (center r + offset s r) + U.a₁ * (center r - offset s r) +
    (inputRead U.b₀ i + inputRead U.b₁ i) / 8

/-- The differential of the loss in arbitrary independent parameter coordinates. -/
def differential (kind : ι → RowKind) (s : Bool) (i : ι) (U : Parameters ι) : ℝ :=
  let r := kind i
  let h := featureValue r
  wrongProbability r * ((U.w₁ - U.w₀)*h + (U.c₁ - U.c₀) + log 2 * featureDifferential kind s i U)

theorem checkpoint_feature_derivative (kind : ι → RowKind) (s : Bool) (i : ι) (U : Parameters ι) :
    HasDerivAt (fun t => feature (perturb (checkpoint kind s) U t) i)
      (featureDifferential kind s i U) 0 := by
  let P := checkpoint kind s
  obtain ⟨hb₀, hb₁⟩ := checkpoint_gate_inputs kind s i
  change inputRead P.b₀ i = _ at hb₀
  change inputRead P.b₁ i = _ at hb₁
  obtain ⟨hp, hm⟩ := gate_positive s (kind i)
  have d₀ := active_gate_deriv P.b₀ U.b₀ i (hb₀ ▸ hp)
  have d₁ := active_gate_deriv P.b₁ U.b₁ i (hb₁ ▸ hm)
  have dfeat := ((affine_deriv P.a₀ U.a₀).mul d₀).add ((affine_deriv P.a₁ U.a₁).mul d₁)
  change HasDerivAt (fun t => feature (perturb P U t) i) _ 0 at dfeat
  convert dfeat using 1
  simp only [featureDifferential, zero_mul, add_zero, hb₀, hb₁, max_eq_right hp.le,
    max_eq_right hm.le, show P.a₀ = 1/8 from rfl, show P.a₁ = 1/8 from rfl]
  ring

theorem checkpoint_loss_derivative (kind : ι → RowKind) (s : Bool) (i : ι) (U : Parameters ι) :
    HasDerivAt (fun t => loss (perturb (checkpoint kind s) U t) i)
      (differential kind s i U) 0 := by
  let P := checkpoint kind s
  have dfeat := checkpoint_feature_derivative kind s i U
  have dgap := (((affine_deriv P.w₁ U.w₁).sub (affine_deriv P.w₀ U.w₀)).mul dfeat).add
    ((affine_deriv P.c₁ U.c₁).sub (affine_deriv P.c₀ U.c₀))
  change HasDerivAt (fun t => logitGap (perturb P U t) i) _ 0 at dgap
  have dl := (dgap.exp.const_add 1).log (by positivity)
  change HasDerivAt (fun t => loss (perturb P U t) i) _ 0 at dl
  convert dl using 1
  have hp0 : perturb P U 0 = P := by cases P; simp [perturb]
  simp only [Pi.sub_apply, zero_mul, add_zero]
  change _ = exp (logitGap (perturb P U 0) i) *
    (((U.w₁ - U.w₀) * feature (perturb P U 0) i + (P.w₁ - P.w₀) * featureDifferential kind s i U) +
      (U.c₁ - U.c₀)) / (1 + exp (logitGap (perturb P U 0) i))
  rw [hp0, show feature P i = featureValue (kind i) from checkpoint_feature kind s i]
  have prob := checkpoint_probability kind s i
  change exp (logitGap P i) / (1 + exp (logitGap P i)) = _ at prob
  rw [differential, ← prob]
  have hw : P.w₁ - P.w₀ = log 2 := by simp [P, checkpoint]; ring
  rw [hw]
  ring

variable [DecidableEq ι]

/-- A backpropagated row, given its two logit coefficients and the resulting
feature coefficient. Both active input columns of each hidden unit are kept. -/
def parameterRow (kind : ι → RowKind) (s : Bool) (i : ι) (correct wrong slope : ℝ) :
    Parameters ι :=
  let r := kind i
  let b (j : Option ι) := (if j = none then slope / 8 else 0) +
    (if j = some i then slope / 8 else 0)
  ⟨correct * featureValue r, wrong * featureValue r, correct, wrong,
    slope * (center r + offset s r), slope * (center r - offset s r), b, b⟩

/-- The loss has logit coefficients `(-p,p)` and feature coefficient `log 2 * p`. -/
def gradient (kind : ι → RowKind) (s : Bool) (i : ι) : Parameters ι :=
  let p := wrongProbability (kind i)
  parameterRow kind s i (-p) p (log 2 * p)

variable [Fintype ι]

/-- Euclidean pairing over every separately trainable coordinate. -/
def parameterDot (P U : Parameters ι) : ℝ :=
  P.w₀ * U.w₀ + P.w₁ * U.w₁ + P.c₀ * U.c₀ + P.c₁ * U.c₁ +
    P.a₀ * U.a₀ + P.a₁ * U.a₁ +
    ∑ j, P.b₀ j * U.b₀ j + ∑ j, P.b₁ j * U.b₁ j

theorem parameterRow_dot (kind : ι → RowKind) (s : Bool) (i : ι) (c w v : ℝ)
    (U : Parameters ι) :
    parameterDot (parameterRow kind s i c w v) U =
      (c*U.w₀ + w*U.w₁) * featureValue (kind i) + v * featureDifferential kind s i U +
        (c*U.c₀ + w*U.c₁) := by
  simp [parameterDot, parameterRow, featureDifferential, inputRead, add_mul, ite_mul, Finset.sum_add_distrib]
  ring

theorem parameterDot_gradient (kind : ι → RowKind) (s : Bool) (i : ι) (U : Parameters ι) :
    parameterDot (gradient kind s i) U = differential kind s i U := by
  rw [gradient, parameterRow_dot, differential]
  ring

/-- The displayed gradient represents the loss derivative for every simultaneous
perturbation of every trainable parameter. -/
theorem gradient_represents_derivative (kind : ι → RowKind) (s : Bool) (i : ι) (U : Parameters ι) :
    HasDerivAt (fun t => loss (perturb (checkpoint kind s) U t) i)
      (parameterDot (gradient kind s i) U) 0 :=
  parameterDot_gradient kind s i U ▸ checkpoint_loss_derivative kind s i U

theorem gradient_gram (kind : ι → RowKind) (s : Bool) (i j : ι) :
    parameterDot (gradient kind s i) (gradient kind s j) =
    2 * wrongProbability (kind i) * wrongProbability (kind j) *
      (featureValue (kind i) * featureValue (kind j) + 1 +
        log 2 ^ 2 * (center (kind i) * center (kind j) + offset s (kind i) * offset s (kind j) +
          (if i = j then 2 else 1) / 64)) := by
  rw [parameterDot_gradient]
  by_cases hij : i = j <;> simp [differential, featureDifferential, gradient, parameterRow, inputRead, hij] <;> ring

def validationScore (kind : ι → RowKind) (s : Bool) (i u v : ι) : ℝ :=
  (parameterDot (gradient kind s i) (gradient kind s u) +
    parameterDot (gradient kind s i) (gradient kind s v)) / 2

/-- The four score/diagonal polynomial rows in Appendix A are obtained from
the two actual gradients at each checkpoint. The validation mean uses both
validation rows with equal weight. -/
theorem gradient_table (kind : ι → RowKind) (s : Bool) (h d u v : ι)
    (hh : kind h = .H) (hd : kind d = .D) (hu : kind u = .V₁) (hv : kind v = .V₂) :
    validationScore kind s h u v = scoreH s (log 2 ^ 2) ∧
    validationScore kind s d u v = scoreD s (log 2 ^ 2) ∧
    parameterDot (gradient kind s h) (gradient kind s h) = normH (log 2 ^ 2) ∧
    parameterDot (gradient kind s d) (gradient kind s d) = normD (log 2 ^ 2) := by
  have hhu : h ≠ u := fun e => by cases hh.symm.trans ((congrArg kind e).trans hu)
  have hhv : h ≠ v := fun e => by cases hh.symm.trans ((congrArg kind e).trans hv)
  have hdu : d ≠ u := fun e => by cases hd.symm.trans ((congrArg kind e).trans hu)
  have hdv : d ≠ v := fun e => by cases hd.symm.trans ((congrArg kind e).trans hv)
  cases s <;>
    norm_num [validationScore, gradient_gram, hh, hd, hu, hv, hhu, hhv, hdu, hdv,
      featureValue, center, offset, wrongProbability, scoreH, scoreD, headH, headD, normH, normD] <;>
    (repeat' apply And.intro) <;> ring

/-- The full dot and squared cosine comparisons against the validation mean
reverse between the two checkpoints. The common validation norm cancels. -/
theorem gradient_rank_reversal (kind : ι → RowKind) (h d u v : ι)
    (hh : kind h = .H) (hd : kind d = .D) (hu : kind u = .V₁) (hv : kind v = .V₂) :
    let score := fun s i => validationScore kind s i u v
    let n := fun s i => parameterDot (gradient kind s i) (gradient kind s i)
    score true d < score true h ∧ score false h < score false d ∧
    score true d ^ 2 / n true d < score true h ^ 2 / n true h ∧
    score false h ^ 2 / n false h < score false d ^ 2 / n false d := by
  obtain ⟨ph, pd, pnh, pnd⟩ := gradient_table kind true h d u v hh hd hu hv
  obtain ⟨mh, md, mnh, mnd⟩ := gradient_table kind false h d u v hh hd hu hv
  simpa only [ph, pd, pnh, pnd, mh, md, mnh, mnd] using
    reversedRanking_of_gradientTable _ logTwoSquared_bounds.1 logTwoSquared_bounds.2

/-- The distinction between candidate and validation rows governs the sign
change of the antisymmetric component of the feature gradient. -/
def candidate : RowKind → Bool
  | .H | .D => true
  | .V₁ | .V₂ => false

/-- Named features, head gradients, and both logits are identical on every row.
Every validation gradient agrees coordinate by coordinate, and all within-cohort
Gram entries agree, including candidate diagonals and validation cross terms. -/
theorem matched_gradient_observations (kind : ι → RowKind) :
    (∀ i, feature (checkpoint kind true) i = feature (checkpoint kind false) i) ∧
    (∀ i, let f := featureValue (kind i)
          let P := checkpoint kind true
          let M := checkpoint kind false
          (P.w₀*f + P.c₀, P.w₁*f + P.c₁) = (M.w₀*f + M.c₀, M.w₁*f + M.c₁)) ∧
    (∀ i, let g := gradient kind true i
          let g' := gradient kind false i
          (g.w₀, g.w₁, g.c₀, g.c₁) = (g'.w₀, g'.w₁, g'.c₀, g'.c₁)) ∧
    (∀ i, candidate (kind i) = false → gradient kind true i = gradient kind false i) ∧
    (∀ i j, candidate (kind i) = candidate (kind j) →
      parameterDot (gradient kind true i) (gradient kind true j) =
        parameterDot (gradient kind false i) (gradient kind false j)) := by
  refine ⟨fun i => (checkpoint_feature kind true i).trans (checkpoint_feature kind false i).symm,
    fun _ => rfl, fun _ => rfl, ?_, ?_⟩
  · intro i hi
    cases h : kind i <;> simp [h, candidate] at hi <;> simp [gradient, parameterRow, h, offset]
  · intro i j hc
    rw [gradient_gram, gradient_gram]
    cases hi : kind i <;> cases hj : kind j <;> simp [hi, hj, candidate] at hc <;>
      norm_num [offset]

/-- B as a matrix on the shared input coordinates. False and true index
the first and second hidden rows, respectively. -/
def hiddenMatrix (P : Parameters ι) : Matrix Bool (Option ι) ℝ :=
  fun r => if r then P.b₁ else P.b₀

omit [DecidableEq ι] in
/-- Candidate counts balance the signed diagonal changes. The off-diagonal
entries agree term by term. This gives the full left Gram of B, whose
eigenvalues are its squared singular values including multiplicity. -/
theorem hidden_weight_gram_eq (kind : ι → RowKind)
    (hbal : (Finset.univ.filter (fun i => kind i = .H)).card =
      (Finset.univ.filter (fun i => kind i = .D)).card) :
    let B := hiddenMatrix (checkpoint kind true)
    let C := hiddenMatrix (checkpoint kind false)
    B * B.transpose = C * C.transpose := by
  dsimp only
  ext r c
  let B := hiddenMatrix (checkpoint kind true)
  let C := hiddenMatrix (checkpoint kind false)
  let k : ℝ := if r = c then (if r then -495 else 495) else 0
  have hdiff (i : ι) :
      B r (some i) * B c (some i) - C r (some i) * C c (some i) =
        k * ((if kind i = .H then 1 else 0) - (if kind i = .D then 1 else 0)) := by
    cases r <;> cases c <;> cases hi : kind i <;>
      norm_num [B, C, k, hiddenMatrix, checkpoint, hi, center, featureValue, offset]
  have hzero : B r none * B c none - C r none * C c none = 0 := by
    cases r <;> cases c <;> norm_num [B, C, hiddenMatrix, checkpoint]
  change (∑ j, B r j * B c j) = ∑ j, C r j * C c j
  apply sub_eq_zero.mp
  rw [← Finset.sum_sub_distrib, Fintype.sum_option, hzero, zero_add]
  simp only [hdiff, ← Finset.mul_sum, Finset.sum_sub_distrib, Finset.sum_boole, hbal,
    sub_self, mul_zero]

/-- The displacement of input i in direction v is evaluated at every column. -/
def panelInput (i : ι) (j : Option ι) : ℝ :=
  (if j = none then 1 else 0) + (if j = some i then 1 else 0)

def rowApply (b x : Option ι → ℝ) : ℝ := ∑ j, b j * x j

def inputFeature (P : Parameters ι) (x : Option ι → ℝ) : ℝ :=
  P.a₀ * max 0 (rowApply P.b₀ x) + P.a₁ * max 0 (rowApply P.b₁ x)

theorem inputFeature_panel (P : Parameters ι) (i : ι) :
    inputFeature P (panelInput i) = feature P i := by
  simp [inputFeature, feature, rowApply, inputRead, panelInput, mul_add, mul_ite, Finset.sum_add_distrib]

private theorem rowApply_perturb (b v : Option ι → ℝ) (i : ι) (t : ℝ) :
    rowApply b (fun j => panelInput i j + t * v j) = inputRead b i + t * rowApply b v := by
  simp [rowApply, inputRead, panelInput, mul_add, mul_ite, Finset.sum_add_distrib, Finset.mul_sum,
    mul_left_comm]

private theorem active_input_deriv (b v : Option ι → ℝ) (i : ι) (h : 0 < inputRead b i) :
    HasDerivAt (fun t => max 0 (rowApply b (fun j => panelInput i j + t*v j))) (rowApply b v) 0 := by
  simp_rw [rowApply_perturb]
  exact active_relu_deriv (affine_deriv (inputRead b i) (rowApply b v)) (by simpa using h)

/-- The actual input-feature derivative is the same linear functional at
every named panel point and at both checkpoints. -/
theorem input_feature_derivative (kind : ι → RowKind) (s : Bool) (i : ι) (v : Option ι → ℝ) :
    let P := checkpoint kind s
    HasDerivAt (fun t => inputFeature P (fun j => panelInput i j + t*v j))
      (rowApply (fun | none => 2 | some j => 2 * (center (kind j) - 1)) v / 8) 0 := by
  dsimp only
  let P := checkpoint kind s
  obtain ⟨hb₀, hb₁⟩ := checkpoint_gate_inputs kind s i
  obtain ⟨hp, hm⟩ := gate_positive s (kind i)
  have h := ((active_input_deriv P.b₀ v i (hb₀ ▸ hp)).const_mul P.a₀).add
    ((active_input_deriv P.b₁ v i (hb₁ ▸ hm)).const_mul P.a₁)
  change HasDerivAt (fun t => inputFeature P (fun j => panelInput i j + t*v j)) _ 0 at h
  convert h using 1
  change _ = 1/8 * rowApply P.b₀ v + 1/8 * rowApply P.b₁ v
  have hrow (j : Option ι) :
      (match j with | none => 2 | some u => 2 * (center (kind u) - 1)) = P.b₀ j + P.b₁ j := by
    cases j <;> simp [P, checkpoint] <;> ring
  simp only [rowApply, hrow, add_mul, Finset.sum_add_distrib]
  ring

private theorem adjointGram_charpoly (B : Matrix Bool (Option ι) ℝ) :
    (LinearMap.adjoint B.toEuclideanLin ∘ₗ B.toEuclideanLin).charpoly =
      (B.transpose * B).charpoly := by
  rw [← Matrix.toEuclideanLin_conjTranspose_eq_adjoint, Matrix.conjTranspose_eq_transpose_of_trivial]
  change ((B.transpose.toLpLin 2 2) ∘ₗ (B.toLpLin 2 2)).charpoly = _
  rw [← Matrix.toLpLin_mul_same, Matrix.toLpLin_eq_toLin, Matrix.charpoly_toLin]

/-- Equality of Mathlib's ordered singular value sequences, with multiplicities. -/
theorem hidden_weight_singularValues (kind : ι → RowKind)
    (hbal : (Finset.univ.filter (fun i => kind i = .H)).card =
      (Finset.univ.filter (fun i => kind i = .D)).card) :
    (hiddenMatrix (checkpoint kind true)).toEuclideanLin.singularValues =
      (hiddenMatrix (checkpoint kind false)).toEuclideanLin.singularValues := by
  let B := hiddenMatrix (checkpoint kind true)
  let C := hiddenMatrix (checkpoint kind false)
  have hleft : B * B.transpose = C * C.transpose := hidden_weight_gram_eq kind hbal
  have hpoly : (B.transpose * B).charpoly = (C.transpose * C).charpoly := by
    apply (Polynomial.isRegular_X_pow (R := ℝ) (Fintype.card Bool)).left.eq_iff.mp
    rw [← Matrix.charpoly_mul_comm' B B.transpose, ← Matrix.charpoly_mul_comm' C C.transpose, hleft]
  have he := (B.toEuclideanLin.isSymmetric_adjoint_comp_self.eigenvalues_eq_eigenvalues_iff
    rfl C.toEuclideanLin.isSymmetric_adjoint_comp_self rfl).2
    ((adjointGram_charpoly B).trans (hpoly.trans (adjointGram_charpoly C).symm))
  change B.toEuclideanLin.singularValues = C.toEuclideanLin.singularValues
  ext i
  by_cases hi : i < Module.finrank ℝ (EuclideanSpace ℝ (Option ι))
  · rw [B.toEuclideanLin.singularValues_of_lt rfl hi, C.toEuclideanLin.singularValues_of_lt rfl hi, he]
  · simp [LinearMap.singularValues_of_finrank_le (hi := le_of_not_gt hi)]

/-- The input derivative for either actual output logit uses its own scalar
readout weight and the common feature derivative. -/
theorem input_logit_derivative (kind : ι → RowKind) (s : Bool) (i : ι)
    (v : Option ι → ℝ) (wrong : Bool) :
    let P := checkpoint kind s
    let w := if wrong then P.w₁ else P.w₀
    let c := if wrong then P.c₁ else P.c₀
    HasDerivAt (fun t => w * inputFeature P (fun j => panelInput i j + t*v j) + c)
      ((if wrong then log 2 / 2 else - log 2 / 2) *
        (rowApply (fun | none => 2 | some j => 2 * (center (kind j) - 1)) v / 8)) 0 := by
  dsimp only
  let P := checkpoint kind s
  exact ((input_feature_derivative kind s i v).const_mul (if wrong then P.w₁ else P.w₀)).add_const _

end GradientSelection.Witness.Network
