module

public import ProbeLimits.FullPanels.Direction
public import Mathlib.Analysis.Calculus.Gradient.Basic
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv

/-! Differentiate the label-zero logistic loss with respect to all coordinates of
the readout, hidden vector and trainable matrix. The input is a linear combination
of 64 candidate coordinate vectors and the query coordinate vector. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.FullPanels

open Finset Neighbors InnerProductSpace
open scoped InnerProductSpace

set_option maxRecDepth 2048

abbrev Datum := Id ⊕ Unit
abbrev Input := Datum → ℝ

def setting (tau : Id → ℝ) : Space :=
  pack ![1,0,0] theta (fun i ↦ hiddenRow i (tau i))

def baseHead : Datum → Fin 3 → ℝ := Sum.elim headRow (fun _ ↦ headQuery)

def matrixAt (d : Datum) (p : Space) (j : Hidden) : ℝ :=
  d.elim (fun i ↦ p (.inr (.inr (i,j)))) (fun _ ↦ hiddenQuery j)

def offset : Datum → ℝ := Sum.elim (fun _ ↦ ell * delta) (fun _ ↦ 0)

def correction (d : Datum) (p : Space) : ℝ :=
  (∑ j, matrixAt d p j * p (.inr (.inl j))) - offset d

def response (d : Datum) (p : Space) : ℝ :=
  (∑ k, baseHead d k * p (.inl k)) + p (.inl 0) * correction d p

/-- The feature map on a general input, including the residual term in its first channel. -/
def features (x : Input) (p : Space) (k : Fin 3) : ℝ :=
  (∑ d, x d * baseHead d k) + if k = 0 then ∑ d, x d * correction d p else 0

def logit (x : Input) (p : Space) : ℝ := 2 * ∑ k, p (.inl k) * features x p k
def loss (x : Input) (p : Space) : ℝ := Real.log (1 + Real.exp (logit x p))
def basisInput (d : Datum) : Input := fun e ↦ if e = d then 1 else 0

theorem logit_linear (x : Input) (p : Space) :
    logit x p = 2 * ∑ d, x d * response d p := by
  unfold logit features response
  congr 1
  simp only [mul_add, sum_add_distrib, mul_ite, mul_zero, sum_ite_eq', mem_univ, ite_true]
  rw [mul_sum]
  congr 1
  · simp_rw [mul_sum]
    rw [sum_comm]
    apply sum_congr rfl
    intro d _
    apply sum_congr rfl
    intro k _
    ring
  · apply sum_congr rfl
    intro d _
    ring

theorem correction_zero (tau : Id → ℝ) (d : Datum) : correction d (setting tau) = 0 := by
  cases d with
  | inl i =>
    change (∑ j, hiddenRow i (tau i) j * (if j = lastHidden then ell else 0)) - ell * delta = 0
    simp [hiddenRow, lastHidden, mul_comm]
  | inr _ =>
    change (∑ j, hiddenQuery j * (if j = lastHidden then ell else 0)) - 0 = 0
    simp [mul_ite, hiddenQuery, lastHidden]

theorem response_zero (tau : Id → ℝ) (d : Datum) : response d (setting tau) = 0 := by
  rw [response, correction_zero, mul_zero, add_zero]
  cases d <;> simp [setting, pack, baseHead, headRow, headQuery, Fin.sum_univ_three]

/-- This one binary classifier has the zero logit on every input at every parameter
setting in the family. Its feature vector is the same for every such setting. -/
theorem forward_fixed (tau : Id → ℝ) (x : Input) :
    logit x (setting tau) = 0 ∧ features x (setting tau) = fun k ↦ ∑ d, x d * baseHead d k := by
  constructor
  · rw [logit_linear]
    simp [response_zero]
  · funext k
    simp [features, correction_zero]

theorem loss_basis (d : Datum) :
    loss (basisInput d) = fun p ↦ Real.log (1 + Real.exp (2 * response d p)) := by
  funext p
  simp [loss, logit_linear, basisInput, ite_mul]

def proj (c : Coord) : Space →L[ℝ] ℝ := EuclideanSpace.proj c

private theorem coord_deriv (c : Coord) (p : Space) :
    HasFDerivAt (fun t : Space ↦ t c) (proj c) p := (proj c).hasFDerivAt

def matrixDeriv (d : Datum) (j : Hidden) : Space →L[ℝ] ℝ :=
  d.elim (fun i ↦ proj (.inr (.inr (i,j)))) (fun _ ↦ 0)

private theorem matrix_deriv (d : Datum) (p : Space) (j : Hidden) :
    HasFDerivAt (fun t ↦ matrixAt d t j) (matrixDeriv d j) p := by
  cases d with
  | inl i => exact coord_deriv _ _
  | inr _ => exact hasFDerivAt_const _ _

def headDeriv (d : Datum) : Space →L[ℝ] ℝ :=
  ∑ k, baseHead d k • proj (.inl k)

def correctionDeriv (d : Datum) (p : Space) : Space →L[ℝ] ℝ :=
  ∑ j, (matrixAt d p j • proj (.inr (.inl j)) + p (.inr (.inl j)) • matrixDeriv d j)

private theorem response_deriv (d : Datum) (tau : Id → ℝ) :
    HasFDerivAt (response d) (headDeriv d + correctionDeriv d (setting tau)) (setting tau) := by
  let p := setting tau
  have hh : HasFDerivAt (fun t : Space ↦ ∑ k, baseHead d k * t (.inl k)) (headDeriv d) p := by
    simpa [headDeriv] using HasFDerivAt.fun_sum (u := univ)
      (fun k _ ↦ (coord_deriv (.inl k) p).const_mul (baseHead d k))
  have hc : HasFDerivAt (correction d) (correctionDeriv d p) p := by
    unfold correction correctionDeriv
    exact (HasFDerivAt.fun_sum (u := univ)
        (fun j _ ↦ (matrix_deriv d p j).fun_mul (coord_deriv (.inr (.inl j)) p))).sub_const (offset d)
  have hp : p (.inl 0) = 1 := rfl
  unfold response
  simpa only [p, hp, correction_zero, zero_smul, one_smul, add_zero] using
    hh.fun_add ((coord_deriv (.inl 0) p).fun_mul hc)

theorem inner_pack_right (u : Fin 3 → ℝ) (v : Hidden → ℝ) (M : Id → Hidden → ℝ) (x : Space) :
    ⟪pack u v M, x⟫_ℝ = (∑ k, u k * x (.inl k)) +
      (∑ j, v j * x (.inr (.inl j))) + ∑ i, ∑ j, M i j * x (.inr (.inr (i,j))) := by
  have h : x = pack (fun k ↦ x (.inl k)) (fun j ↦ x (.inr (.inl j)))
      (fun i j ↦ x (.inr (.inr (i,j)))) := by
    ext c
    rcases c with k | j | ⟨i,j⟩ <;> rfl
  conv_lhs => rw [h, inner_pack]

def gradientRow (tau : Id → ℝ) : Datum → Space := Sum.elim (panel tau) (fun _ ↦ query)

private theorem dual_row (tau : Id → ℝ) (d : Datum) :
    toDual ℝ Space (gradientRow tau d) = headDeriv d + correctionDeriv d (setting tau) := by
  ext x
  rw [toDual_apply_apply, _root_.add_apply]
  cases d with
  | inl i =>
    change ⟪pack (headRow i) (hiddenRow i (tau i)) (matrixRow i),x⟫_ℝ = _
    rw [inner_pack_right]
    simp only [headDeriv, correctionDeriv, baseHead, Sum.elim_inl, _root_.sum_apply,
      _root_.add_apply, _root_.smul_apply, smul_eq_mul, proj,
      EuclideanSpace.coe_proj, matrixAt, matrixDeriv, setting, pack, PiLp.toLp_apply,
      Sum.elim_inr, Function.uncurry_apply_pair, sum_add_distrib, matrixRow, ite_mul, zero_mul,
      sum_ite_irrel, sum_const_zero, sum_ite_eq', mem_univ, ite_true]
    ring
  | inr _ =>
    change ⟪pack headQuery hiddenQuery (fun _ _ ↦ 0),x⟫_ℝ = _
    rw [inner_pack_right]
    simp [headDeriv, correctionDeriv, baseHead, matrixAt, matrixDeriv, proj]

private theorem logistic_at_zero :
    HasDerivAt (fun z : ℝ ↦ Real.log (1 + Real.exp (2*z))) 1 0 := by
  have h := ((hasDerivAt_id (0 : ℝ)).const_mul 2).exp.const_add 1
  convert h.log (by norm_num : 1 + Real.exp (2*id (0:ℝ)) ≠ 0) using 1 <;> norm_num

/-- These are the Euclidean gradients of the actual logistic loss on the fixed
coordinate inputs, including differentiation of every trainable matrix entry. -/
theorem classifier_gradient (tau : Id → ℝ) (d : Datum) :
    HasGradientAt (loss (basisInput d)) (gradientRow tau d) (setting tau) := by
  rw [hasGradientAt_iff_hasFDerivAt, dual_row, loss_basis]
  have h : HasDerivAt (fun z : ℝ ↦ Real.log (1 + Real.exp (2*z))) 1 (response d (setting tau)) := by
    rw [response_zero]
    exact logistic_at_zero
  simpa [Function.comp_def] using h.comp_hasFDerivAt (setting tau) (response_deriv d tau)

theorem candidate_gradient (tau : Id → ℝ) (i : Id) :
    gradient (loss (basisInput (.inl i))) (setting tau) = row i (tau i) :=
  (classifier_gradient tau (.inl i)).gradient

theorem query_gradient (tau : Id → ℝ) :
    gradient (loss (basisInput (.inr ()))) (setting tau) = query :=
  (classifier_gradient tau (.inr ())).gradient

end ProbeLimits.FullPanels
