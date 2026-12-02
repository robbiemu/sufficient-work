module

public import Mathlib.Analysis.Normed.Module.FiniteDimension
public import Mathlib.Topology.ContinuousMap.Compact
public import Mathlib.Tactic
public import Mathlib.Analysis.SpecialFunctions.Exp
public import Mathlib.RingTheory.Polynomial.DegreeLT

/-! Relative polynomial approximation on a closed score interval. -/

@[expose] public section

namespace KVReads.Moments

open scoped BigOperators
noncomputable section

abbrev Score (a b : ℝ) := Set.Icc a b
abbrev Coeff (r : ℕ) := Fin (r + 1) → ℝ

def polyValue {r : ℕ} (c : Coeff r) (s : ℝ) : ℝ := ∑ j, c j * s ^ (j : ℕ)

/-- Coefficient vectors give exactly the evaluations of the polynomials of degree at most r. -/
theorem polyValue_polynomial {r : ℕ} (p : Polynomial.degreeLT ℝ (r + 1)) (s : ℝ) :
    polyValue (Polynomial.degreeLTEquiv ℝ (r + 1) p) s = p.val.eval s :=
  (Polynomial.eval_eq_sum_degreeLTEquiv p.property s).symm

def relativeBasis (a b : ℝ) (j : ℕ) : C(Score a b, ℝ) :=
  ⟨fun s ↦ Real.exp (-(s : ℝ)) * (s : ℝ)^j, by fun_prop⟩

def weightedPolynomial (r : ℕ) (a b : ℝ) : Coeff r →ₗ[ℝ] C(Score a b, ℝ) where
  toFun c := ∑ j, c j • relativeBasis a b j
  map_add' c d := by simp [add_smul, Finset.sum_add_distrib]
  map_smul' t c := by simp [Finset.smul_sum, mul_smul]

theorem weightedPolynomial_apply {r : ℕ} {a b : ℝ} (c : Coeff r) (s : Score a b) :
    weightedPolynomial r a b c s = Real.exp (-(s : ℝ)) * polyValue c s := by
  simp [weightedPolynomial, polyValue, relativeBasis, Finset.mul_sum, mul_left_comm]

def relativeError {r : ℕ} (a b : ℝ) (c : Coeff r) : ℝ :=
  ‖(1 : C(Score a b, ℝ)) - weightedPolynomial r a b c‖

def bestError (r : ℕ) (a b : ℝ) : ℝ :=
  Metric.infDist (1 : C(Score a b, ℝ)) (LinearMap.range (weightedPolynomial r a b))

theorem bestError_nonneg {r : ℕ} {a b : ℝ} : 0 ≤ bestError r a b := Metric.infDist_nonneg

theorem bestError_le {r : ℕ} {a b : ℝ} (c : Coeff r) : bestError r a b ≤ relativeError a b c := by
  exact (Metric.infDist_le_dist_of_mem (Set.mem_range_self c)).trans_eq (dist_eq_norm _ _)

theorem pointwise_relativeError_le {r : ℕ} {a b : ℝ} (c : Coeff r) (s : Score a b) :
    |1 - Real.exp (-(s : ℝ)) * polyValue c s| ≤ relativeError a b c := by
  simpa [relativeError, weightedPolynomial_apply, Real.norm_eq_abs] using
    ((1 : C(Score a b, ℝ)) - weightedPolynomial r a b c).norm_coe_le_norm s

/-- The finite-dimensional range has a nearest point even in an infinite-dimensional ambient space. -/
private theorem range_nearest {D A : Type*} [AddCommGroup D] [Module ℝ D] [FiniteDimensional ℝ D]
    [NormedAddCommGroup A] [NormedSpace ℝ A] (T : D →ₗ[ℝ] A) (v : A) :
    ∃ d : D, Metric.infDist v (LinearMap.range T) = dist v (T d) := by
  let U := LinearMap.range T
  let := FiniteDimensional.proper ℝ U
  let K := Metric.closedBall (0 : U) (2 * ‖v‖)
  have hzero : (0 : U) ∈ K := by simp [K, Metric.mem_closedBall, norm_nonneg]
  obtain ⟨q, hq, hmin⟩ := (isCompact_closedBall (0 : U) (2 * ‖v‖)).exists_isMinOn
    ⟨0, hzero⟩ (f := fun u : U ↦ dist v (u : A)) (by fun_prop)
  obtain ⟨d, hd⟩ := q.property
  refine ⟨d, le_antisymm (Metric.infDist_le_dist_of_mem ⟨d, rfl⟩) ?_⟩
  apply (Metric.le_infDist ⟨0, U.zero_mem⟩).2
  intro y hy
  rw [hd]
  let z : U := ⟨y, hy⟩
  by_cases hz : z ∈ K
  · exact hmin hz
  · have hout : 2 * ‖v‖ < ‖y‖ := by simpa [K, Metric.mem_closedBall, z] using hz
    have hq0 : dist v (q : A) ≤ ‖v‖ := by simpa using hmin hzero
    have ht : ‖y‖ ≤ dist v y + ‖v‖ := by
      simpa [dist_comm y v] using dist_triangle y v 0
    linarith

theorem bestError_isLeast (r : ℕ) (a b : ℝ) :
    IsLeast (Set.range (relativeError (r := r) a b)) (bestError r a b) := by
  obtain ⟨c, hc⟩ := range_nearest (weightedPolynomial r a b) 1
  exact ⟨⟨c, (hc.trans (dist_eq_norm _ _)).symm⟩, fun _ ⟨d, hd⟩ ↦ hd ▸ bestError_le d⟩

end
end KVReads.Moments
