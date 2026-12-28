module

public import Mathlib.Analysis.InnerProductSpace.PiL2
public import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The four-coordinate unit-gradient chart in the known-order converse. Both the
projected and full scores below are Euclidean cosines with the given query. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Rank.Gradient

open scoped InnerProductSpace

abbrev Space := EuclideanSpace ℝ (Fin 4)

def four (a b c d : ℝ) : Space := WithLp.toLp 2 ![a, b, c, d]

def scale : ℝ := (Real.sqrt 2)⁻¹

def scaledFour (a b c d : ℝ) : Space := four (scale*a) (scale*b) (scale*c) (scale*d)

def query : Space := scaledFour 1 0 1 0

def head (v : Space) : Space := four (v 0) (v 1) 0 0

def candidate (h f : ℝ) : Space :=
  scaledFour h (Real.sqrt (1 - h ^ 2)) (2*f - h) (Real.sqrt (1 - (2*f - h) ^ 2))

def cosine (a b : Space) : ℝ := ⟪a, b⟫_ℝ / (‖a‖ * ‖b‖)

private theorem inner_four (a b c d x y z w : ℝ) :
    ⟪four a b c d, four x y z w⟫_ℝ = a*x + b*y + c*z + d*w := by
  simp [four, EuclideanSpace.inner_toLp_toLp, dotProduct, Fin.sum_univ_four, mul_comm]

private theorem inner_scaled (a b c d x y z w : ℝ) :
    ⟪scaledFour a b c d, scaledFour x y z w⟫_ℝ = (a*x + b*y + c*z + d*w) / 2 := by
  have hsq : scale ^ 2 = 1 / 2 := by norm_num [scale, inv_pow, Real.sq_sqrt]
  rw [scaledFour, scaledFour, inner_four]
  calc
    _ = scale ^ 2 * (a*x + b*y + c*z + d*w) := by ring
    _ = _ := by rw [hsq]; ring

private theorem head_scaled (a b c d : ℝ) : head (scaledFour a b c d) = scaledFour a b 0 0 := by
  simp [head, scaledFour, four]

theorem head_fixed (h f g : ℝ) : head (candidate h f) = head (candidate h g) := by
  simp only [candidate, head_scaled]

theorem query_unit : ‖query‖ = 1 := by
  have hs : ‖query‖ ^ 2 = 1 := by
    rw [← real_inner_self_eq_norm_sq, query, inner_scaled]
    norm_num
  nlinarith only [hs, norm_nonneg query]

private theorem sqrt_coordinates {h f : ℝ} (hh : 0 < h ∧ h < 1/4) (hf : 1/4 < f ∧ f < 3/8) :
    Real.sqrt (1 - h ^ 2) ^ 2 = 1 - h ^ 2 ∧
      Real.sqrt (1 - (2*f - h) ^ 2) ^ 2 = 1 - (2*f - h) ^ 2 := by
  have hs {x : ℝ} (hx : -1 ≤ x ∧ x ≤ 1) : 0 ≤ 1 - x ^ 2 := by
    nlinarith only [mul_nonneg (show 0 ≤ 1-x by linarith [hx.2]) (show 0 ≤ 1+x by linarith [hx.1])]
  exact ⟨Real.sq_sqrt (hs (by constructor <;> linarith [hh.1, hh.2])),
    Real.sq_sqrt (hs (by constructor <;> linarith [hh.1, hh.2, hf.1, hf.2]))⟩

/-- The normalized row has unit length. Its projected cosine is `h` and its full
cosine is `f`. Varying `f` keeps both head coordinates fixed. -/
theorem realizes_keys {h f : ℝ} (hh : 0 < h ∧ h < 1/4) (hf : 1/4 < f ∧ f < 3/8) :
    ‖candidate h f‖ = 1 ∧ cosine (head query) (head (candidate h f)) = h ∧
      cosine query (candidate h f) = f := by
  obtain ⟨hs, ht⟩ := sqrt_coordinates hh hf
  have hu : ‖candidate h f‖ = 1 := by
    have hsquare : ‖candidate h f‖ ^ 2 = 1 := by
      rw [← real_inner_self_eq_norm_sq, candidate, inner_scaled]
      nlinarith only [hs, ht]
    nlinarith only [hsquare, norm_nonneg (candidate h f)]
  have hq : ‖head query‖ ^ 2 = 1/2 := by
    rw [← real_inner_self_eq_norm_sq, query, head_scaled, inner_scaled]
    norm_num
  have hc : ‖head (candidate h f)‖ ^ 2 = 1/2 := by
    rw [← real_inner_self_eq_norm_sq, candidate, head_scaled, inner_scaled]
    nlinarith only [hs]
  have heq := (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp (hq.trans hc.symm)
  refine ⟨hu, ?_, ?_⟩
  · rw [cosine, ← heq, ← sq, hq, query, candidate, head_scaled, head_scaled, inner_scaled]
    ring
  · rw [cosine, query_unit, hu, query, candidate, inner_scaled]
    ring

end ProbeLimits.Rank.Gradient
