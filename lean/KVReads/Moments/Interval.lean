module

public import KVReads.Moments.Approximation
public import Mathlib.Algebra.Polynomial.Degree.Lemmas
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv

/-! Attainment, positive- and zero-width intervals, and invariance under score shifts. -/

@[expose] public section

namespace KVReads.Moments

open scoped BigOperators
noncomputable section

theorem relativeError_isGreatest {r : ℕ} {a b : ℝ} (hab : a ≤ b) (c : Coeff r) :
    IsGreatest (Set.range fun s : Score a b ↦ |1 - Real.exp (-(s : ℝ)) * polyValue c s|)
      (relativeError a b c) := by
  let f := (1 : C(Score a b, ℝ)) - weightedPolynomial r a b c
  let s₀ : Score a b := ⟨a, le_rfl, hab⟩
  obtain ⟨s, _, hmax⟩ := isCompact_univ.exists_isMaxOn (s := (Set.univ : Set (Score a b)))
    ⟨s₀, Set.mem_univ _⟩ (f := fun z ↦ ‖f z‖) f.continuous.norm.continuousOn
  have hn : ‖f‖ ≤ ‖f s‖ := (f.norm_le (norm_nonneg _)).2 fun z ↦ hmax (Set.mem_univ z)
  have heq : ‖f s‖ = ‖f‖ := le_antisymm (f.norm_coe_le_norm s) hn
  refine ⟨⟨s, ?_⟩, fun _ ⟨z, hz⟩ ↦ hz ▸ pointwise_relativeError_le c z⟩
  simpa [f, relativeError, weightedPolynomial_apply, Real.norm_eq_abs] using heq

/-- The least of the attained interval maxima over actual polynomials of degree ≤ r. -/
theorem bestError_polynomial_minimax (r : ℕ) {a b : ℝ} (hab : a ≤ b) :
    IsLeast {δ : ℝ | ∃ p : Polynomial ℝ, p.degree ≤ r ∧
      IsGreatest (Set.range fun s : Score a b ↦ |1 - Real.exp (-(s : ℝ)) * p.eval (s : ℝ)|) δ}
      (bestError r a b) := by
  let equiv := Polynomial.degreeLTEquiv ℝ (r + 1)
  have deg (p : Polynomial ℝ) : p ∈ Polynomial.degreeLT ℝ (r + 1) ↔ p.degree ≤ r := by
    rw [Polynomial.degreeLT_succ_eq_degreeLE, Polynomial.mem_degreeLE]
  have greatest (p : Polynomial.degreeLT ℝ (r + 1)) :
      IsGreatest (Set.range fun s : Score a b ↦ |1 - Real.exp (-(s : ℝ)) * p.val.eval (s : ℝ)|)
        (relativeError a b (equiv p)) := by
    simpa only [equiv, polyValue_polynomial] using relativeError_isGreatest hab (equiv p)
  constructor
  · obtain ⟨c, hc⟩ := (bestError_isLeast r a b).1
    let p := equiv.symm c
    refine ⟨p.val, (deg _).mp p.property, ?_⟩
    simpa [p, hc] using greatest p
  · rintro δ ⟨p, hp, hmax⟩
    let q : Polynomial.degreeLT ℝ (r + 1) := ⟨p, (deg _).mpr hp⟩
    exact (bestError_le (equiv q)).trans_eq ((greatest q).unique hmax)

/-- A degree-`r` polynomial has zero derivative of order `r + 1`. -/
private theorem iteratedDeriv_polyValue {r : ℕ} (c : Coeff r) (x : ℝ) :
    iteratedDeriv (r + 1) (polyValue c) x = 0 := by
  unfold polyValue
  rw [iteratedDeriv_fun_sum (f := fun j y ↦ c j * y ^ (j : ℕ)) (by
    intro i _
    fun_prop)]
  apply Finset.sum_eq_zero
  intro i _
  rw [iteratedDeriv_const_mul_field (c i) (· ^ (i : ℕ)), iteratedDeriv_pow,
    Nat.descFactorial_of_lt i.isLt]
  simp

/-- On a positive-width interval, the relative approximation error is strictly positive.
A zero residual would make the polynomial and the exponential agree on the interior. -/
theorem bestError_pos {r : ℕ} {a b : ℝ} (hab : a < b) : 0 < bestError r a b := by
  apply lt_of_le_of_ne bestError_nonneg
  intro hzero
  obtain ⟨c, hc⟩ := (bestError_isLeast r a b).1
  have hagree : Set.EqOn (polyValue c) Real.exp (Set.Ioo a b) := by
    intro x hx
    have hres := pointwise_relativeError_le c ⟨x, hx.1.le, hx.2.le⟩
    rw [hc, ← hzero] at hres
    apply mul_left_cancel₀ (Real.exp_ne_zero (-x))
    simpa [Real.exp_neg] using (sub_eq_zero.mp (abs_nonpos_iff.mp hres)).symm
  obtain ⟨x, hax, hxb⟩ := exists_between hab
  have hd := hagree.iteratedDeriv_of_isOpen isOpen_Ioo (r + 1) ⟨hax, hxb⟩
  rw [iteratedDeriv_polyValue, iteratedDeriv_eq_iterate, Real.iter_deriv_exp] at hd
  exact (Real.exp_ne_zero x) hd.symm

theorem bestError_singleton (r : ℕ) (a : ℝ) : bestError r a a = 0 := by
  classical
  let c : Coeff r := Pi.single 0 (Real.exp a)
  apply le_antisymm ((bestError_le c).trans ?_) bestError_nonneg
  apply (ContinuousMap.norm_le _ (le_refl 0)).2
  intro s
  have hs : (s : ℝ) = a := le_antisymm s.2.2 s.2.1
  simp [weightedPolynomial_apply, polyValue, c, Pi.single_apply, hs, Real.exp_neg]

/-- Multiplying p(X-h) by exp(h) preserves the relative residual after shifting by h. -/
private theorem translated_coeff {r : ℕ} (c : Coeff r) (h : ℝ) :
    ∃ d : Coeff r, ∀ s : ℝ, polyValue d (s + h) = Real.exp h * polyValue c s := by
  let p := (Polynomial.degreeLTEquiv ℝ (r + 1)).symm c
  let q := Polynomial.C (Real.exp h) * p.val.comp (Polynomial.X - Polynomial.C h)
  have hp : p.val.natDegree ≤ r := by
    apply Polynomial.natDegree_le_iff_degree_le.mpr
    have bound (g : Polynomial ℝ) (hg : g ∈ Polynomial.degreeLT ℝ (r + 1)) : g.degree ≤ r := by
      rwa [Polynomial.degreeLT_succ_eq_degreeLE, Polynomial.mem_degreeLE] at hg
    exact bound p.val p.property
  have hq : q ∈ Polynomial.degreeLT ℝ (r + 1) := by
    rw [Polynomial.degreeLT_succ_eq_degreeLE, Polynomial.mem_degreeLE, ← Polynomial.natDegree_le_iff_degree_le]
    exact (Polynomial.natDegree_C_mul_le ..).trans (by
      rw [Polynomial.natDegree_comp, Polynomial.natDegree_X_sub_C, mul_one]
      exact hp)
  refine ⟨Polynomial.degreeLTEquiv ℝ (r + 1) ⟨q, hq⟩, fun s ↦ ?_⟩
  rw [polyValue_polynomial]
  change q.eval (s + h) = _
  simp only [q, Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_comp, Polynomial.eval_sub,
    Polynomial.eval_X, add_sub_cancel_right]
  rw [← polyValue_polynomial p]
  simp [p]

private theorem bestError_translate_le (r : ℕ) (a b h : ℝ) :
    bestError r (a + h) (b + h) ≤ bestError r a b := by
  obtain ⟨c, hc⟩ := (bestError_isLeast r a b).1
  obtain ⟨d, hd⟩ := translated_coeff c h
  apply (bestError_le d).trans
  rw [← hc]
  apply (ContinuousMap.norm_le _ (norm_nonneg _)).2
  intro s
  let z : Score a b := ⟨s.1 - h, by constructor <;> linarith [s.2.1, s.2.2]⟩
  have heval : polyValue d (s : ℝ) = Real.exp h * polyValue c z := by
    simpa [z] using hd (s.1 - h)
  change |1 - weightedPolynomial r (a + h) (b + h) d s| ≤ _
  rw [weightedPolynomial_apply, heval, ← mul_assoc, ← Real.exp_add]
  have hex : -(s : ℝ) + h = -(z : ℝ) := by dsimp [z]; ring
  rw [hex]
  exact pointwise_relativeError_le c z

theorem bestError_translate (r : ℕ) (a b h : ℝ) :
    bestError r (a + h) (b + h) = bestError r a b := by
  apply le_antisymm (bestError_translate_le r a b h)
  simpa using bestError_translate_le r (a + h) (b + h) (-h)

theorem bestError_width (r : ℕ) (a b : ℝ) :
    bestError r a b = bestError r 0 (b - a) := by
  simpa [sub_eq_add_neg] using (bestError_translate r a b (-a)).symm

end
end KVReads.Moments
