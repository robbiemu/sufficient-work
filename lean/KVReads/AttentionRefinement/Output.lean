module

public import Mathlib.Analysis.Normed.Module.Basic
public import Mathlib.Analysis.SpecialFunctions.Exp
public import Mathlib.Data.Fintype.Order
import Mathlib.Algebra.Module.BigOperators
import Mathlib.Tactic.Abel

/-! The dense target and its residual at the actual proposed output. Rows are indexed
by a page and a row within that page, so the two sums cover the visible history once. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.AttentionRefinement

variable {P : Type*} {I : P → Type*} [Fintype P] [∀ c, Fintype (I c)]
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

noncomputable def mass (w : (c : P) → I c → ℝ) : ℝ := ∑ c, ∑ i, w c i

theorem mass_mono (lo w : (c : P) → I c → ℝ) (hlo : ∀ c i, lo c i ≤ w c i) :
    mass lo ≤ mass w :=
  Finset.sum_le_sum fun c _ ↦ Finset.sum_le_sum fun i _ ↦ hlo c i

/-- A single visible row, such as the current local pair, gives strictly positive
mass for the paper's exponentially weighted attention, for any common score shift. -/
theorem exp_mass_pos (scores : (c : P) → I c → ℝ) (shift : ℝ) (page : P) (row : I page) :
    0 < mass (fun c i ↦ Real.exp (scores c i - shift)) := by
  apply Finset.sum_pos' (fun c _ ↦ Finset.sum_nonneg fun i _ ↦ (Real.exp_pos (scores c i - shift)).le)
  exact ⟨page, Finset.mem_univ _, Finset.sum_pos' (fun i _ ↦ (Real.exp_pos (scores page i - shift)).le)
    ⟨row, Finset.mem_univ _, Real.exp_pos _⟩⟩

noncomputable def numerator (w : (c : P) → I c → ℝ) (v : (c : P) → I c → E) : E :=
  ∑ c, ∑ i, w c i • v c i

noncomputable def denseOutput (w : (c : P) → I c → ℝ) (v : (c : P) → I c → E) : E :=
  (mass w)⁻¹ • numerator w v

/-- The maximum original value norm, using zero for an empty history. -/
noncomputable def valueScale (v : (c : P) → I c → E) : ℝ :=
  (↑(Finset.univ.sup fun c ↦ Finset.univ.sup fun i ↦ ‖v c i‖₊) : ℝ)

omit [NormedSpace ℝ E] in
theorem norm_le_valueScale (v : (c : P) → I c → E) (c : P) (i : I c) :
    ‖v c i‖ ≤ valueScale v := by
  change (↑‖v c i‖₊ : ℝ) ≤ (↑(Finset.univ.sup fun C ↦ Finset.univ.sup fun j ↦ ‖v C j‖₊) : ℝ)
  apply NNReal.coe_le_coe.mpr
  exact (Finset.le_sup (f := fun j ↦ ‖v c j‖₊) (Finset.mem_univ i)).trans
    (Finset.le_sup (f := fun C ↦ Finset.univ.sup fun j ↦ ‖v C j‖₊) (Finset.mem_univ c))

theorem denseOutput_zero_of_scale_zero (w : (c : P) → I c → ℝ) (v : (c : P) → I c → E)
    (hv : valueScale v = 0) : denseOutput w v = 0 := by
  have hzero (c : P) (i : I c) : v c i = 0 := norm_le_zero_iff.mp ((norm_le_valueScale v c i).trans_eq hv)
  simp [denseOutput, numerator, hzero]

noncomputable def representedNumerator (m : (c : P) → I c → ℝ)
    (p : (c : P) → I c → E) (x : E) : E := numerator m fun c i ↦ p c i - x

/-- Cached represented mass and numerator can be evaluated at any new proposed output. -/
theorem representedNumerator_eq (m : (c : P) → I c → ℝ) (p : (c : P) → I c → E) (x : E) :
    representedNumerator m p x = numerator m p - mass m • x := by
  simp only [representedNumerator, numerator, mass, smul_sub, Finset.sum_sub_distrib, Finset.sum_smul]

noncomputable def keyNumerator (w m : (c : P) → I c → ℝ) (p : (c : P) → I c → E)
    (x : E) : E := representedNumerator (fun c i ↦ w c i - m c i) p x

/-- Reindex a single key-error bound on all visible rows for use by the paged guard. -/
theorem keyNumerator_eq_sum_rows (w m : (c : P) → I c → ℝ) (p : (c : P) → I c → E) (x : E) :
    keyNumerator w m p x =
      ∑ s : Sigma I, (w s.1 s.2 - m s.1 s.2) • (p s.1 s.2 - x) :=
  (Fintype.sum_sigma' fun c i ↦ (w c i - m c i) • (p c i - x)).symm

noncomputable def residualNumerator (w : (c : P) → I c → ℝ)
    (v p : (c : P) → I c → E) (c : P) : E := ∑ i, w c i • (v c i - p c i)

/-- Exact numerator identity before taking norms or normalizing error bounds. -/
theorem output_decomposition (w m : (c : P) → I c → ℝ)
    (v p : (c : P) → I c → E) (x : E) (hz : 0 < mass w) :
    mass w • (denseOutput w v - x) =
      representedNumerator m p x + keyNumerator w m p x + ∑ c, residualNumerator w v p c := by
  have hrow (c : P) (i : I c) : w c i • (v c i - x) =
      m c i • (p c i - x) + (w c i - m c i) • (p c i - x) + w c i • (v c i - p c i) := by
    simp only [sub_smul, smul_sub]
    abel
  calc
    _ = representedNumerator w v x := by
      rw [representedNumerator_eq, smul_sub, denseOutput, smul_smul, mul_inv_cancel₀ hz.ne', one_smul]
    _ = _ := by
      simp only [representedNumerator, keyNumerator, residualNumerator, numerator, hrow, Finset.sum_add_distrib]

/-- Baseline bound on the key part. An independently certified spectral cap on the
same `keyNumerator` can be used in the guard as well. -/
theorem keyNumerator_le_triangle (w m ρ : (c : P) → I c → ℝ)
    (p : (c : P) → I c → E) (x : E) (hρ : ∀ c i, |w c i - m c i| ≤ ρ c i) :
    ‖keyNumerator w m p x‖ ≤ ∑ c, ∑ i, ρ c i * ‖p c i - x‖ := by
  unfold keyNumerator representedNumerator numerator
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun c _ ↦ ?_)
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ ↦ ?_)
  rw [norm_smul, Real.norm_eq_abs]
  exact mul_le_mul_of_nonneg_right (hρ c i) (norm_nonneg _)

end KVReads.AttentionRefinement
