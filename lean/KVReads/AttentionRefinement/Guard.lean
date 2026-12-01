module

public import KVReads.AttentionRefinement.Output
public import KVReads.AttentionRefinement.PageResidual
public import KVReads.AttentionRefinement.Replacement
import Mathlib.Tactic.Ring

/-! Combining a represented-vector enclosure, a key-error enclosure, and one residual
bound per page into a normalized certificate for the actual candidate of every head. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.AttentionRefinement

variable {P : Type*} {I : P → Type*} [Fintype P] [∀ c, Fintype (I c)]
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- All three terms refer to the same current representation and proposed output.
The key enclosure can be supplied by the triangle inequality or by the spectral check. -/
structure HeadCertificate (w m : (c : P) → I c → ℝ) (v p : (c : P) → I c → E) (x : E) where
  representedCap : ℝ
  keyCap : ℝ
  pageCap : P → ℝ
  represented_le : ‖representedNumerator m p x‖ ≤ representedCap
  key_le : ‖keyNumerator w m p x‖ ≤ keyCap
  page_le : ∀ c, ‖residualNumerator w v p c‖ ≤ pageCap c

variable {w m : (c : P) → I c → ℝ} {v p : (c : P) → I c → E} {x : E}

noncomputable def HeadCertificate.total (cert : HeadCertificate w m v p x) : ℝ :=
  cert.representedCap + cert.keyCap + ∑ c, cert.pageCap c

/-- One witnessed bound per nonempty page of a Euclidean value history. -/
noncomputable def HeadCertificate.ofPageWitnesses {D : Type*} [Fintype D] [DecidableEq D]
    [∀ c, Nonempty (I c)] (w m lo hi r : (c : P) → I c → ℝ)
    (v p : (c : P) → I c → EuclideanSpace ℝ D) (x : EuclideanSpace ℝ D) (t : P → ℝ)
    (W : (c : P) → PageWitness (fun i ↦ v c i - p c i))
    (hw : ∀ c i, 0 ≤ w c i) (hlo : ∀ c i, lo c i ≤ w c i) (hhi : ∀ c i, w c i ≤ hi c i)
    (hr : ∀ c i, ‖v c i - p c i‖ ≤ r c i)
    (representedCap keyCap : ℝ) (hrep : ‖representedNumerator m p x‖ ≤ representedCap)
    (hkey : ‖keyNumerator w m p x‖ ≤ keyCap) : HeadCertificate w m v p x where
  representedCap := representedCap
  keyCap := keyCap
  pageCap := fun c ↦ min ((W c).meanCap * (∑ i, hi c i)
      + (W c).spectralCap * ‖endpointDistances (lo c) (hi c) (t c)‖) (∑ i, hi c i * r c i)
  represented_le := hrep
  key_le := hkey
  page_le := fun c ↦ pageResidual_le_min (w c) (lo c) (hi c) (r c) _ (W c) (t c)
    (hw c) (hlo c) (hhi c) (hr c)

/-- A strictly positive lower bound on the true product used to normalize the error. -/
structure DenominatorLower (Z V : ℝ) where
  lower : ℝ
  positive : 0 < lower
  le_product : lower ≤ Z * V

def DenominatorLower.ofParts {Z V zlo vlo : ℝ} (hz : 0 < zlo) (hv : 0 < vlo)
    (hzlo : zlo ≤ Z) (hvlo : vlo ≤ V) : DenominatorLower Z V where
  lower := zlo * vlo
  positive := mul_pos hz hv
  le_product := mul_le_mul hzlo hvlo hv.le (hz.le.trans hzlo)

/-- Lower mass endpoints and a lower norm witness on any one original value suffice
to certify a denominator for the entire visible history. -/
noncomputable def DenominatorLower.ofWeightIntervals (lo w : (c : P) → I c → ℝ)
    (v : (c : P) → I c → E) (hlo : ∀ c i, lo c i ≤ w c i) (hz : 0 < mass lo)
    (page : P) (row : I page) {vlo : ℝ} (hv : 0 < vlo) (hrow : vlo ≤ ‖v page row‖) :
    DenominatorLower (mass w) (valueScale v) :=
  DenominatorLower.ofParts hz hv (mass_mono lo w hlo) (hrow.trans (norm_le_valueScale v page row))

theorem raw_error_le (cert : HeadCertificate w m v p x) (hz : 0 < mass w) :
    mass w * ‖denseOutput w v - x‖ ≤ cert.total := by
  calc
    _ = ‖mass w • (denseOutput w v - x)‖ := by rw [norm_smul, Real.norm_eq_abs, abs_of_pos hz]
    _ = _ := congrArg norm (output_decomposition w m v p x hz)
    _ ≤ ‖representedNumerator m p x‖ + ‖keyNumerator w m p x‖ + ∑ c, ‖residualNumerator w v p c‖ :=
      (norm_add_le _ _).trans (add_le_add (norm_add_le _ _) (norm_sum_le _ _))
    _ ≤ cert.total := add_le_add (add_le_add cert.represented_le cert.key_le)
      (Finset.sum_le_sum fun c _ ↦ cert.page_le c)

theorem normalized_error_le (cert : HeadCertificate w m v p x) (hz : 0 < mass w)
    (den : DenominatorLower (mass w) (valueScale v)) :
    ‖denseOutput w v - x‖ / valueScale v ≤ cert.total / den.lower := by
  have hscale : 0 < valueScale v := (mul_pos_iff_of_pos_left hz).mp (den.positive.trans_le den.le_product)
  apply (le_div_iff₀ den.positive).2
  calc
    _ ≤ (‖denseOutput w v - x‖ / valueScale v) * (mass w * valueScale v) :=
      mul_le_mul_of_nonneg_left den.le_product (div_nonneg (norm_nonneg _) hscale.le)
    _ = (‖denseOutput w v - x‖ / valueScale v * valueScale v) * mass w := by ring
    _ = mass w * ‖denseOutput w v - x‖ := by rw [div_mul_cancel₀ _ hscale.ne', mul_comm]
    _ ≤ cert.total := raw_error_le cert hz

/-- The guard compares its unnormalized numerator upper bound to the target times the
certified denominator lower endpoint, including equality at the threshold. -/
theorem guard_sound (cert : HeadCertificate w m v p x) (hz : 0 < mass w)
    (den : DenominatorLower (mass w) (valueScale v)) {ε : ℝ}
    (pass : cert.total ≤ ε * den.lower) : ‖denseOutput w v - x‖ ≤ ε * valueScale v := by
  have hscale : 0 < valueScale v := (mul_pos_iff_of_pos_left hz).mp (den.positive.trans_le den.le_product)
  exact (div_le_iff₀ hscale).1 ((normalized_error_le cert hz den).trans ((div_le_iff₀ den.positive).2 pass))

/-- One shared value representation for all heads. Refinement order is arbitrary:
each head must pass its own check at its current returned vector. -/
theorem groupGuard_sound {H : Type*} (w m : H → (c : P) → I c → ℝ)
    (v p : (c : P) → I c → E) (x : H → E) (ε : ℝ)
    (cert : (h : H) → HeadCertificate (w h) (m h) v p (x h)) (hz : ∀ h, 0 < mass (w h))
    (den : (h : H) → DenominatorLower (mass (w h)) (valueScale v))
    (pass : ∀ h, (cert h).total ≤ ε * (den h).lower) :
    ∀ h, ‖denseOutput (w h) v - x h‖ ≤ ε * valueScale v :=
  fun h ↦ guard_sound (cert h) (hz h) (den h) (pass h)

end KVReads.AttentionRefinement
